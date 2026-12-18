package server

import (
	"context"
	"net"
	"net/http"
	"sync"
	"sync/atomic"
	"testing"
	"time"
)

type fakeTimer struct {
	mu      sync.Mutex
	stopped bool
	fn      func()
}

func (f *fakeTimer) Stop() bool {
	f.mu.Lock()
	defer f.mu.Unlock()
	wasActive := !f.stopped
	f.stopped = true
	return wasActive
}

func (f *fakeTimer) isStopped() bool {
	f.mu.Lock()
	defer f.mu.Unlock()
	return f.stopped
}

func (f *fakeTimer) fire() {
	f.fn()
}

type fakeClockHarness struct {
	mu     sync.Mutex
	timers []*fakeTimer
}

func (h *fakeClockHarness) after(_ time.Duration, fn func()) Timer {
	t := &fakeTimer{fn: fn}
	h.mu.Lock()
	h.timers = append(h.timers, t)
	h.mu.Unlock()
	return t
}

func (h *fakeClockHarness) count() int {
	h.mu.Lock()
	defer h.mu.Unlock()
	return len(h.timers)
}

func (h *fakeClockHarness) last() *fakeTimer {
	h.mu.Lock()
	defer h.mu.Unlock()
	return h.timers[len(h.timers)-1]
}

func TestIdleMonitorStartsAtZeroAndFiresOnce(t *testing.T) {
	harness := &fakeClockHarness{}
	var fired atomic.Int32
	m := NewIdleMonitor(2*time.Second, func() { fired.Add(1) }, WithAfterFunc(harness.after))

	m.Start()
	if harness.count() != 1 {
		t.Fatalf("timers created = %d, want 1", harness.count())
	}

	harness.last().fire()
	// 重复触发同一批回调不会二次调用 onIdle。
	harness.last().fire()
	if fired.Load() != 1 {
		t.Fatalf("onIdle calls = %d, want 1", fired.Load())
	}
}

func TestIdleMonitorCancelledByConnAndRearmedOnDisconnect(t *testing.T) {
	harness := &fakeClockHarness{}
	var fired atomic.Int32
	m := NewIdleMonitor(2*time.Second, func() { fired.Add(1) }, WithAfterFunc(harness.after))

	m.Start()
	first := harness.last()

	// 新连接进入时取消首个空闲定时器。
	m.OnConnBegin()
	if !first.isStopped() {
		t.Fatal("first timer must be stopped on new connection")
	}
	if m.Active() != 1 {
		t.Fatalf("active = %d, want 1", m.Active())
	}

	// 即使旧定时器并发到期，也不应误触发关闭。
	first.fire()
	if fired.Load() != 0 {
		t.Fatalf("stale timer fired onIdle (%d times)", fired.Load())
	}

	// 还有第二条连接时，断开第一条不应启动空闲计时。
	m.OnConnBegin()
	m.OnConnEnd()
	if harness.count() != 1 {
		t.Fatalf("timers = %d, must not arm while active=1", harness.count())
	}

	// 最后一条连接断开后重新计时，超时触发关闭。
	m.OnConnEnd()
	if harness.count() != 2 {
		t.Fatalf("timers = %d, want 2 after last conn closes", harness.count())
	}
	harness.last().fire()
	if fired.Load() != 1 {
		t.Fatalf("onIdle calls = %d, want 1", fired.Load())
	}
}

func TestIdleMonitorDisabledWhenZeroTimeout(t *testing.T) {
	harness := &fakeClockHarness{}
	m := NewIdleMonitor(0, func() {}, WithAfterFunc(harness.after))
	m.Start()
	m.OnConnBegin()
	m.OnConnEnd()
	if harness.count() != 0 {
		t.Fatalf("zero timeout must not schedule timer, got %d", harness.count())
	}
}

func TestControllerStopsIdleMonitorOnExternalShutdown(t *testing.T) {
	harness := &fakeClockHarness{}
	ctrl := NewController(&fakeStoppableServer{}, testGrace)
	m := NewIdleMonitor(time.Second, func() { ctrl.Shutdown("idle-timeout") }, WithAfterFunc(harness.after))
	ctrl.SetIdleMonitor(m)
	m.Start()

	timer := harness.last()
	ctrl.Shutdown("signal")
	<-ctrl.Done()

	if !timer.isStopped() {
		t.Fatal("Controller.Shutdown must stop idle timer")
	}
}

func TestConnTrackerAssignsUniqueIDAndTracksDisconnect(t *testing.T) {
	if id, ok := ConnIDFromContext(context.Background()); ok || id != 0 {
		t.Fatalf("background ctx = (%d, %v), want (0, false)", id, ok)
	}
	if IsConnClosed(context.Background()) {
		t.Fatal("background ctx must not report closed")
	}

	harness := &fakeClockHarness{}
	var fired atomic.Int32
	m := NewIdleMonitor(time.Second, func() { fired.Add(1) }, WithAfterFunc(harness.after))
	tracker := NewConnTracker()
	tracker.SetMonitor(m)
	m.Start()
	var disconnected []uint64
	tracker.SetOnDisconnect(func(id uint64) {
		disconnected = append(disconnected, id)
	})

	c1, c1Peer := net.Pipe()
	c2, c2Peer := net.Pipe()
	t.Cleanup(func() {
		_ = c1.Close()
		_ = c1Peer.Close()
		_ = c2.Close()
		_ = c2Peer.Close()
	})

	ctx1 := tracker.ConnContext(context.Background(), c1)
	ctx2 := tracker.ConnContext(context.Background(), c2)
	id1, ok1 := ConnIDFromContext(ctx1)
	id2, ok2 := ConnIDFromContext(ctx2)
	if !ok1 || !ok2 || id1 == 0 || id2 == 0 || id1 == id2 {
		t.Fatalf("conn ids = (%d,%v) and (%d,%v), want distinct non-zero", id1, ok1, id2, ok2)
	}
	if IsConnClosed(ctx1) || IsConnClosed(ctx2) {
		t.Fatal("new connections must not be marked closed")
	}

	tracker.ConnState(c1, http.StateNew)
	tracker.ConnState(c2, http.StateNew)
	if tracker.Active() != 2 || m.Active() != 2 {
		t.Fatalf("active tracker=%d monitor=%d, want 2", tracker.Active(), m.Active())
	}
	if harness.count() != 1 {
		t.Fatalf("timers = %d, must not rearm while connections are active", harness.count())
	}

	// 重复 StateClosed 只能触发一次 onDisconnect，也不能重复扣减活跃连接数。
	tracker.ConnState(c1, http.StateClosed)
	tracker.ConnState(c1, http.StateClosed)
	if !IsConnClosed(ctx1) {
		t.Fatal("ctx1 must be marked closed after StateClosed")
	}
	if IsConnClosed(ctx2) {
		t.Fatal("ctx2 must remain open when only c1 ended")
	}
	if tracker.Active() != 1 || m.Active() != 1 {
		t.Fatalf("duplicate StateClosed skewed active count: tracker=%d monitor=%d, want 1", tracker.Active(), m.Active())
	}
	if len(disconnected) != 1 || disconnected[0] != id1 {
		t.Fatalf("disconnected = %v, want [%d]", disconnected, id1)
	}
	if harness.count() != 1 {
		t.Fatalf("timers = %d, must not arm while active=1", harness.count())
	}

	tracker.ConnState(c2, http.StateClosed)
	if len(disconnected) != 2 || disconnected[1] != id2 {
		t.Fatalf("disconnected = %v, want [%d, %d]", disconnected, id1, id2)
	}
	if tracker.Active() != 0 || m.Active() != 0 {
		t.Fatalf("active tracker=%d monitor=%d, want 0", tracker.Active(), m.Active())
	}
	if harness.count() != 2 {
		t.Fatalf("timers = %d, want 2 after last conn closes", harness.count())
	}

	harness.last().fire()
	harness.last().fire()
	if fired.Load() != 1 {
		t.Fatalf("onIdle calls = %d, want 1", fired.Load())
	}
}

func TestConnTrackerHandlesCloseWithoutRequest(t *testing.T) {
	harness := &fakeClockHarness{}
	var fired atomic.Int32
	m := NewIdleMonitor(time.Second, func() { fired.Add(1) }, WithAfterFunc(harness.after))
	tracker := NewConnTracker()
	tracker.SetMonitor(m)
	m.Start()

	c, cPeer := net.Pipe()
	t.Cleanup(func() {
		_ = c.Close()
		_ = cPeer.Close()
	})

	// StateNew -> StateClosed（未进入请求阶段即断开）也必须正确配对并清理。
	tracker.ConnState(c, http.StateNew)
	if tracker.Active() != 1 || m.Active() != 1 {
		t.Fatalf("active after StateNew: tracker=%d monitor=%d, want 1", tracker.Active(), m.Active())
	}
	tracker.ConnState(c, http.StateClosed)
	if tracker.Active() != 0 || m.Active() != 0 {
		t.Fatalf("active after StateClosed: tracker=%d monitor=%d, want 0", tracker.Active(), m.Active())
	}
	if harness.count() != 2 {
		t.Fatalf("timers = %d, want 2 after conn closes", harness.count())
	}
	harness.last().fire()
	if fired.Load() != 1 {
		t.Fatalf("onIdle calls = %d, want 1", fired.Load())
	}
}
