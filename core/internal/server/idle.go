package server

import (
	"context"
	"net"
	"net/http"
	"sync"
	"sync/atomic"
	"time"
)

// Timer 抽象空闲定时器句柄，便于测试注入可控定时器。
type Timer interface {
	Stop() bool
}

// AfterFunc 创建一次性定时器，在指定时长后触发回调。
type AfterFunc func(time.Duration, func()) Timer

type stdTimer struct {
	t *time.Timer
}

func (s stdTimer) Stop() bool {
	return s.t.Stop()
}

func defaultAfterFunc(d time.Duration, fn func()) Timer {
	return stdTimer{t: time.AfterFunc(d, fn)}
}

// IdleMonitor 根据活跃连接数与逻辑会话保留数维护空闲退出计时。
//
// 当活跃连接数和 held 引用都归零且服务已启动空闲监控时开始计时；新连接到达或 OnHold 立即取消计时。
// 超时后最多触发一次 onIdle 回调，且在持锁外执行以避免死锁。
type IdleMonitor struct {
	timeout   time.Duration
	onIdle    func()
	afterFunc AfterFunc

	mu      sync.Mutex
	active  int64
	held    int64
	armed   bool
	stopped bool
	gen     uint64
	timer   Timer
}

// IdleOption 配置 IdleMonitor 的可选行为。
type IdleOption func(*IdleMonitor)

// WithAfterFunc 注入自定义定时器工厂，供单测替代真实时间等待。
func WithAfterFunc(fn AfterFunc) IdleOption {
	return func(m *IdleMonitor) {
		if fn != nil {
			m.afterFunc = fn
		}
	}
}

// NewIdleMonitor 创建空闲监控器；timeout <= 0 时不会启动空闲计时。
func NewIdleMonitor(timeout time.Duration, onIdle func(), opts ...IdleOption) *IdleMonitor {
	m := &IdleMonitor{
		timeout:   timeout,
		onIdle:    onIdle,
		afterFunc: defaultAfterFunc,
	}
	for _, opt := range opts {
		if opt != nil {
			opt(m)
		}
	}
	return m
}

// Start 开启空闲监控；若此时没有活跃连接，立即进入空闲倒计时。
func (m *IdleMonitor) Start() {
	m.mu.Lock()
	defer m.mu.Unlock()
	if m.stopped || m.timeout <= 0 {
		return
	}
	m.armed = true
	if m.active == 0 && m.held == 0 && m.timer == nil {
		m.armLocked()
	}
}

// Stop 永久停止空闲监控并取消当前定时器，可重复调用。
func (m *IdleMonitor) Stop() {
	m.mu.Lock()
	defer m.mu.Unlock()
	m.stopped = true
	m.gen++
	if m.timer != nil {
		m.timer.Stop()
		m.timer = nil
	}
}

// OnConnBegin 记录一条新连接进入，并取消尚未触发的空闲计时。
func (m *IdleMonitor) OnConnBegin() {
	m.mu.Lock()
	defer m.mu.Unlock()
	m.active++
	m.gen++
	if m.timer != nil {
		m.timer.Stop()
		m.timer = nil
	}
}

// OnConnEnd 记录一条连接断开；连接数归零时重新开始空闲倒计时。
func (m *IdleMonitor) OnConnEnd() {
	m.mu.Lock()
	defer m.mu.Unlock()
	if m.active > 0 {
		m.active--
	}
	m.gen++
	if m.armed && !m.stopped && m.active == 0 && m.held == 0 && m.timer == nil {
		m.armLocked()
	}
}

// OnHold 标记仍有逻辑会话需要保留（例如控制连接断开后的 session 租约窗口）。
// 有 held 引用时，即使传输连接数归零也不会触发 idle shutdown。
func (m *IdleMonitor) OnHold() {
	m.mu.Lock()
	defer m.mu.Unlock()
	m.held++
	m.gen++
	if m.timer != nil {
		m.timer.Stop()
		m.timer = nil
	}
}

// OnRelease 释放一个逻辑会话保留引用；仅在无活跃连接且无其他保留会话时重新计时。
func (m *IdleMonitor) OnRelease() {
	m.mu.Lock()
	defer m.mu.Unlock()
	if m.held > 0 {
		m.held--
	}
	m.gen++
	if m.armed && !m.stopped && m.active == 0 && m.held == 0 && m.timer == nil {
		m.armLocked()
	}
}

// Active 返回当前记录的活跃连接数。
func (m *IdleMonitor) Active() int64 {
	m.mu.Lock()
	defer m.mu.Unlock()
	return m.active
}

// Held 返回当前持有的逻辑会话保留数。
func (m *IdleMonitor) Held() int64 {
	m.mu.Lock()
	defer m.mu.Unlock()
	return m.held
}

func (m *IdleMonitor) armLocked() {
	myGen := m.gen
	m.timer = m.afterFunc(m.timeout, func() {
		m.fire(myGen)
	})
}

func (m *IdleMonitor) fire(myGen uint64) {
	m.mu.Lock()
	if m.stopped || !m.armed || m.active != 0 || m.held != 0 || m.gen != myGen {
		m.mu.Unlock()
		return
	}
	m.stopped = true
	m.timer = nil
	cb := m.onIdle
	m.mu.Unlock()

	if cb != nil {
		cb()
	}
}

type connCtxKey struct{}

type connState struct {
	id     uint64
	begun  atomic.Bool
	closed atomic.Bool
}

// ConnIDFromContext 返回当前传输连接的唯一标识；未经过 ConnTracker 时返回 false。
func ConnIDFromContext(ctx context.Context) (uint64, bool) {
	state, ok := ctx.Value(connCtxKey{}).(*connState)
	if !ok || state == nil || state.id == 0 {
		return 0, false
	}
	return state.id, true
}

// IsConnClosed 报告与 ctx 关联的传输连接是否已触发关闭事件。
func IsConnClosed(ctx context.Context) bool {
	state, ok := ctx.Value(connCtxKey{}).(*connState)
	if !ok || state == nil {
		return false
	}
	return state.closed.Load()
}

// ConnTracker 通过 net/http 连接钩子统计传输层活跃连接并驱动 IdleMonitor。
type ConnTracker struct {
	active atomic.Int64
	nextID atomic.Uint64

	mu           sync.RWMutex
	monitor      *IdleMonitor
	onDisconnect func(uint64)

	connsMu sync.Mutex
	conns   map[net.Conn]*connState
}

// NewConnTracker 创建连接追踪器。
func NewConnTracker() *ConnTracker {
	return &ConnTracker{
		conns: make(map[net.Conn]*connState),
	}
}

// SetMonitor 绑定空闲监控器；应在 HTTP Serve 开始前设置。
func (t *ConnTracker) SetMonitor(m *IdleMonitor) {
	t.mu.Lock()
	t.monitor = m
	t.mu.Unlock()
}

// SetOnDisconnect 注册连接断开回调；每条连接的 StateClosed 最多触发一次。
func (t *ConnTracker) SetOnDisconnect(fn func(uint64)) {
	t.mu.Lock()
	t.onDisconnect = fn
	t.mu.Unlock()
}

// Active 返回当前活跃传输连接数。
func (t *ConnTracker) Active() int64 {
	return t.active.Load()
}

func (t *ConnTracker) ensureConnState(conn net.Conn) *connState {
	t.connsMu.Lock()
	defer t.connsMu.Unlock()
	if t.conns == nil {
		t.conns = make(map[net.Conn]*connState)
	}
	if state, ok := t.conns[conn]; ok {
		return state
	}
	state := &connState{id: t.nextID.Add(1)}
	t.conns[conn] = state
	return state
}

// ConnContext 为每条传输连接分配唯一 ID 并绑定幂等关闭标记，供 http.Server.ConnContext 使用。
func (t *ConnTracker) ConnContext(ctx context.Context, conn net.Conn) context.Context {
	if conn == nil {
		return ctx
	}
	return context.WithValue(ctx, connCtxKey{}, t.ensureConnState(conn))
}

// ConnState 统计连接建立与断开事件并触发断连回调与 IdleMonitor，供 http.Server.ConnState 使用。
func (t *ConnTracker) ConnState(conn net.Conn, st http.ConnState) {
	if conn == nil {
		return
	}
	switch st {
	case http.StateNew:
		state := t.ensureConnState(conn)
		if state.begun.CompareAndSwap(false, true) {
			t.active.Add(1)
			if m := t.getMonitor(); m != nil {
				m.OnConnBegin()
			}
		}
	case http.StateClosed:
		// 本地 UDS/回环连接断开后通知上层；由会话层决定进入租约等待恢复还是最终清理。
		t.connsMu.Lock()
		state, ok := t.conns[conn]
		if ok {
			delete(t.conns, conn)
		}
		t.connsMu.Unlock()
		if !ok || state == nil || !state.closed.CompareAndSwap(false, true) {
			return
		}
		if state.id != 0 {
			if cb := t.getOnDisconnect(); cb != nil {
				cb(state.id)
			}
		}
		if state.begun.Load() {
			t.active.Add(-1)
			if m := t.getMonitor(); m != nil {
				m.OnConnEnd()
			}
		}
	}
}

func (t *ConnTracker) getMonitor() *IdleMonitor {
	t.mu.RLock()
	defer t.mu.RUnlock()
	return t.monitor
}

func (t *ConnTracker) getOnDisconnect() func(uint64) {
	t.mu.RLock()
	defer t.mu.RUnlock()
	return t.onDisconnect
}
