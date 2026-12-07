//go:build !windows

package main

import (
	"bytes"
	"context"
	"errors"
	"net"
	"net/http"
	"net/http/httptest"
	"os"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"go.uber.org/goleak"
	"google.golang.org/protobuf/proto"
	"google.golang.org/protobuf/types/known/wrapperspb"

	"github.com/swanhubx/swanlab/core/internal/pkg/console"
	"github.com/swanhubx/swanlab/core/internal/pkg/portinfo"
	"github.com/swanhubx/swanlab/core/internal/pkg/rpcstatus"
	"github.com/swanhubx/swanlab/core/internal/server"
	corev1 "github.com/swanhubx/swanlab/core/proto/swanlab/grpc/core/v1"
	runv1 "github.com/swanhubx/swanlab/core/proto/swanlab/run/v1"
	settingsv1 "github.com/swanhubx/swanlab/core/proto/swanlab/settings/core/v1"
)

// staleSocket 留下一个「进程已退出、socket 文件仍在」的 UDS 残留。
func staleSocket(t *testing.T, path string) {
	t.Helper()
	ln, err := net.Listen("unix", path)
	if err != nil {
		t.Fatalf("listen %s: %v", path, err)
	}
	ln.(*net.UnixListener).SetUnlinkOnClose(false)
	if err := ln.Close(); err != nil {
		t.Fatalf("close %s: %v", path, err)
	}
}

// shortDir 返回短路径目录：UDS 路径受 sun_path 限制，t.TempDir 在 macOS 上可能过长。
func shortDir(t *testing.T) string {
	t.Helper()
	dir, err := os.MkdirTemp("/tmp", "slc")
	if err != nil {
		t.Fatalf("mkdtemp: %v", err)
	}
	t.Cleanup(func() { _ = os.RemoveAll(dir) })
	return dir
}

func TestListenAutoUnixReclaimsStaleSocket(t *testing.T) {
	path := filepath.Join(shortDir(t), coreSocketName)
	staleSocket(t, path)

	ln, err := listenAutoUnix(path)
	if err != nil {
		t.Fatalf("listenAutoUnix: %v", err)
	}
	t.Cleanup(func() { _ = ln.Close() })
}

func TestListenAutoUnixRejectsLiveListener(t *testing.T) {
	path := filepath.Join(shortDir(t), coreSocketName)
	live, err := net.Listen("unix", path)
	if err != nil {
		t.Fatal(err)
	}
	t.Cleanup(func() { _ = live.Close() })

	if _, probeErr := listenAutoUnix(path); !errors.Is(probeErr, errEndpointBusy) {
		t.Fatalf("err = %v, want errEndpointBusy", probeErr)
	}
	conn, err := net.Dial("unix", path)
	if err != nil {
		t.Fatalf("live listener broken after probe: %v", err)
	}
	_ = conn.Close()
}

func TestListenAutoUnixKeepsForeignFile(t *testing.T) {
	path := filepath.Join(shortDir(t), coreSocketName)
	content := []byte("caller-owned")
	if err := os.WriteFile(path, content, 0o600); err != nil {
		t.Fatal(err)
	}
	if _, probeErr := listenAutoUnix(path); probeErr == nil || errors.Is(probeErr, errEndpointBusy) {
		t.Fatalf("err = %v, want non-busy error", probeErr)
	}
	got, err := os.ReadFile(path)
	if err != nil || string(got) != string(content) {
		t.Fatalf("foreign file modified: %q err=%v", got, err)
	}
}

func TestOpenEndpointFallsBackOnForeignFile(t *testing.T) {
	dir := shortDir(t)
	if err := os.WriteFile(filepath.Join(dir, coreSocketName), []byte("x"), 0o600); err != nil {
		t.Fatal(err)
	}
	ln, err := openEndpoint("", filepath.Join(dir, "core.port"))
	if err != nil {
		t.Fatalf("openEndpoint: %v", err)
	}
	defer func() { _ = ln.Close() }()
	if _, ok := ln.Addr().(*net.TCPAddr); !ok {
		t.Fatalf("want loopback tcp fallback, got %T", ln.Addr())
	}
}

func TestOpenEndpointBusyWhenUnixLive(t *testing.T) {
	dir := shortDir(t)
	live, err := net.Listen("unix", filepath.Join(dir, coreSocketName))
	if err != nil {
		t.Fatal(err)
	}
	t.Cleanup(func() { _ = live.Close() })

	if _, probeErr := openEndpoint("", filepath.Join(dir, "core.port")); !errors.Is(probeErr, errEndpointBusy) {
		t.Fatalf("err = %v, want errEndpointBusy", probeErr)
	}
}

func TestOpenEndpointRejectsRelativeUnix(t *testing.T) {
	if _, err := openEndpoint("unix://relative.sock", ""); err == nil {
		t.Fatal("relative unix path must be rejected")
	}
}

func TestOpenEndpointRejectsNonLoopbackTCP(t *testing.T) {
	if _, err := openEndpoint("tcp://0.0.0.0:0", ""); err == nil {
		t.Fatal("non-loopback tcp address must be rejected")
	}
}

func TestPortFileServed(t *testing.T) {
	dir := shortDir(t)
	path := filepath.Join(dir, "core.port")

	if _, alive := portFileServed(path); alive {
		t.Fatal("missing port-file must be treated as free")
	}

	sock := filepath.Join(dir, coreSocketName)
	staleSocket(t, sock)
	info := portinfo.Info{Protocol: portinfo.ProtocolVersion, PID: os.Getpid(), UnixPath: sock}
	if err := portinfo.WriteFile(path, &info); err != nil {
		t.Fatal(err)
	}
	if pid, alive := portFileServed(path); alive || pid != os.Getpid() {
		t.Fatalf("stale endpoint: pid=%d alive=%v, want pid=%d alive=false", pid, alive, os.Getpid())
	}

	// 端点重新可连后，同一份 port-file 应判定为被占用
	if err := os.Remove(sock); err != nil {
		t.Fatal(err)
	}
	live, err := net.Listen("unix", sock)
	if err != nil {
		t.Fatal(err)
	}
	t.Cleanup(func() { _ = live.Close() })
	if _, alive := portFileServed(path); !alive {
		t.Fatal("live endpoint must be reported as served")
	}
}

// TestAssembleServerRegistersRunAndSyncServices 守护宿主接线：Run 与 Sync 两个 service
// 的全部方法都必须在 assembleServer 里注册，删掉任意一行都会让客户端请求直接 501。
func TestAssembleServerRegistersRunAndSyncServices(t *testing.T) {
	httpServer, _, mgr, syncMgr, _ := assembleServer(0)
	t.Cleanup(func() {
		_ = httpServer.Close()
		_ = mgr.Close()
		_ = syncMgr.Close()
	})

	registered := make(map[string]struct{})
	for _, p := range httpServer.RegisteredPaths() {
		registered[p] = struct{}{}
	}
	for _, path := range []string{
		server.CoreServicePrefix + "SpinupService",
		server.CoreServicePrefix + "TeardownService",
		server.CoreServicePrefix + "DeliverRunStart",
		server.CoreServicePrefix + "UpsertColumns",
		server.CoreServicePrefix + "UpsertScalars",
		server.CoreServicePrefix + "UpsertMedia",
		server.CoreServicePrefix + "UpsertHistograms",
		server.CoreServicePrefix + "UpsertLogs",
		server.CoreServicePrefix + "UpsertSaves",
		server.CoreServicePrefix + "DeliverRunFinish",
		server.CoreServicePrefix + "GetOperationStats",
		server.CoreServicePrefix + "ConfirmRunFinish",
		server.SyncServicePrefix + "DeliverSyncStart",
		server.SyncServicePrefix + "DeliverSyncFlush",
		server.SyncServicePrefix + "GetOperationStats",
		server.SyncServicePrefix + "ConfirmSyncFinish",
	} {
		if _, ok := registered[path]; !ok {
			t.Fatalf("HTTP route %q is not registered; got %v", path, httpServer.RegisteredPaths())
		}
	}
}

func TestAssembleServerRecoversHandlerPanic(t *testing.T) {
	httpServer, _, mgr, syncMgr, _ := assembleServer(0)
	server.RegisterUnary(httpServer, "/test.PanicService/Call", func(_ context.Context, req *wrapperspb.StringValue) (*wrapperspb.StringValue, error) {
		if req.GetValue() == "panic" {
			panic("boom")
		}
		return req, nil
	})
	lis, err := net.Listen("tcp", "127.0.0.1:0")
	if err != nil {
		t.Fatalf("net.Listen: %v", err)
	}
	serveDone := make(chan struct{})
	go func() {
		defer close(serveDone)
		_ = httpServer.Serve(lis)
	}()
	cli := newMainHTTPClient(t, "tcp", lis.Addr().String())
	t.Cleanup(func() {
		_ = cli.Close()
		_ = httpServer.Close()
		_ = lis.Close()
		<-serveDone
		_ = mgr.Close()
		_ = syncMgr.Close()
	})

	ctx, cancel := context.WithTimeout(context.Background(), 2*time.Second)
	defer cancel()
	_, err = callMainHTTP[wrapperspb.StringValue, wrapperspb.StringValue](ctx, cli, "/test.PanicService/Call", wrapperspb.String("panic"))
	if rpcstatus.CodeOf(err) != rpcstatus.Internal {
		t.Fatalf("panic err=%v, want rpcstatus.Internal", err)
	}
	if !strings.Contains(err.Error(), "internal panic: boom") {
		t.Fatalf("panic err=%v, want internal panic message", err)
	}

	out, err := callMainHTTP[wrapperspb.StringValue, wrapperspb.StringValue](ctx, cli, "/test.PanicService/Call", wrapperspb.String("ok"))
	if err != nil || out.GetValue() != "ok" {
		t.Fatalf("normal call resp=%v err=%v, want ok/nil", out, err)
	}
}

func TestAssembleServerPanicInvalidatesActiveSession(t *testing.T) {
	baseline := goleak.IgnoreCurrent()
	httpServer, ctrl, mgr, syncMgr, _ := assembleServer(0)
	server.RegisterUnary(httpServer, "/test.SessionPanicService/Call", func(context.Context, *corev1.GetOperationStatsRequest) (*wrapperspb.StringValue, error) {
		panic("session boom")
	})
	lis, err := net.Listen("tcp", "127.0.0.1:0")
	if err != nil {
		t.Fatalf("net.Listen: %v", err)
	}
	serveDone := make(chan struct{})
	go func() {
		defer close(serveDone)
		_ = httpServer.Serve(lis)
	}()

	cli := newMainHTTPClient(t, "tcp", lis.Addr().String())

	ctx, cancel := context.WithTimeout(context.Background(), 5*time.Second)
	defer cancel()
	if _, err = callMainHTTP[corev1.SpinupServiceRequest, corev1.SpinupServiceResponse](
		ctx, cli, server.CoreServicePrefix+"SpinupService", &corev1.SpinupServiceRequest{},
	); err != nil {
		t.Fatalf("SpinupService: %v", err)
	}
	startResp, err := callMainHTTP[corev1.DeliverRunStartRequest, corev1.DeliverRunStartResponse](
		ctx, cli, server.CoreServicePrefix+"DeliverRunStart", &corev1.DeliverRunStartRequest{
			CoreSettings: &settingsv1.CoreSettings{
				RunId:          "panic-run",
				RunDir:         t.TempDir(),
				Mode:           settingsv1.CoreMode_CORE_MODE_LOCAL,
				RecordBatch:    100,
				RecordInterval: 1.5,
				SaveSize:       50 << 30,
				SaveSplit:      100 << 20,
				SavePart:       32 << 20,
				SaveBatch:      100,
			},
			StartRecord: &runv1.StartRecord{Project: "demo", Id: "panic-run"},
		},
	)
	if err != nil || !startResp.GetSuccess() || startResp.GetSessionId() == "" {
		t.Fatalf("DeliverRunStart resp=%v err=%v", startResp, err)
	}
	sessionID := startResp.GetSessionId()

	_, err = callMainHTTP[corev1.GetOperationStatsRequest, wrapperspb.StringValue](
		ctx, cli, "/test.SessionPanicService/Call", &corev1.GetOperationStatsRequest{SessionId: sessionID},
	)
	if rpcstatus.CodeOf(err) != rpcstatus.Internal {
		t.Fatalf("panic err=%v, want rpcstatus.Internal", err)
	}

	if _, err = callMainHTTP[corev1.GetOperationStatsRequest, corev1.GetOperationStatsResponse](
		ctx, cli, server.CoreServicePrefix+"GetOperationStats", &corev1.GetOperationStatsRequest{SessionId: sessionID},
	); rpcstatus.CodeOf(err) != rpcstatus.NotFound {
		t.Fatalf("GetOperationStats after panic err=%v, want rpcstatus.NotFound", err)
	}

	_ = cli.Close()
	ctrl.Shutdown("test")
	<-ctrl.Done()
	<-serveDone
	_ = lis.Close()
	_ = mgr.Close()
	_ = syncMgr.Close()
	goleak.VerifyNone(t, baseline)
}

func TestPanicRecoveryDeduplicatesStackByMethod(t *testing.T) {
	logDir := t.TempDir()
	console.Reset()
	if err := console.Init(logDir); err != nil {
		t.Fatalf("console.Init: %v", err)
	}
	t.Cleanup(console.Reset)

	var invalidated []string
	srv := server.NewServer(server.Config{
		InvalidateSession: func(id string) {
			invalidated = append(invalidated, id)
		},
	})
	server.RegisterUnary(srv, "/svc/MethodA", func(context.Context, *corev1.GetOperationStatsRequest) (*wrapperspb.StringValue, error) {
		panic("boom")
	})
	server.RegisterUnary(srv, "/svc/MethodB", func(context.Context, *wrapperspb.StringValue) (*wrapperspb.StringValue, error) {
		panic("boom")
	})

	invoke := func(path string, msg proto.Message) int {
		raw, _ := proto.Marshal(msg)
		req := httptest.NewRequest(http.MethodPost, path, bytes.NewReader(raw))
		rec := httptest.NewRecorder()
		srv.Handler().ServeHTTP(rec, req)
		return rec.Code
	}

	statsReq := &corev1.GetOperationStatsRequest{SessionId: "sess-1"}
	if code := invoke("/svc/MethodA", statsReq); code != http.StatusInternalServerError {
		t.Fatalf("MethodA #1 status=%d, want 500", code)
	}
	if code := invoke("/svc/MethodA", statsReq); code != http.StatusInternalServerError {
		t.Fatalf("MethodA #2 status=%d, want 500", code)
	}
	if code := invoke("/svc/MethodB", wrapperspb.String("no-session")); code != http.StatusInternalServerError {
		t.Fatalf("MethodB #1 status=%d, want 500", code)
	}

	if len(invalidated) != 2 || invalidated[0] != "sess-1" || invalidated[1] != "sess-1" {
		t.Fatalf("invalidated = %v, want [sess-1 sess-1]", invalidated)
	}

	data, err := os.ReadFile(filepath.Join(logDir, "debug-core.log"))
	if err != nil {
		t.Fatalf("read debug-core.log: %v", err)
	}
	text := string(data)
	if got := strings.Count(text, "stack suppressed"); got != 1 {
		t.Fatalf("stack suppressed count = %d, want 1\nlog:\n%s", got, text)
	}
	if got := strings.Count(text, "runtime/debug.Stack()"); got != 2 {
		t.Fatalf("full stack trace count = %d, want 2 (once per method)\nlog:\n%s", got, text)
	}
}
