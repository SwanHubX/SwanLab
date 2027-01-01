package server

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"io"
	"net"
	"net/http"
	"net/http/httptest"
	"os"
	"path/filepath"
	"reflect"
	"runtime"
	"sort"
	"strings"
	"sync"
	"testing"
	"time"

	"google.golang.org/protobuf/proto"
	"google.golang.org/protobuf/types/known/emptypb"

	"github.com/swanhubx/swanlab/core/internal/pkg/console"
	"github.com/swanhubx/swanlab/core/internal/pkg/rpcstatus"
	corev1 "github.com/swanhubx/swanlab/core/proto/swanlab/grpc/core/v1"
)

type fakeCoreHandler struct {
	mu      sync.Mutex
	calls   []string
	handler func(method string, ctx context.Context, req proto.Message) (proto.Message, error)
}

func (f *fakeCoreHandler) record(method string) {
	f.mu.Lock()
	f.calls = append(f.calls, method)
	f.mu.Unlock()
}

func (f *fakeCoreHandler) SpinupService(ctx context.Context, req *corev1.SpinupServiceRequest) (*corev1.SpinupServiceResponse, error) {
	f.record("SpinupService")
	if f.handler != nil {
		resp, err := f.handler("SpinupService", ctx, req)
		if err != nil {
			return nil, err
		}
		if typed, ok := resp.(*corev1.SpinupServiceResponse); ok {
			return typed, nil
		}
	}
	return &corev1.SpinupServiceResponse{}, nil
}

func (f *fakeCoreHandler) TeardownService(ctx context.Context, req *corev1.TeardownServiceRequest) (*corev1.TeardownServiceResponse, error) {
	f.record("TeardownService")
	if f.handler != nil {
		resp, err := f.handler("TeardownService", ctx, req)
		if err != nil {
			return nil, err
		}
		if typed, ok := resp.(*corev1.TeardownServiceResponse); ok {
			return typed, nil
		}
	}
	return &corev1.TeardownServiceResponse{}, nil
}

func (f *fakeCoreHandler) DeliverRunStart(ctx context.Context, req *corev1.DeliverRunStartRequest) (*corev1.DeliverRunStartResponse, error) {
	f.record("DeliverRunStart")
	if f.handler != nil {
		resp, err := f.handler("DeliverRunStart", ctx, req)
		if err != nil {
			return nil, err
		}
		if typed, ok := resp.(*corev1.DeliverRunStartResponse); ok {
			return typed, nil
		}
	}
	return &corev1.DeliverRunStartResponse{Success: true, SessionId: "s-1"}, nil
}

func (f *fakeCoreHandler) UpsertColumns(ctx context.Context, req *corev1.UpsertColumnsRequest) (*emptypb.Empty, error) {
	f.record("UpsertColumns")
	if f.handler != nil {
		if _, err := f.handler("UpsertColumns", ctx, req); err != nil {
			return nil, err
		}
	}
	return &emptypb.Empty{}, nil
}

func (f *fakeCoreHandler) UpsertScalars(ctx context.Context, req *corev1.UpsertScalarsRequest) (*emptypb.Empty, error) {
	f.record("UpsertScalars")
	if f.handler != nil {
		if _, err := f.handler("UpsertScalars", ctx, req); err != nil {
			return nil, err
		}
	}
	return &emptypb.Empty{}, nil
}

func (f *fakeCoreHandler) UpsertMedia(_ context.Context, _ *corev1.UpsertMediaRequest) (*emptypb.Empty, error) {
	f.record("UpsertMedia")
	return &emptypb.Empty{}, nil
}

func (f *fakeCoreHandler) UpsertHistograms(_ context.Context, _ *corev1.UpsertHistogramsRequest) (*emptypb.Empty, error) {
	f.record("UpsertHistograms")
	return &emptypb.Empty{}, nil
}

func (f *fakeCoreHandler) UpsertLogs(_ context.Context, _ *corev1.UpsertLogsRequest) (*emptypb.Empty, error) {
	f.record("UpsertLogs")
	return &emptypb.Empty{}, nil
}

func (f *fakeCoreHandler) UpsertSaves(_ context.Context, _ *corev1.UpsertSavesRequest) (*emptypb.Empty, error) {
	f.record("UpsertSaves")
	return &emptypb.Empty{}, nil
}

func (f *fakeCoreHandler) DeliverRunFinish(_ context.Context, _ *corev1.DeliverRunFinishRequest) (*corev1.DeliverRunFinishResponse, error) {
	f.record("DeliverRunFinish")
	return &corev1.DeliverRunFinishResponse{Success: true}, nil
}

func (f *fakeCoreHandler) GetOperationStats(ctx context.Context, req *corev1.GetOperationStatsRequest) (*corev1.GetOperationStatsResponse, error) {
	f.record("GetOperationStats")
	if f.handler != nil {
		resp, err := f.handler("GetOperationStats", ctx, req)
		if err != nil {
			return nil, err
		}
		if typed, ok := resp.(*corev1.GetOperationStatsResponse); ok {
			return typed, nil
		}
	}
	return &corev1.GetOperationStatsResponse{Success: true}, nil
}

func (f *fakeCoreHandler) ConfirmRunFinish(_ context.Context, _ *corev1.ConfirmRunFinishRequest) (*corev1.ConfirmRunFinishResponse, error) {
	f.record("ConfirmRunFinish")
	return &corev1.ConfirmRunFinishResponse{Success: true, Message: "OK"}, nil
}

func (f *fakeCoreHandler) ResumeRunSession(_ context.Context, _ *corev1.ResumeRunSessionRequest) (*corev1.ResumeRunSessionResponse, error) {
	f.record("ResumeRunSession")
	return &corev1.ResumeRunSessionResponse{Success: true, Message: "OK"}, nil
}

type fakeSyncHandler struct {
	mu    sync.Mutex
	calls []string
}

func (f *fakeSyncHandler) record(method string) {
	f.mu.Lock()
	f.calls = append(f.calls, method)
	f.mu.Unlock()
}

func (f *fakeSyncHandler) DeliverSyncStart(_ context.Context, _ *corev1.DeliverSyncStartRequest) (*corev1.DeliverSyncStartResponse, error) {
	f.record("DeliverSyncStart")
	return &corev1.DeliverSyncStartResponse{Success: true, Message: "success"}, nil
}

func (f *fakeSyncHandler) DeliverSyncFlush(_ context.Context, _ *emptypb.Empty) (*corev1.DeliverSyncFlushResponse, error) {
	f.record("DeliverSyncFlush")
	return &corev1.DeliverSyncFlushResponse{Success: true, Path: "/ws/p/r"}, nil
}

func (f *fakeSyncHandler) GetOperationStats(_ context.Context, _ *emptypb.Empty) (*corev1.GetOperationStatsResponse, error) {
	f.record("SyncGetOperationStats")
	return &corev1.GetOperationStatsResponse{Success: true}, nil
}

func (f *fakeSyncHandler) ConfirmSyncFinish(_ context.Context, _ *emptypb.Empty) (*corev1.ConfirmSyncFinishResponse, error) {
	f.record("ConfirmSyncFinish")
	return &corev1.ConfirmSyncFinishResponse{Success: true, Message: "success"}, nil
}

func TestRegisteredPathsMatchExpectedList(t *testing.T) {
	srv := NewServer(Config{})
	RegisterCoreService(srv, &fakeCoreHandler{})
	RegisterSyncService(srv, &fakeSyncHandler{})

	expected := []string{
		"/swanlab.grpc.core.v1.CoreService/SpinupService",
		"/swanlab.grpc.core.v1.CoreService/TeardownService",
		"/swanlab.grpc.core.v1.CoreService/DeliverRunStart",
		"/swanlab.grpc.core.v1.CoreService/UpsertColumns",
		"/swanlab.grpc.core.v1.CoreService/UpsertScalars",
		"/swanlab.grpc.core.v1.CoreService/UpsertMedia",
		"/swanlab.grpc.core.v1.CoreService/UpsertHistograms",
		"/swanlab.grpc.core.v1.CoreService/UpsertLogs",
		"/swanlab.grpc.core.v1.CoreService/UpsertSaves",
		"/swanlab.grpc.core.v1.CoreService/DeliverRunFinish",
		"/swanlab.grpc.core.v1.CoreService/GetOperationStats",
		"/swanlab.grpc.core.v1.CoreService/ConfirmRunFinish",
		"/swanlab.grpc.core.v1.CoreService/ResumeRunSession",
		"/swanlab.grpc.core.v1.CoreSyncService/DeliverSyncStart",
		"/swanlab.grpc.core.v1.CoreSyncService/DeliverSyncFlush",
		"/swanlab.grpc.core.v1.CoreSyncService/GetOperationStats",
		"/swanlab.grpc.core.v1.CoreSyncService/ConfirmSyncFinish",
	}
	sort.Strings(expected)

	got := srv.RegisteredPaths()
	if !reflect.DeepEqual(got, expected) {
		t.Fatalf("RegisteredPaths() mismatch:\n got: %v\nwant: %v", got, expected)
	}
}

func TestUnaryRoundTripAndKeepAliveReuse(t *testing.T) {
	var mu sync.Mutex
	var connCount int
	var closedCount int

	srv := NewServer(Config{
		ConnContext: func(ctx context.Context, _ net.Conn) context.Context {
			mu.Lock()
			connCount++
			mu.Unlock()
			return ctx
		},
		ConnState: func(_ net.Conn, st http.ConnState) {
			if st == http.StateClosed {
				mu.Lock()
				closedCount++
				mu.Unlock()
			}
		},
	})
	coreSvc := &fakeCoreHandler{}
	syncSvc := &fakeSyncHandler{}
	RegisterCoreService(srv, coreSvc)
	RegisterSyncService(srv, syncSvc)

	ln, err := net.Listen("tcp", "127.0.0.1:0")
	if err != nil {
		t.Fatalf("net.Listen: %v", err)
	}
	serveDone := make(chan error, 1)
	go func() {
		serveDone <- srv.Serve(ln)
	}()

	client := &http.Client{
		Transport: &http.Transport{},
	}
	t.Cleanup(func() {
		client.CloseIdleConnections()
		_ = srv.Close()
		if serveErr := <-serveDone; serveErr != nil && !errors.Is(serveErr, http.ErrServerClosed) {
			t.Errorf("unexpected Serve error: %v", serveErr)
		}
	})

	baseURL := "http://" + ln.Addr().String()

	// 1. CoreService 正常返回 protobuf
	reqPayload, err := proto.Marshal(&corev1.DeliverRunStartRequest{})
	if err != nil {
		t.Fatalf("marshal request: %v", err)
	}
	resp, err := client.Post(baseURL+CoreServicePrefix+"DeliverRunStart", ContentTypeProto, bytes.NewReader(reqPayload))
	if err != nil {
		t.Fatalf("POST DeliverRunStart: %v", err)
	}
	body, _ := io.ReadAll(resp.Body)
	_ = resp.Body.Close()
	if resp.StatusCode != http.StatusOK || resp.Header.Get("Content-Type") != ContentTypeProto {
		t.Fatalf("unexpected response status=%d content-type=%q", resp.StatusCode, resp.Header.Get("Content-Type"))
	}
	var startResp corev1.DeliverRunStartResponse
	if unmarshalErr := proto.Unmarshal(body, &startResp); unmarshalErr != nil {
		t.Fatalf("unmarshal startResp: %v", unmarshalErr)
	}
	if !startResp.GetSuccess() || startResp.GetSessionId() != "s-1" {
		t.Fatalf("unexpected startResp: %+v", &startResp)
	}

	// 2. Empty 响应返回 Content-Length: 0 与空体
	upsertPayload, _ := proto.Marshal(&corev1.UpsertScalarsRequest{SessionId: "s-1"})
	resp2, err := client.Post(baseURL+CoreServicePrefix+"UpsertScalars", ContentTypeProto, bytes.NewReader(upsertPayload))
	if err != nil {
		t.Fatalf("POST UpsertScalars: %v", err)
	}
	body2, _ := io.ReadAll(resp2.Body)
	_ = resp2.Body.Close()
	if resp2.StatusCode != http.StatusOK || len(body2) != 0 || resp2.Header.Get("Content-Length") != "0" {
		t.Fatalf("unexpected Empty response: status=%d len=%d cl=%q", resp2.StatusCode, len(body2), resp2.Header.Get("Content-Length"))
	}

	// 3. SyncService 正常复用同一 Keep-Alive 连接
	resp3, err := client.Post(baseURL+SyncServicePrefix+"DeliverSyncFlush", ContentTypeProto, nil)
	if err != nil {
		t.Fatalf("POST DeliverSyncFlush: %v", err)
	}
	body3, _ := io.ReadAll(resp3.Body)
	_ = resp3.Body.Close()
	var flushResp corev1.DeliverSyncFlushResponse
	if unmarshalErr := proto.Unmarshal(body3, &flushResp); unmarshalErr != nil {
		t.Fatalf("unmarshal flushResp: %v", unmarshalErr)
	}
	if flushResp.GetPath() != "/ws/p/r" {
		t.Fatalf("unexpected flushResp path: %q", flushResp.GetPath())
	}

	mu.Lock()
	gotConns := connCount
	gotClosed := closedCount
	mu.Unlock()
	if gotConns != 1 || gotClosed != 0 {
		t.Fatalf("expected 1 reused Keep-Alive connection with 0 closes, got conns=%d closed=%d", gotConns, gotClosed)
	}
}

func TestTimeoutHeaderPropagatesAndPreservesKeepAliveOn504(t *testing.T) {
	srv := NewServer(Config{})
	coreSvc := &fakeCoreHandler{
		handler: func(method string, ctx context.Context, _ proto.Message) (proto.Message, error) {
			if method == "SpinupService" {
				<-ctx.Done()
				return nil, rpcstatus.Error(rpcstatus.DeadlineExceeded, "timed out in handler")
			}
			return &corev1.DeliverRunStartResponse{Success: true, SessionId: "still-alive"}, nil
		},
	}
	RegisterCoreService(srv, coreSvc)

	ln, err := net.Listen("tcp", "127.0.0.1:0")
	if err != nil {
		t.Fatalf("net.Listen: %v", err)
	}
	serveDone := make(chan error, 1)
	go func() {
		serveDone <- srv.Serve(ln)
	}()

	client := &http.Client{}
	t.Cleanup(func() {
		client.CloseIdleConnections()
		_ = srv.Close()
		if serveErr := <-serveDone; serveErr != nil && !errors.Is(serveErr, http.ErrServerClosed) {
			t.Errorf("unexpected Serve error: %v", serveErr)
		}
	})

	baseURL := "http://" + ln.Addr().String()
	req, _ := http.NewRequest(http.MethodPost, baseURL+CoreServicePrefix+"SpinupService", nil)
	req.Header.Set("Content-Type", ContentTypeProto)
	req.Header.Set(HeaderTimeoutMs, "40")

	resp, err := client.Do(req)
	if err != nil {
		t.Fatalf("SpinupService request failed: %v", err)
	}
	errBody, _ := io.ReadAll(resp.Body)
	_ = resp.Body.Close()
	if resp.StatusCode != http.StatusGatewayTimeout {
		t.Fatalf("status = %d, want 504", resp.StatusCode)
	}
	if resp.Close {
		t.Fatalf("504 response must keep Keep-Alive open")
	}
	var ep errorPayload
	if unmarshalErr := json.Unmarshal(errBody, &ep); unmarshalErr != nil {
		t.Fatalf("unmarshal 504 JSON: %v", unmarshalErr)
	}
	if ep.Code != "DEADLINE_EXCEEDED" || ep.NumericCode != 4 {
		t.Fatalf("unexpected error payload: %+v", ep)
	}

	// 同一 Keep-Alive 连接上后续请求正常成功
	req2, _ := http.NewRequest(http.MethodPost, baseURL+CoreServicePrefix+"DeliverRunStart", nil)
	req2.Header.Set("Content-Type", ContentTypeProto)
	resp2, err := client.Do(req2)
	if err != nil {
		t.Fatalf("follow-up DeliverRunStart failed: %v", err)
	}
	_ = resp2.Body.Close()
	if resp2.StatusCode != http.StatusOK {
		t.Fatalf("follow-up status = %d, want 200", resp2.StatusCode)
	}
}

func TestErrorsPayloadLimitAndUnknownRoutes(t *testing.T) {
	srv := NewServer(Config{MaxMessageBytes: 16})
	coreSvc := &fakeCoreHandler{
		handler: func(method string, _ context.Context, _ proto.Message) (proto.Message, error) {
			if method == "DeliverRunStart" {
				return nil, rpcstatus.Error(rpcstatus.Unauthenticated, "invalid api key")
			}
			return nil, rpcstatus.Error(rpcstatus.FailedPrecondition, "not ready")
		},
	}
	RegisterCoreService(srv, coreSvc)

	ts := httptest.NewServer(srv.mux)
	t.Cleanup(ts.Close)

	client := ts.Client()
	t.Cleanup(client.CloseIdleConnections)

	// 1. 413 Payload Too Large（通过 Content-Length 或 MaxBytesReader 拦截）
	oversized := bytes.Repeat([]byte("a"), 32)
	resp, err := client.Post(ts.URL+CoreServicePrefix+"UpsertScalars", ContentTypeProto, bytes.NewReader(oversized))
	if err != nil {
		t.Fatalf("POST oversized: %v", err)
	}
	body, _ := io.ReadAll(resp.Body)
	_ = resp.Body.Close()
	if resp.StatusCode != http.StatusRequestEntityTooLarge || !resp.Close {
		t.Fatalf("oversized status=%d close=%v, want 413 + Connection: close", resp.StatusCode, resp.Close)
	}
	var ep errorPayload
	_ = json.Unmarshal(body, &ep)
	if ep.Code != "RESOURCE_EXHAUSTED" || ep.NumericCode != 8 {
		t.Fatalf("oversized JSON = %+v, want RESOURCE_EXHAUSTED/8", ep)
	}

	// 2. UNAUTHENTICATED -> 401
	respAuth, err := client.Post(ts.URL+CoreServicePrefix+"DeliverRunStart", ContentTypeProto, nil)
	if err != nil {
		t.Fatalf("POST DeliverRunStart: %v", err)
	}
	bodyAuth, _ := io.ReadAll(respAuth.Body)
	_ = respAuth.Body.Close()
	if respAuth.StatusCode != http.StatusUnauthorized {
		t.Fatalf("auth status = %d, want 401", respAuth.StatusCode)
	}
	_ = json.Unmarshal(bodyAuth, &ep)
	if ep.Code != "UNAUTHENTICATED" || ep.NumericCode != 16 {
		t.Fatalf("auth JSON = %+v, want UNAUTHENTICATED/16", ep)
	}

	// 3. 未知路径 -> 501 UNIMPLEMENTED
	respUnknown, err := client.Post(ts.URL+CoreServicePrefix+"DoesNotExist", ContentTypeProto, nil)
	if err != nil {
		t.Fatalf("POST unknown: %v", err)
	}
	bodyUnknown, _ := io.ReadAll(respUnknown.Body)
	_ = respUnknown.Body.Close()
	if respUnknown.StatusCode != http.StatusNotImplemented {
		t.Fatalf("unknown path status = %d, want 501", respUnknown.StatusCode)
	}
	_ = json.Unmarshal(bodyUnknown, &ep)
	if ep.Code != "UNIMPLEMENTED" || ep.NumericCode != 12 {
		t.Fatalf("unknown JSON = %+v, want UNIMPLEMENTED/12", ep)
	}

	// 4. 非 POST 方法 -> 400 INVALID_ARGUMENT
	respGet, err := client.Get(ts.URL + CoreServicePrefix + "SpinupService")
	if err != nil {
		t.Fatalf("GET SpinupService: %v", err)
	}
	_ = respGet.Body.Close()
	if respGet.StatusCode != http.StatusBadRequest {
		t.Fatalf("GET status = %d, want 400", respGet.StatusCode)
	}

	// 5. 非法 X-SwanLab-Timeout-Ms（负数与溢出值）-> 400 INVALID_ARGUMENT
	for _, rawTimeout := range []string{"-5", "9223372036854775807"} {
		badTimeoutReq, _ := http.NewRequest(http.MethodPost, ts.URL+CoreServicePrefix+"SpinupService", nil)
		badTimeoutReq.Header.Set(HeaderTimeoutMs, rawTimeout)
		respBadTimeout, reqErr := client.Do(badTimeoutReq)
		if reqErr != nil {
			t.Fatalf("bad timeout request (%s): %v", rawTimeout, reqErr)
		}
		_ = respBadTimeout.Body.Close()
		if respBadTimeout.StatusCode != http.StatusBadRequest {
			t.Fatalf("bad timeout (%s) status = %d, want 400", rawTimeout, respBadTimeout.StatusCode)
		}
	}

	// 6. 非法 protobuf -> 400 INVALID_ARGUMENT
	respBadProto, err := client.Post(ts.URL+CoreServicePrefix+"SpinupService", ContentTypeProto, bytes.NewReader([]byte{0xff, 0xff}))
	if err != nil {
		t.Fatalf("bad proto request: %v", err)
	}
	_ = respBadProto.Body.Close()
	if respBadProto.StatusCode != http.StatusBadRequest {
		t.Fatalf("bad proto status = %d, want 400", respBadProto.StatusCode)
	}
}

func TestPanicRecoveryInvalidatesSessionAndDeduplicatesStack(t *testing.T) {
	logDir := t.TempDir()
	console.Reset()
	if err := console.Init(logDir); err != nil {
		t.Fatalf("console.Init: %v", err)
	}
	t.Cleanup(console.Reset)

	var mu sync.Mutex
	var invalidated []string
	srv := NewServer(Config{
		InvalidateSession: func(id string) {
			mu.Lock()
			invalidated = append(invalidated, id)
			mu.Unlock()
		},
	})
	coreSvc := &fakeCoreHandler{
		handler: func(method string, _ context.Context, _ proto.Message) (proto.Message, error) {
			if method == "GetOperationStats" {
				panic("session boom")
			}
			if method == "SpinupService" {
				panic("spinup boom")
			}
			return &corev1.DeliverRunStartResponse{Success: true, SessionId: "ok"}, nil
		},
	}
	RegisterCoreService(srv, coreSvc)

	ts := httptest.NewServer(srv.mux)
	t.Cleanup(ts.Close)
	client := ts.Client()
	t.Cleanup(client.CloseIdleConnections)

	statsPayload, _ := proto.Marshal(&corev1.GetOperationStatsRequest{SessionId: "sess-1"})
	for i := 0; i < 2; i++ {
		resp, err := client.Post(ts.URL+CoreServicePrefix+"GetOperationStats", ContentTypeProto, bytes.NewReader(statsPayload))
		if err != nil {
			t.Fatalf("GetOperationStats #%d: %v", i, err)
		}
		body, _ := io.ReadAll(resp.Body)
		_ = resp.Body.Close()
		if resp.StatusCode != http.StatusInternalServerError {
			t.Fatalf("panic status = %d, want 500", resp.StatusCode)
		}
		var ep errorPayload
		_ = json.Unmarshal(body, &ep)
		if ep.Code != "INTERNAL" || !strings.Contains(ep.Message, "internal panic: session boom") {
			t.Fatalf("unexpected panic payload: %+v", ep)
		}
	}

	respSpin, err := client.Post(ts.URL+CoreServicePrefix+"SpinupService", ContentTypeProto, nil)
	if err != nil {
		t.Fatalf("SpinupService panic: %v", err)
	}
	_ = respSpin.Body.Close()
	if respSpin.StatusCode != http.StatusInternalServerError {
		t.Fatalf("SpinupService panic status = %d, want 500", respSpin.StatusCode)
	}

	// panic 之后服务仍可继续处理正常请求
	respNormal, err := client.Post(ts.URL+CoreServicePrefix+"DeliverRunStart", ContentTypeProto, nil)
	if err != nil {
		t.Fatalf("DeliverRunStart after panic: %v", err)
	}
	_ = respNormal.Body.Close()
	if respNormal.StatusCode != http.StatusOK {
		t.Fatalf("DeliverRunStart after panic status = %d, want 200", respNormal.StatusCode)
	}

	mu.Lock()
	gotInvalidated := append([]string(nil), invalidated...)
	mu.Unlock()
	if len(gotInvalidated) != 2 || gotInvalidated[0] != "sess-1" || gotInvalidated[1] != "sess-1" {
		t.Fatalf("invalidated = %v, want [sess-1 sess-1]", gotInvalidated)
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

func TestServerShutdownAndBodyLimits(t *testing.T) {
	srv := NewServer(Config{MaxMessageBytes: 16})
	RegisterCoreService(srv, &fakeCoreHandler{})

	ln, err := net.Listen("tcp", "127.0.0.1:0")
	if err != nil {
		t.Fatalf("net.Listen: %v", err)
	}
	serveDone := make(chan error, 1)
	go func() {
		serveDone <- srv.Serve(ln)
	}()

	// 1. 通过原始 TCP 发送带 Content-Length 且超限但尚未写满的 chunked 请求，触发 MaxBytesReader
	conn, err := net.DialTimeout("tcp", ln.Addr().String(), 2*time.Second)
	if err != nil {
		t.Fatalf("net.Dial: %v", err)
	}
	rawReq := "POST /swanlab.grpc.core.v1.CoreService/SpinupService HTTP/1.1\r\n" +
		"Host: 127.0.0.1\r\n" +
		"Content-Type: application/proto\r\n" +
		"Transfer-Encoding: chunked\r\n\r\n" +
		"20\r\n" + strings.Repeat("x", 32) + "\r\n0\r\n\r\n"
	if _, writeErr := io.WriteString(conn, rawReq); writeErr != nil {
		t.Fatalf("write raw chunked request: %v", writeErr)
	}
	respBytes, _ := io.ReadAll(conn)
	_ = conn.Close()
	if !strings.Contains(string(respBytes), "413 Request Entity Too Large") && !strings.Contains(string(respBytes), "413 Payload Too Large") {
		t.Fatalf("chunked oversized response = %q, want 413", string(respBytes))
	}

	// 2. Shutdown 正常返回且 Serve 返回 http.ErrServerClosed
	ctx, cancel := context.WithTimeout(context.Background(), 2*time.Second)
	defer cancel()
	if sdErr := srv.Shutdown(ctx); sdErr != nil {
		t.Fatalf("Shutdown: %v", sdErr)
	}
	if serveErr := <-serveDone; !errors.Is(serveErr, http.ErrServerClosed) {
		t.Fatalf("Serve exit err = %v, want http.ErrServerClosed", serveErr)
	}
}

func TestServerUnixDomainSocketRoundTrip(t *testing.T) {
	if runtime.GOOS == "windows" {
		t.Skip("UDS is POSIX-only")
	}
	dir, err := os.MkdirTemp("/tmp", "slh1")
	if err != nil {
		t.Fatalf("mkdtemp: %v", err)
	}
	t.Cleanup(func() { _ = os.RemoveAll(dir) })
	sock := filepath.Join(dir, "core.sock")

	ln, err := net.Listen("unix", sock)
	if err != nil {
		t.Fatalf("net.Listen unix: %v", err)
	}
	srv := NewServer(Config{})
	RegisterCoreService(srv, &fakeCoreHandler{})
	serveDone := make(chan error, 1)
	go func() {
		serveDone <- srv.Serve(ln)
	}()

	client := &http.Client{
		Transport: &http.Transport{
			DialContext: func(ctx context.Context, _, _ string) (net.Conn, error) {
				var d net.Dialer
				return d.DialContext(ctx, "unix", sock)
			},
		},
	}
	t.Cleanup(func() {
		client.CloseIdleConnections()
		_ = srv.Close()
		if serveErr := <-serveDone; serveErr != nil && !errors.Is(serveErr, http.ErrServerClosed) {
			t.Errorf("unexpected Serve error: %v", serveErr)
		}
	})

	resp, err := client.Post("http://unix"+CoreServicePrefix+"SpinupService", ContentTypeProto, nil)
	if err != nil {
		t.Fatalf("POST via UDS: %v", err)
	}
	_ = resp.Body.Close()
	if resp.StatusCode != http.StatusOK {
		t.Fatalf("UDS SpinupService status = %d, want 200", resp.StatusCode)
	}
}

type slowBodyReader struct {
	payload []byte
	delay   time.Duration
	sent    bool
}

func (r *slowBodyReader) Read(p []byte) (int, error) {
	if !r.sent {
		time.Sleep(r.delay)
		r.sent = true
		n := copy(p, r.payload)
		r.payload = r.payload[n:]
		if len(r.payload) == 0 {
			return n, io.EOF
		}
		return n, nil
	}
	if len(r.payload) == 0 {
		return 0, io.EOF
	}
	n := copy(p, r.payload)
	r.payload = r.payload[n:]
	if len(r.payload) == 0 {
		return n, io.EOF
	}
	return n, nil
}

func TestTimeoutBudgetSharedAcrossBodyReadAndHandler(t *testing.T) {
	var handlerCalls int
	var mu sync.Mutex
	coreSvc := &fakeCoreHandler{
		handler: func(method string, ctx context.Context, _ proto.Message) (proto.Message, error) {
			if method == "GetOperationStats" {
				mu.Lock()
				handlerCalls++
				mu.Unlock()
				return &corev1.GetOperationStatsResponse{Success: true}, nil
			}
			if method == "DeliverRunStart" {
				<-ctx.Done()
				return nil, ctx.Err()
			}
			return &corev1.SpinupServiceResponse{}, nil
		},
	}

	srv := NewServer(Config{})
	RegisterCoreService(srv, coreSvc)
	ts := httptest.NewServer(srv.mux)
	defer ts.Close()

	client := ts.Client()
	statsPayload, err := proto.Marshal(&corev1.GetOperationStatsRequest{SessionId: "s-1"})
	if err != nil {
		t.Fatalf("marshal stats req: %v", err)
	}

	// 1. 慢速 body（90ms）超出统一预算（40ms），读完后直接返回 504 且不调用 handler，Keep-Alive 保持可用。
	slowReq, err := http.NewRequest(
		http.MethodPost,
		ts.URL+CoreServicePrefix+"GetOperationStats",
		&slowBodyReader{payload: statsPayload, delay: 90 * time.Millisecond},
	)
	if err != nil {
		t.Fatalf("new slow stats req: %v", err)
	}
	slowReq.ContentLength = int64(len(statsPayload))
	slowReq.Header.Set("Content-Type", ContentTypeProto)
	slowReq.Header.Set(HeaderTimeoutMs, "40")

	respSlow, err := client.Do(slowReq)
	if err != nil {
		t.Fatalf("slow stats req failed: %v", err)
	}
	bodySlow, _ := io.ReadAll(respSlow.Body)
	_ = respSlow.Body.Close()
	if respSlow.StatusCode != http.StatusGatewayTimeout {
		t.Fatalf("slow body status = %d, want 504 (body=%s)", respSlow.StatusCode, string(bodySlow))
	}
	var errPayload errorPayload
	if unmarshalErr := json.Unmarshal(bodySlow, &errPayload); unmarshalErr != nil {
		t.Fatalf("unmarshal 504 body: %v", unmarshalErr)
	}
	if errPayload.Code != "DEADLINE_EXCEEDED" {
		t.Fatalf("504 code = %q, want DEADLINE_EXCEEDED", errPayload.Code)
	}
	mu.Lock()
	gotCalls := handlerCalls
	mu.Unlock()
	if gotCalls != 0 {
		t.Fatalf("handler called %d times after deadline expired during body read, want 0", gotCalls)
	}

	// 2. 慢速 body（80ms）消耗部分预算（总预算 160ms）+ 阻塞 handler：handler 仅继承剩余预算而非重置 160ms。
	startPayload, err := proto.Marshal(&corev1.DeliverRunStartRequest{})
	if err != nil {
		t.Fatalf("marshal start req: %v", err)
	}
	blockingReq, err := http.NewRequest(
		http.MethodPost,
		ts.URL+CoreServicePrefix+"DeliverRunStart",
		&slowBodyReader{payload: startPayload, delay: 80 * time.Millisecond},
	)
	if err != nil {
		t.Fatalf("new blocking start req: %v", err)
	}
	blockingReq.ContentLength = int64(len(startPayload))
	blockingReq.Header.Set("Content-Type", ContentTypeProto)
	blockingReq.Header.Set(HeaderTimeoutMs, "160")

	begin := time.Now()
	respBlock, err := client.Do(blockingReq)
	elapsed := time.Since(begin)
	if err != nil {
		t.Fatalf("blocking start req failed: %v", err)
	}
	_ = respBlock.Body.Close()
	if respBlock.StatusCode != http.StatusGatewayTimeout {
		t.Fatalf("blocking handler status = %d, want 504", respBlock.StatusCode)
	}
	// 若读完 body 后重置预算，总耗时将 >= 240ms；共享绝对 deadline 时应在约 160ms 处返回。
	if elapsed >= 230*time.Millisecond {
		t.Fatalf("blocking handler deadline appears reset after body read: elapsed=%s, want < 230ms", elapsed)
	}
}
