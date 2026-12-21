// Package server 同时承载本地 HTTP/1.1 + Protobuf Unary 服务端传输层与生命周期控制。
package server

import (
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"math"
	"net"
	"net/http"
	"os"
	"runtime/debug"
	"sort"
	"strconv"
	"strings"
	"sync"
	"time"

	"google.golang.org/protobuf/proto"
	"google.golang.org/protobuf/types/known/emptypb"

	"github.com/swanhubx/swanlab/core/internal/pkg/console"
	"github.com/swanhubx/swanlab/core/internal/pkg/rpcstatus"
	corev1 "github.com/swanhubx/swanlab/core/proto/swanlab/grpc/core/v1"
)

const (
	// DefaultMaxMessageBytes 为单条 Protobuf 请求体的默认字节上限（4 MiB）。
	DefaultMaxMessageBytes int64 = 4 << 20

	// ContentTypeProto 与 ContentTypeJSON 定义成功/失败响应的媒体类型。
	ContentTypeProto = "application/proto"
	ContentTypeJSON  = "application/json"

	// HeaderTimeoutMs 透传单次 RPC 业务超时预算（正整数毫秒）。
	HeaderTimeoutMs = "X-SwanLab-Timeout-Ms"

	// CoreServicePrefix 与 SyncServicePrefix 为两个业务服务的路径前缀。
	CoreServicePrefix = "/swanlab.grpc.core.v1.CoreService/"
	SyncServicePrefix = "/swanlab.grpc.core.v1.CoreSyncService/"

	// bodyReadGrace 为读请求体设置的额外宽限时间，避免正常发送临界误杀。
	bodyReadGrace = 500 * time.Millisecond
)

// CoreHandler 定义 CoreService 的 13 个 Unary 业务方法契约。
type CoreHandler interface {
	SpinupService(context.Context, *corev1.SpinupServiceRequest) (*corev1.SpinupServiceResponse, error)
	TeardownService(context.Context, *corev1.TeardownServiceRequest) (*corev1.TeardownServiceResponse, error)
	DeliverRunStart(context.Context, *corev1.DeliverRunStartRequest) (*corev1.DeliverRunStartResponse, error)
	UpsertColumns(context.Context, *corev1.UpsertColumnsRequest) (*emptypb.Empty, error)
	UpsertScalars(context.Context, *corev1.UpsertScalarsRequest) (*emptypb.Empty, error)
	UpsertMedia(context.Context, *corev1.UpsertMediaRequest) (*emptypb.Empty, error)
	UpsertHistograms(context.Context, *corev1.UpsertHistogramsRequest) (*emptypb.Empty, error)
	UpsertLogs(context.Context, *corev1.UpsertLogsRequest) (*emptypb.Empty, error)
	UpsertSaves(context.Context, *corev1.UpsertSavesRequest) (*emptypb.Empty, error)
	DeliverRunFinish(context.Context, *corev1.DeliverRunFinishRequest) (*corev1.DeliverRunFinishResponse, error)
	GetOperationStats(context.Context, *corev1.GetOperationStatsRequest) (*corev1.GetOperationStatsResponse, error)
	ConfirmRunFinish(context.Context, *corev1.ConfirmRunFinishRequest) (*corev1.ConfirmRunFinishResponse, error)
	ResumeRunSession(context.Context, *corev1.ResumeRunSessionRequest) (*corev1.ResumeRunSessionResponse, error)
}

// SyncHandler 定义 CoreSyncService 的 4 个 Unary 业务方法契约。
type SyncHandler interface {
	DeliverSyncStart(context.Context, *corev1.DeliverSyncStartRequest) (*corev1.DeliverSyncStartResponse, error)
	DeliverSyncFlush(context.Context, *emptypb.Empty) (*corev1.DeliverSyncFlushResponse, error)
	GetOperationStats(context.Context, *emptypb.Empty) (*corev1.GetOperationStatsResponse, error)
	ConfirmSyncFinish(context.Context, *emptypb.Empty) (*corev1.ConfirmSyncFinishResponse, error)
}

// Config 配置 HTTP/1.1 服务端的消息上限、连接生命周期钩子与 panic 会话失效回调。
type Config struct {
	MaxMessageBytes   int64
	ConnContext       func(context.Context, net.Conn) context.Context
	ConnState         func(net.Conn, http.ConnState)
	InvalidateSession func(string)
}

// Server 封装基于标准库 net/http.Server 的 Unary Protobuf 服务端。
type Server struct {
	httpServer      *http.Server
	mux             *http.ServeMux
	maxMessageBytes int64
	invalidate      func(string)

	loggedStack sync.Map

	pathsMu sync.Mutex
	paths   map[string]struct{}
}

// NewServer 创建 HTTP/1.1 服务端。
// 本地 UDS / 回环不启用 ReadHeaderTimeout 与 IdleTimeout，避免长时训练空闲或预建连接被误断开。
func NewServer(cfg Config) *Server {
	maxBytes := cfg.MaxMessageBytes
	if maxBytes <= 0 {
		maxBytes = DefaultMaxMessageBytes
	}
	mux := http.NewServeMux()
	srv := &Server{
		mux:             mux,
		maxMessageBytes: maxBytes,
		invalidate:      cfg.InvalidateSession,
		paths:           make(map[string]struct{}),
	}
	mux.HandleFunc("/", func(w http.ResponseWriter, r *http.Request) {
		writeRPCError(w, rpcstatus.Errorf(rpcstatus.Unimplemented, "unknown rpc method: %s", r.URL.Path))
	})
	srv.httpServer = &http.Server{
		Handler:           mux,
		ReadHeaderTimeout: 0,
		IdleTimeout:       0,
		ConnContext:       cfg.ConnContext,
		ConnState:         cfg.ConnState,
	}
	return srv
}

// Serve 在指定 Listener 上接收并处理 HTTP/1.1 请求。
func (s *Server) Serve(ln net.Listener) error {
	return s.httpServer.Serve(ln)
}

// Shutdown 优雅关闭服务端并等待在途请求完成，满足 StoppableServer 接口。
func (s *Server) Shutdown(ctx context.Context) error {
	return s.httpServer.Shutdown(ctx)
}

// Close 立即关闭服务端监听与活跃连接，满足 StoppableServer 接口。
func (s *Server) Close() error {
	return s.httpServer.Close()
}

// RegisteredPaths 返回已注册的全部 RPC 路径（按字典序排列）。
func (s *Server) RegisteredPaths() []string {
	s.pathsMu.Lock()
	defer s.pathsMu.Unlock()
	out := make([]string, 0, len(s.paths))
	for p := range s.paths {
		out = append(out, p)
	}
	sort.Strings(out)
	return out
}

// RegisterCoreService 静态注册 CoreService 的 13 个 Unary 方法。
func RegisterCoreService(s *Server, svc CoreHandler) {
	RegisterUnary(s, CoreServicePrefix+"SpinupService", svc.SpinupService)
	RegisterUnary(s, CoreServicePrefix+"TeardownService", svc.TeardownService)
	RegisterUnary(s, CoreServicePrefix+"DeliverRunStart", svc.DeliverRunStart)
	RegisterUnary(s, CoreServicePrefix+"UpsertColumns", svc.UpsertColumns)
	RegisterUnary(s, CoreServicePrefix+"UpsertScalars", svc.UpsertScalars)
	RegisterUnary(s, CoreServicePrefix+"UpsertMedia", svc.UpsertMedia)
	RegisterUnary(s, CoreServicePrefix+"UpsertHistograms", svc.UpsertHistograms)
	RegisterUnary(s, CoreServicePrefix+"UpsertLogs", svc.UpsertLogs)
	RegisterUnary(s, CoreServicePrefix+"UpsertSaves", svc.UpsertSaves)
	RegisterUnary(s, CoreServicePrefix+"DeliverRunFinish", svc.DeliverRunFinish)
	RegisterUnary(s, CoreServicePrefix+"GetOperationStats", svc.GetOperationStats)
	RegisterUnary(s, CoreServicePrefix+"ConfirmRunFinish", svc.ConfirmRunFinish)
	RegisterUnary(s, CoreServicePrefix+"ResumeRunSession", svc.ResumeRunSession)
}

// RegisterSyncService 静态注册 CoreSyncService 的 4 个 Unary 方法。
func RegisterSyncService(s *Server, svc SyncHandler) {
	RegisterUnary(s, SyncServicePrefix+"DeliverSyncStart", svc.DeliverSyncStart)
	RegisterUnary(s, SyncServicePrefix+"DeliverSyncFlush", svc.DeliverSyncFlush)
	RegisterUnary(s, SyncServicePrefix+"GetOperationStats", svc.GetOperationStats)
	RegisterUnary(s, SyncServicePrefix+"ConfirmSyncFinish", svc.ConfirmSyncFinish)
}

type protoPtr[T any] interface {
	*T
	proto.Message
}

type sessionRequest interface {
	GetSessionId() string
}

// RegisterUnary 注册单个 Unary Protobuf 路由，集中处理方法校验、消息上限、超时注入、编解码与 Panic 恢复。
func RegisterUnary[Req any, Resp any, PReq protoPtr[Req], PResp protoPtr[Resp]](
	s *Server,
	path string,
	handler func(context.Context, PReq) (PResp, error),
) {
	s.pathsMu.Lock()
	s.paths[path] = struct{}{}
	s.pathsMu.Unlock()

	s.mux.HandleFunc(path, func(w http.ResponseWriter, r *http.Request) {
		if r.Method != http.MethodPost {
			writeRPCError(w, rpcstatus.Errorf(rpcstatus.InvalidArgument, "unsupported HTTP method %q, want POST", r.Method))
			return
		}

		timeout, hasTimeout, timeoutErr := parseTimeoutHeader(r.Header)
		if timeoutErr != nil {
			writeRPCError(w, timeoutErr)
			return
		}

		ctx := r.Context()
		var deadline time.Time
		if hasTimeout {
			deadline = time.Now().Add(timeout)
			var cancel context.CancelFunc
			ctx, cancel = context.WithDeadline(ctx, deadline)
			defer cancel()
		}

		if r.ContentLength > s.maxMessageBytes {
			w.Header().Set("Connection", "close")
			writeRPCError(w, rpcstatus.ErrorWithHTTPStatus(
				rpcstatus.ResourceExhausted,
				http.StatusRequestEntityTooLarge,
				fmt.Sprintf("request size %d exceeds limit %d", r.ContentLength, s.maxMessageBytes),
			))
			return
		}

		body, bodyErr := readRequestBody(w, r, s.maxMessageBytes, deadline, hasTimeout)
		if bodyErr != nil {
			w.Header().Set("Connection", "close")
			writeRPCError(w, bodyErr)
			return
		}

		if ctxErr := ctx.Err(); ctxErr != nil {
			writeRPCError(w, ctxErr)
			return
		}

		var reqZero Req
		req := PReq(&reqZero)
		if unmarshalErr := proto.Unmarshal(body, req); unmarshalErr != nil {
			writeRPCError(w, rpcstatus.Errorf(rpcstatus.InvalidArgument, "invalid protobuf payload: %v", unmarshalErr))
			return
		}

		resp, callErr := callWithRecover(s, path, req, func() (PResp, error) {
			return handler(ctx, req)
		})
		if callErr != nil {
			writeRPCError(w, callErr)
			return
		}

		payload, marshalErr := proto.Marshal(resp)
		if marshalErr != nil {
			writeRPCError(w, rpcstatus.Errorf(rpcstatus.Internal, "marshal response: %v", marshalErr))
			return
		}

		w.Header().Set("Content-Type", ContentTypeProto)
		w.Header().Set("Content-Length", strconv.Itoa(len(payload)))
		w.WriteHeader(http.StatusOK)
		if len(payload) > 0 {
			_, _ = w.Write(payload)
		}
	})
}

func callWithRecover[Resp any, PResp protoPtr[Resp]](
	s *Server,
	path string,
	req any,
	fn func() (PResp, error),
) (resp PResp, err error) {
	defer func() {
		if recovered := recover(); recovered != nil {
			if _, seen := s.loggedStack.LoadOrStore(path, struct{}{}); !seen {
				console.Errorf("panic in RPC %s: %v\n%s", path, recovered, debug.Stack())
			} else {
				console.Errorf("panic in RPC %s: %v (stack suppressed)", path, recovered)
			}
			if s.invalidate != nil {
				if sr, ok := req.(sessionRequest); ok {
					if sid := sr.GetSessionId(); sid != "" {
						s.invalidate(sid)
					}
				}
			}
			resp = nil
			err = rpcstatus.Errorf(rpcstatus.Internal, "internal panic: %v", recovered)
		}
	}()
	return fn()
}

const maxTimeoutMs = (math.MaxInt64 - int64(bodyReadGrace)) / int64(time.Millisecond)

func parseTimeoutHeader(h http.Header) (time.Duration, bool, error) {
	values, exists := h[http.CanonicalHeaderKey(HeaderTimeoutMs)]
	if !exists {
		return 0, false, nil
	}
	raw := ""
	if len(values) > 0 {
		raw = strings.TrimSpace(values[0])
	}
	ms, parseErr := strconv.ParseInt(raw, 10, 64)
	if parseErr != nil || ms <= 0 || ms > maxTimeoutMs {
		return 0, false, rpcstatus.Errorf(rpcstatus.InvalidArgument, "invalid %s header: %q", HeaderTimeoutMs, raw)
	}
	return time.Duration(ms) * time.Millisecond, true, nil
}

func readRequestBody(
	w http.ResponseWriter,
	r *http.Request,
	maxBytes int64,
	deadline time.Time,
	hasDeadline bool,
) ([]byte, error) {
	rc := http.NewResponseController(w)
	if hasDeadline {
		if dlErr := rc.SetReadDeadline(deadline.Add(bodyReadGrace)); dlErr != nil && !errors.Is(dlErr, http.ErrNotSupported) {
			console.Debugf("set request body read deadline failed: %v", dlErr)
		}
		defer func() {
			_ = rc.SetReadDeadline(time.Time{})
		}()
	}

	limited := http.MaxBytesReader(w, r.Body, maxBytes)
	body, readErr := io.ReadAll(limited)
	if readErr == nil {
		return body, nil
	}

	var maxErr *http.MaxBytesError
	if errors.As(readErr, &maxErr) {
		return nil, rpcstatus.ErrorWithHTTPStatus(
			rpcstatus.ResourceExhausted,
			http.StatusRequestEntityTooLarge,
			fmt.Sprintf("request size exceeds limit %d", maxErr.Limit),
		)
	}
	var netErr net.Error
	if (errors.As(readErr, &netErr) && netErr.Timeout()) || errors.Is(readErr, os.ErrDeadlineExceeded) {
		return nil, rpcstatus.Error(rpcstatus.DeadlineExceeded, "request body read timeout")
	}
	return nil, rpcstatus.Errorf(rpcstatus.InvalidArgument, "read request body: %v", readErr)
}

type errorPayload struct {
	Code        string `json:"code"`
	NumericCode uint32 `json:"numeric_code"`
	Message     string `json:"message"`
}

func writeRPCError(w http.ResponseWriter, err error) {
	se := rpcstatus.FromError(err)
	if se == nil {
		se = rpcstatus.FromError(rpcstatus.Error(rpcstatus.Internal, "unknown error"))
	}
	body, marshalErr := json.Marshal(errorPayload{
		Code:        se.Code().String(),
		NumericCode: se.Code().NumericCode(),
		Message:     se.Message(),
	})
	if marshalErr != nil {
		body = []byte(`{"code":"INTERNAL","numeric_code":13,"message":"failed to encode error"}`)
	}
	w.Header().Set("Content-Type", ContentTypeJSON)
	w.Header().Set("Content-Length", strconv.Itoa(len(body)))
	w.WriteHeader(se.HTTPStatus())
	_, _ = w.Write(body)
}
