package service

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"net"
	"net/http"
	"strconv"
	"sync"
	"testing"
	"time"

	"google.golang.org/protobuf/proto"
	"google.golang.org/protobuf/types/known/emptypb"

	"github.com/swanhubx/swanlab/core/internal/pkg/rpcstatus"
	"github.com/swanhubx/swanlab/core/internal/server"
	corev1 "github.com/swanhubx/swanlab/core/proto/swanlab/grpc/core/v1"
)

// httpTestClient 为 service 单测提供基于 HTTP/1.1 Keep-Alive + Protobuf 的测试客户端，
// 并在 Close() 时显式关闭底层跟踪的 net.Conn（包含在途请求连接），模拟客户端断连。
type httpTestClient struct {
	baseURL    string
	httpClient *http.Client
	transport  *http.Transport

	mu     sync.Mutex
	closed bool
	conns  []net.Conn
}

func newHTTPTestClient(t *testing.T, addr string) *httpTestClient {
	t.Helper()
	tc := &httpTestClient{
		baseURL: "http://" + addr,
	}
	tc.transport = &http.Transport{
		MaxIdleConns: 4,
		DialContext: func(ctx context.Context, network, dialAddr string) (net.Conn, error) {
			var d net.Dialer
			c, err := d.DialContext(ctx, network, dialAddr)
			if err != nil {
				return nil, err
			}
			tc.mu.Lock()
			if tc.closed {
				tc.mu.Unlock()
				_ = c.Close()
				return nil, net.ErrClosed
			}
			tc.conns = append(tc.conns, c)
			tc.mu.Unlock()
			return c, nil
		},
	}
	tc.httpClient = &http.Client{Transport: tc.transport}
	t.Cleanup(func() {
		_ = tc.Close()
	})
	return tc
}

func (c *httpTestClient) Close() error {
	c.mu.Lock()
	if c.closed {
		c.mu.Unlock()
		return nil
	}
	c.closed = true
	conns := c.conns
	c.conns = nil
	c.mu.Unlock()

	for _, conn := range conns {
		_ = conn.Close()
	}
	c.httpClient.CloseIdleConnections()
	return nil
}

type httpErrorBody struct {
	Code        string `json:"code"`
	NumericCode uint32 `json:"numeric_code"`
	Message     string `json:"message"`
}

func callHTTPProto[Req any, Resp any, PReq interface {
	*Req
	proto.Message
}, PResp interface {
	*Resp
	proto.Message
}](ctx context.Context, c *httpTestClient, path string, in PReq) (PResp, error) {
	payload, err := proto.Marshal(in)
	if err != nil {
		return nil, err
	}
	req, err := http.NewRequestWithContext(ctx, http.MethodPost, c.baseURL+path, bytes.NewReader(payload))
	if err != nil {
		return nil, err
	}
	req.Header.Set("Content-Type", server.ContentTypeProto)
	if deadline, ok := ctx.Deadline(); ok {
		ms := max(time.Until(deadline).Milliseconds(), 1)
		req.Header.Set(server.HeaderTimeoutMs, strconv.FormatInt(ms, 10))
	}

	resp, err := c.httpClient.Do(req)
	if err != nil {
		c.mu.Lock()
		wasClosed := c.closed
		c.mu.Unlock()
		if wasClosed || errors.Is(err, net.ErrClosed) || errors.Is(err, context.Canceled) {
			return nil, rpcstatus.Error(rpcstatus.Canceled, err.Error())
		}
		if errors.Is(err, context.DeadlineExceeded) {
			return nil, rpcstatus.Error(rpcstatus.DeadlineExceeded, err.Error())
		}
		return nil, rpcstatus.Error(rpcstatus.Unavailable, err.Error())
	}
	defer func() { _ = resp.Body.Close() }()

	body, readErr := io.ReadAll(resp.Body)
	if readErr != nil {
		return nil, rpcstatus.Error(rpcstatus.Unavailable, readErr.Error())
	}

	if resp.StatusCode != http.StatusOK {
		var eb httpErrorBody
		if jsonErr := json.Unmarshal(body, &eb); jsonErr == nil && eb.Code != "" {
			return nil, rpcstatus.ErrorWithHTTPStatus(rpcstatus.Code(eb.NumericCode), resp.StatusCode, eb.Message)
		}
		return nil, rpcstatus.Error(rpcstatus.Internal, fmt.Sprintf("http status %d: %s", resp.StatusCode, string(body)))
	}

	var zero Resp
	out := PResp(&zero)
	if unmarshalErr := proto.Unmarshal(body, out); unmarshalErr != nil {
		return nil, unmarshalErr
	}
	return out, nil
}

func (c *httpTestClient) SpinupService(ctx context.Context, req *corev1.SpinupServiceRequest) (*corev1.SpinupServiceResponse, error) {
	return callHTTPProto[corev1.SpinupServiceRequest, corev1.SpinupServiceResponse](ctx, c, server.CoreServicePrefix+"SpinupService", req)
}

func (c *httpTestClient) TeardownService(ctx context.Context, req *corev1.TeardownServiceRequest) (*corev1.TeardownServiceResponse, error) {
	return callHTTPProto[corev1.TeardownServiceRequest, corev1.TeardownServiceResponse](ctx, c, server.CoreServicePrefix+"TeardownService", req)
}

func (c *httpTestClient) DeliverRunStart(ctx context.Context, req *corev1.DeliverRunStartRequest) (*corev1.DeliverRunStartResponse, error) {
	return callHTTPProto[corev1.DeliverRunStartRequest, corev1.DeliverRunStartResponse](ctx, c, server.CoreServicePrefix+"DeliverRunStart", req)
}

func (c *httpTestClient) UpsertColumns(ctx context.Context, req *corev1.UpsertColumnsRequest) (*emptypb.Empty, error) {
	return callHTTPProto[corev1.UpsertColumnsRequest, emptypb.Empty](ctx, c, server.CoreServicePrefix+"UpsertColumns", req)
}

func (c *httpTestClient) UpsertScalars(ctx context.Context, req *corev1.UpsertScalarsRequest) (*emptypb.Empty, error) {
	return callHTTPProto[corev1.UpsertScalarsRequest, emptypb.Empty](ctx, c, server.CoreServicePrefix+"UpsertScalars", req)
}

func (c *httpTestClient) UpsertMedia(ctx context.Context, req *corev1.UpsertMediaRequest) (*emptypb.Empty, error) {
	return callHTTPProto[corev1.UpsertMediaRequest, emptypb.Empty](ctx, c, server.CoreServicePrefix+"UpsertMedia", req)
}

func (c *httpTestClient) UpsertHistograms(ctx context.Context, req *corev1.UpsertHistogramsRequest) (*emptypb.Empty, error) {
	return callHTTPProto[corev1.UpsertHistogramsRequest, emptypb.Empty](ctx, c, server.CoreServicePrefix+"UpsertHistograms", req)
}

func (c *httpTestClient) UpsertLogs(ctx context.Context, req *corev1.UpsertLogsRequest) (*emptypb.Empty, error) {
	return callHTTPProto[corev1.UpsertLogsRequest, emptypb.Empty](ctx, c, server.CoreServicePrefix+"UpsertLogs", req)
}

func (c *httpTestClient) UpsertSaves(ctx context.Context, req *corev1.UpsertSavesRequest) (*emptypb.Empty, error) {
	return callHTTPProto[corev1.UpsertSavesRequest, emptypb.Empty](ctx, c, server.CoreServicePrefix+"UpsertSaves", req)
}

func (c *httpTestClient) DeliverRunFinish(ctx context.Context, req *corev1.DeliverRunFinishRequest) (*corev1.DeliverRunFinishResponse, error) {
	return callHTTPProto[corev1.DeliverRunFinishRequest, corev1.DeliverRunFinishResponse](ctx, c, server.CoreServicePrefix+"DeliverRunFinish", req)
}

func (c *httpTestClient) GetOperationStats(ctx context.Context, req *corev1.GetOperationStatsRequest) (*corev1.GetOperationStatsResponse, error) {
	return callHTTPProto[corev1.GetOperationStatsRequest, corev1.GetOperationStatsResponse](ctx, c, server.CoreServicePrefix+"GetOperationStats", req)
}

func (c *httpTestClient) ConfirmRunFinish(ctx context.Context, req *corev1.ConfirmRunFinishRequest) (*corev1.ConfirmRunFinishResponse, error) {
	return callHTTPProto[corev1.ConfirmRunFinishRequest, corev1.ConfirmRunFinishResponse](ctx, c, server.CoreServicePrefix+"ConfirmRunFinish", req)
}

func (c *httpTestClient) ResumeRunSession(ctx context.Context, req *corev1.ResumeRunSessionRequest) (*corev1.ResumeRunSessionResponse, error) {
	return callHTTPProto[corev1.ResumeRunSessionRequest, corev1.ResumeRunSessionResponse](ctx, c, server.CoreServicePrefix+"ResumeRunSession", req)
}

func (c *httpTestClient) DeliverSyncStart(ctx context.Context, req *corev1.DeliverSyncStartRequest) (*corev1.DeliverSyncStartResponse, error) {
	return callHTTPProto[corev1.DeliverSyncStartRequest, corev1.DeliverSyncStartResponse](ctx, c, server.SyncServicePrefix+"DeliverSyncStart", req)
}

func (c *httpTestClient) DeliverSyncFlush(ctx context.Context, req *emptypb.Empty) (*corev1.DeliverSyncFlushResponse, error) {
	return callHTTPProto[emptypb.Empty, corev1.DeliverSyncFlushResponse](ctx, c, server.SyncServicePrefix+"DeliverSyncFlush", req)
}

func (c *httpTestClient) SyncGetOperationStats(ctx context.Context, req *emptypb.Empty) (*corev1.GetOperationStatsResponse, error) {
	return callHTTPProto[emptypb.Empty, corev1.GetOperationStatsResponse](ctx, c, server.SyncServicePrefix+"GetOperationStats", req)
}

func (c *httpTestClient) ConfirmSyncFinish(ctx context.Context, req *emptypb.Empty) (*corev1.ConfirmSyncFinishResponse, error) {
	return callHTTPProto[emptypb.Empty, corev1.ConfirmSyncFinishResponse](ctx, c, server.SyncServicePrefix+"ConfirmSyncFinish", req)
}
