package main

import (
	"bytes"
	"context"
	"encoding/json"
	"fmt"
	"io"
	"net"
	"net/http"
	"sync"
	"testing"

	"google.golang.org/protobuf/proto"

	"github.com/swanhubx/swanlab/core/internal/pkg/portinfo"
	"github.com/swanhubx/swanlab/core/internal/rpcstatus"
	"github.com/swanhubx/swanlab/core/internal/transport/http1"
)

type mainHTTPClient struct {
	httpClient *http.Client
	transport  *http.Transport

	mu     sync.Mutex
	closed bool
	conns  []net.Conn
}

func dialPortInfoHTTP(t *testing.T, info portinfo.Info) *mainHTTPClient {
	t.Helper()
	if info.UnixPath != "" {
		return newMainHTTPClient(t, "unix", info.UnixPath)
	}
	return newMainHTTPClient(t, "tcp", fmt.Sprintf("127.0.0.1:%d", info.SockPort))
}

func newMainHTTPClient(t *testing.T, network, addr string) *mainHTTPClient {
	t.Helper()
	mc := &mainHTTPClient{}
	mc.transport = &http.Transport{
		DisableKeepAlives: false,
		MaxIdleConns:      4,
		DialContext: func(ctx context.Context, _, _ string) (net.Conn, error) {
			var d net.Dialer
			c, err := d.DialContext(ctx, network, addr)
			if err != nil {
				return nil, err
			}
			mc.mu.Lock()
			if mc.closed {
				mc.mu.Unlock()
				_ = c.Close()
				return nil, net.ErrClosed
			}
			mc.conns = append(mc.conns, c)
			mc.mu.Unlock()
			return c, nil
		},
	}
	mc.httpClient = &http.Client{Transport: mc.transport}
	t.Cleanup(func() {
		_ = mc.Close()
	})
	return mc
}

func (c *mainHTTPClient) Close() error {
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

type mainHTTPError struct {
	Code        string `json:"code"`
	NumericCode uint32 `json:"numeric_code"`
	Message     string `json:"message"`
}

func callMainHTTP[Req any, Resp any, PReq interface {
	*Req
	proto.Message
}, PResp interface {
	*Resp
	proto.Message
}](ctx context.Context, c *mainHTTPClient, path string, in PReq) (PResp, error) {
	payload, err := proto.Marshal(in)
	if err != nil {
		return nil, err
	}
	req, err := http.NewRequestWithContext(ctx, http.MethodPost, "http://swanlab-core"+path, bytes.NewReader(payload))
	if err != nil {
		return nil, err
	}
	req.Header.Set("Content-Type", http1.ContentTypeProto)

	resp, err := c.httpClient.Do(req)
	if err != nil {
		return nil, err
	}
	defer func() { _ = resp.Body.Close() }()

	body, readErr := io.ReadAll(resp.Body)
	if readErr != nil {
		return nil, readErr
	}
	if resp.StatusCode != http.StatusOK {
		var eb mainHTTPError
		if jsonErr := json.Unmarshal(body, &eb); jsonErr == nil && eb.Code != "" {
			return nil, rpcstatus.ErrorWithHTTPStatus(rpcstatus.Code(eb.NumericCode), resp.StatusCode, eb.Message)
		}
		return nil, rpcstatus.Errorf(rpcstatus.Internal, "http %d: %s", resp.StatusCode, string(body))
	}

	var zero Resp
	out := PResp(&zero)
	if unmarshalErr := proto.Unmarshal(body, out); unmarshalErr != nil {
		return nil, unmarshalErr
	}
	return out, nil
}
