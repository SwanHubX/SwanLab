// TODO(auth-legacy-cookie): remove this test file together with auth_legacy_cookie.go after identify >= v2.1 rollout.
package client

import (
	"context"
	"fmt"
	"net/http"
	"strings"
	"sync"
	"sync/atomic"
	"testing"
	"time"

	"github.com/swanhubx/swanlab/core/internal/clienttest"
)

func writeLegacyLogin(w http.ResponseWriter, sid, username string) {
	clienttest.WriteJSON(w, http.StatusOK, map[string]any{
		"sid":       sid,
		"expiredAt": "2999-01-01T00:00:00.000000Z",
		"userInfo":  map[string]string{"username": username},
	})
}

func serveLegacyLogin(cloud *clienttest.Cloud, sid, username string) {
	cloud.Handle(http.MethodPost, loginRoute, func(w http.ResponseWriter, _ *http.Request) {
		writeLegacyLogin(w, sid, username)
	})
}

// TestLegacyCookieFallback 覆盖探测返回 404 时回退为 Cookie 登录，后续只带 sid Cookie。
func TestLegacyCookieFallback(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	serveLegacyLogin(cloud, "sid-xyz", "legacy")
	cloud.ServeJSON(http.MethodPost, "/api/house/metrics", http.StatusOK, map[string]any{"ok": true})

	clock := clienttest.NewClock()
	authed, err := New(context.Background(), cloud.URL(), "legacy-key", Options{Now: clock.Now, Sleep: clock.Sleep})
	if err != nil {
		t.Fatalf("create legacy client: %v", err)
	}
	if got := authed.Username(); got != "legacy" {
		t.Fatalf("username = %q, want legacy", got)
	}
	if got := authed.AuthMode(); got != AuthModeSessionCookie {
		t.Fatalf("auth mode = %q, want %q", got, AuthModeSessionCookie)
	}

	loginReqs := cloud.RequestsFor(http.MethodPost, loginRoute)
	if len(loginReqs) != 1 {
		t.Fatalf("login requests = %d, want 1", len(loginReqs))
	}
	if got := loginReqs[0].Header.Get("authorization"); got != "legacy-key" {
		t.Fatalf("login authorization = %q, want raw api key", got)
	}

	if _, err := authed.Do(context.Background(), metricsRequest()); err != nil {
		t.Fatalf("do request: %v", err)
	}
	metricsReqs := cloud.RequestsFor(http.MethodPost, "/api/house/metrics")
	if len(metricsReqs) != 1 {
		t.Fatalf("metrics requests = %d, want 1", len(metricsReqs))
	}
	if got := metricsReqs[0].Header.Get("Authorization"); got != "" {
		t.Fatalf("legacy mode must not send ApiKey header, got %q", got)
	}
	if cookie := metricsReqs[0].Header.Get("Cookie"); !strings.Contains(cookie, "sid=sid-xyz") {
		t.Fatalf("legacy Cookie = %q, want sid cookie", cookie)
	}
}

// TestLegacyCookieFallbackOnRejectedProbe 覆盖探测返回 401/403 时回退到 Cookie 登录。
func TestLegacyCookieFallbackOnRejectedProbe(t *testing.T) {
	for _, status := range []int{http.StatusUnauthorized, http.StatusForbidden} {
		t.Run(http.StatusText(status), func(t *testing.T) {
			cloud := clienttest.NewCloud(t)
			cloud.ServeJSON(http.MethodGet, verifyRoute, status, map[string]string{
				"code": "unauthorized", "message": "ApiKey authentication is not enabled",
			})
			serveLegacyLogin(cloud, "sid-legacy", "legacy")
			cloud.ServeJSON(http.MethodPost, "/api/house/metrics", http.StatusOK, map[string]any{"ok": true})

			clock := clienttest.NewClock()
			authed, err := New(context.Background(), cloud.URL(), "smoke-key", Options{Now: clock.Now, Sleep: clock.Sleep})
			if err != nil {
				t.Fatalf("create legacy client: %v", err)
			}
			if got := authed.AuthMode(); got != AuthModeSessionCookie {
				t.Fatalf("auth mode = %q, want %q", got, AuthModeSessionCookie)
			}

			if _, err := authed.Do(context.Background(), metricsRequest()); err != nil {
				t.Fatalf("do request: %v", err)
			}
			reqs := cloud.RequestsFor(http.MethodPost, "/api/house/metrics")
			if len(reqs) != 1 {
				t.Fatalf("metrics requests = %d, want 1", len(reqs))
			}
			if got := reqs[0].Header.Get("Authorization"); got != "" {
				t.Fatalf("legacy mode must not send ApiKey header, got %q", got)
			}
			if cookie := reqs[0].Header.Get("Cookie"); !strings.Contains(cookie, "sid=sid-legacy") {
				t.Fatalf("legacy Cookie = %q, want sid cookie", cookie)
			}
		})
	}
}

// TestLegacyCookieFallbackOnInvalidVerifyPayload 覆盖探测返回 200 但响应体不可用（HTML 或缺字段）时回退 Cookie。
func TestLegacyCookieFallbackOnInvalidVerifyPayload(t *testing.T) {
	cases := []struct {
		name    string
		handler http.HandlerFunc
	}{
		{
			name: "html_fallback_page",
			handler: func(w http.ResponseWriter, _ *http.Request) {
				w.Header().Set("Content-Type", "text/html")
				w.WriteHeader(http.StatusOK)
				_, _ = w.Write([]byte("<html><body>SwanLab</body></html>"))
			},
		},
		{
			name: "missing_profile_fields",
			handler: func(w http.ResponseWriter, _ *http.Request) {
				clienttest.WriteJSON(w, http.StatusOK, map[string]any{"uid": 0, "username": ""})
			},
		},
	}

	for _, tc := range cases {
		t.Run(tc.name, func(t *testing.T) {
			cloud := clienttest.NewCloud(t)
			cloud.Handle(http.MethodGet, verifyRoute, tc.handler)
			serveLegacyLogin(cloud, "sid-html-fallback", "legacy")
			cloud.ServeJSON(http.MethodPost, "/api/house/metrics", http.StatusOK, map[string]any{"ok": true})

			clock := clienttest.NewClock()
			authed, err := New(context.Background(), cloud.URL(), "smoke-key", Options{Now: clock.Now, Sleep: clock.Sleep})
			if err != nil {
				t.Fatalf("create client: %v", err)
			}
			if got := authed.AuthMode(); got != AuthModeSessionCookie {
				t.Fatalf("auth mode = %q, want %q", got, AuthModeSessionCookie)
			}
			if _, err := authed.Do(context.Background(), metricsRequest()); err != nil {
				t.Fatalf("do request: %v", err)
			}
			reqs := cloud.RequestsFor(http.MethodPost, "/api/house/metrics")
			if len(reqs) != 1 {
				t.Fatalf("metrics requests = %d, want 1", len(reqs))
			}
			if got := reqs[0].Header.Get("Authorization"); got != "" {
				t.Fatalf("Authorization = %q, want empty", got)
			}
			if cookie := reqs[0].Header.Get("Cookie"); !strings.Contains(cookie, "sid=sid-html-fallback") {
				t.Fatalf("Cookie = %q, want sid=sid-html-fallback", cookie)
			}
		})
	}
}

// TestRejectedProbeAndRejectedLogin 覆盖探测和 Cookie 登录都返回 401 时必须返回鉴权错误。
func TestRejectedProbeAndRejectedLogin(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	cloud.ServeJSON(http.MethodGet, verifyRoute, http.StatusUnauthorized, map[string]string{
		"code": "unauthorized", "message": "invalid api key",
	})
	cloud.Handle(http.MethodPost, loginRoute, func(w http.ResponseWriter, _ *http.Request) {
		w.Header().Set("traceid", "trace-login-401")
		clienttest.WriteJSON(w, http.StatusUnauthorized, map[string]string{
			"code": "unauthorized", "message": "invalid api key",
		})
	})

	authed, err := New(context.Background(), cloud.URL(), "bad-key", Options{Now: clienttest.NewClock().Now})
	if authed != nil {
		t.Fatal("client must be nil when authentication fails")
	}
	if !IsAuthenticationError(err) || IsRetryable(err) {
		t.Fatalf("error = %v, want non-retryable authentication error", err)
	}
	if !strings.Contains(err.Error(), "Trace ID: trace-login-401") || !strings.Contains(err.Error(), "probe_status=401") {
		t.Fatalf("error = %q, want trace id and probe_status diagnostic", err.Error())
	}
}

// TestRuntimeDowngradeFromAPIKeyToCookie 覆盖探测 200 假阳性：首个业务请求 401 时切到 Cookie 并重放成功。
func TestRuntimeDowngradeFromAPIKeyToCookie(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	cloud.ServeJSON(http.MethodGet, verifyRoute, http.StatusOK, apiKeyProfile("alice"))
	serveLegacyLogin(cloud, "sid-downgraded", "alice")

	var hits atomic.Int32
	cloud.Handle(http.MethodPost, "/api/house/metrics", func(w http.ResponseWriter, r *http.Request) {
		hits.Add(1)
		if !strings.Contains(r.Header.Get("Cookie"), "sid=sid-downgraded") {
			clienttest.WriteJSON(w, http.StatusUnauthorized, map[string]string{"code": "unauthorized", "message": "missing sid"})
			return
		}
		clienttest.WriteJSON(w, http.StatusOK, map[string]any{"ok": true})
	})

	authed, _ := newAuthedClient(t, cloud, Options{})
	if got := authed.AuthMode(); got != AuthModeAPIKey {
		t.Fatalf("initial auth mode = %q, want %q", got, AuthModeAPIKey)
	}

	if _, err := authed.Do(context.Background(), metricsRequest()); err != nil {
		t.Fatalf("first request failed: %v", err)
	}
	if got := authed.AuthMode(); got != AuthModeSessionCookie {
		t.Fatalf("auth mode after 401 = %q, want %q", got, AuthModeSessionCookie)
	}
	if got := hits.Load(); got != 2 {
		t.Fatalf("metrics hits = %d, want 2 (initial 401 + 1 replay)", got)
	}

	// 后续请求直接携带 Cookie，不再带 Authorization，也不再触发登录。
	if _, err := authed.Do(context.Background(), metricsRequest()); err != nil {
		t.Fatalf("second request failed: %v", err)
	}
	reqs := cloud.RequestsFor(http.MethodPost, "/api/house/metrics")
	if len(reqs) != 3 {
		t.Fatalf("total metrics requests = %d, want 3", len(reqs))
	}
	for i := 1; i < len(reqs); i++ {
		if got := reqs[i].Header.Get("Authorization"); got != "" {
			t.Fatalf("request %d still sends Authorization %q after downgrade", i, got)
		}
		if cookie := reqs[i].Header.Get("Cookie"); !strings.Contains(cookie, "sid=sid-downgraded") {
			t.Fatalf("request %d Cookie = %q, want sid=sid-downgraded", i, cookie)
		}
	}
	if got := cloud.CountFor(http.MethodPost, loginRoute); got != 1 {
		t.Fatalf("login requests = %d, want 1", got)
	}
}

// TestRuntimeForbiddenDoesNotDowngrade 覆盖业务 403：不触发 Cookie 降级、不调用登录、不重放。
func TestRuntimeForbiddenDoesNotDowngrade(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	serveLegacyLogin(cloud, "sid-unused", "alice")
	cloud.ServeJSON(http.MethodPost, "/api/projects/team", http.StatusForbidden, map[string]string{
		"code": "forbidden", "message": "no permission to create project",
	})

	authed, _ := newAuthedClient(t, cloud, Options{})
	_, err := authed.Do(context.Background(), Request{Method: http.MethodPost, Path: "/projects/team"})
	if StatusCode(err) != http.StatusForbidden {
		t.Fatalf("status = %d, want 403 (err=%v)", StatusCode(err), err)
	}
	if got := authed.AuthMode(); got != AuthModeAPIKey {
		t.Fatalf("auth mode = %q, want %q", got, AuthModeAPIKey)
	}
	if got := cloud.CountFor(http.MethodPost, loginRoute); got != 0 {
		t.Fatalf("login attempts = %d, want 0", got)
	}
	if got := cloud.CountFor(http.MethodPost, "/api/projects/team"); got != 1 {
		t.Fatalf("business attempts = %d, want 1 (no replay on 403)", got)
	}
}

// TestConcurrentUnauthorizedMergesDowngrade 覆盖并发 401：多个请求同时收到 401 只登录一次并全部重放成功。
func TestConcurrentUnauthorizedMergesDowngrade(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	var logins atomic.Int32
	cloud.Handle(http.MethodPost, loginRoute, func(w http.ResponseWriter, _ *http.Request) {
		logins.Add(1)
		writeLegacyLogin(w, "sid-concurrent", "alice")
	})

	const workers = 12
	var sawInitial401 sync.WaitGroup
	sawInitial401.Add(workers)
	cloud.Handle(http.MethodPost, "/api/house/metrics", func(w http.ResponseWriter, r *http.Request) {
		if strings.Contains(r.Header.Get("Cookie"), "sid=sid-concurrent") {
			clienttest.WriteJSON(w, http.StatusOK, map[string]any{"ok": true})
			return
		}
		// 让所有并发请求都先拿到最初的 401，验证锁内 gen 检查能合并成单次登录。
		sawInitial401.Done()
		sawInitial401.Wait()
		clienttest.WriteJSON(w, http.StatusUnauthorized, map[string]string{"code": "unauthorized", "message": "need sid"})
	})

	authed, _ := newAuthedClient(t, cloud, Options{})
	start := make(chan struct{})
	errs := make([]error, workers)
	var wg sync.WaitGroup
	for i := 0; i < workers; i++ {
		wg.Add(1)
		go func(idx int) {
			defer wg.Done()
			<-start
			_, errs[idx] = authed.Do(context.Background(), metricsRequest())
		}(i)
	}
	close(start)
	wg.Wait()

	for i, err := range errs {
		if err != nil {
			t.Fatalf("worker %d failed: %v", i, err)
		}
	}
	if got := logins.Load(); got != 1 {
		t.Fatalf("login requests = %d, want 1", got)
	}
	if got := authed.AuthMode(); got != AuthModeSessionCookie {
		t.Fatalf("auth mode = %q, want %q", got, AuthModeSessionCookie)
	}
}

// TestTransientDowngradeFailureAllowsRetry 覆盖降级登录遇到 5xx 瞬时失败时不锁死降级，恢复后可成功切到 Cookie。
func TestTransientDowngradeFailureAllowsRetry(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	var loginCalls atomic.Int32
	cloud.Handle(http.MethodPost, loginRoute, func(w http.ResponseWriter, _ *http.Request) {
		if loginCalls.Add(1) <= 2 {
			clienttest.WriteJSON(w, http.StatusServiceUnavailable, map[string]string{"code": "unavailable"})
			return
		}
		writeLegacyLogin(w, "sid-recovered", "alice")
	})
	cloud.Handle(http.MethodPost, "/api/house/metrics", func(w http.ResponseWriter, r *http.Request) {
		if strings.Contains(r.Header.Get("Cookie"), "sid=sid-recovered") {
			clienttest.WriteJSON(w, http.StatusOK, map[string]any{"ok": true})
			return
		}
		clienttest.WriteJSON(w, http.StatusUnauthorized, map[string]string{"code": "unauthorized"})
	})

	authed, _ := newAuthedClient(t, cloud, Options{MaxRetries: 1})
	_, err := authed.Do(context.Background(), metricsRequest())
	if !IsRetryable(err) {
		t.Fatalf("first error = %v, want retryable 503", err)
	}
	if got := authed.AuthMode(); got != AuthModeAPIKey {
		t.Fatalf("auth mode after transient login failure = %q, want %q", got, AuthModeAPIKey)
	}

	// 登录服务恢复后，下一次业务请求 401 仍可完成降级。
	if _, err := authed.Do(context.Background(), metricsRequest()); err != nil {
		t.Fatalf("second request failed after login recovery: %v", err)
	}
	if got := authed.AuthMode(); got != AuthModeSessionCookie {
		t.Fatalf("auth mode after recovery = %q, want %q", got, AuthModeSessionCookie)
	}
}

// TestDeterministicDowngradeFailureDisablesRetry 覆盖降级登录遇 401/404 时置位禁用标志，不再重复请求登录接口。
func TestDeterministicDowngradeFailureDisablesRetry(t *testing.T) {
	cases := []struct {
		name        string
		loginStatus int
		wantMode    AuthMode
	}{
		{name: "login_401", loginStatus: http.StatusUnauthorized, wantMode: AuthModeAPIKey},
		{name: "login_404", loginStatus: http.StatusNotFound, wantMode: AuthModeAPIKey},
	}

	for _, tc := range cases {
		t.Run(tc.name, func(t *testing.T) {
			cloud := clienttest.NewCloud(t)
			cloud.Handle(http.MethodPost, loginRoute, func(w http.ResponseWriter, _ *http.Request) {
				w.Header().Set("traceid", "trace-login-fail")
				clienttest.WriteJSON(w, tc.loginStatus, map[string]string{"code": "login_rejected", "message": "bad credentials"})
			})
			cloud.Handle(http.MethodPost, "/api/house/metrics", func(w http.ResponseWriter, _ *http.Request) {
				w.Header().Set("traceid", "trace-biz-401")
				clienttest.WriteJSON(w, http.StatusUnauthorized, map[string]string{"code": "unauthorized", "message": "key revoked"})
			})

			authed, _ := newAuthedClient(t, cloud, Options{})
			_, err := authed.Do(context.Background(), metricsRequest())
			if !IsAuthenticationError(err) || IsRetryable(err) {
				t.Fatalf("first error = %v, want non-retryable auth error", err)
			}
			if StatusCode(err) != http.StatusUnauthorized {
				t.Fatalf("status = %d, want 401 (err=%v)", StatusCode(err), err)
			}
			if !strings.Contains(err.Error(), "auth_mode=apikey") || !strings.Contains(err.Error(), "probe_status=200") {
				t.Fatalf("error = %q, want auth_mode and probe_status diagnostics", err.Error())
			}
			if got := authed.AuthMode(); got != tc.wantMode {
				t.Fatalf("auth mode = %q, want %q", got, tc.wantMode)
			}

			// 第二次遇到 401，不能再冲击 /api/login/api_key。
			_, err = authed.Do(context.Background(), metricsRequest())
			if !IsAuthenticationError(err) {
				t.Fatalf("second error = %v, want auth error", err)
			}
			if got := cloud.CountFor(http.MethodPost, loginRoute); got != 1 {
				t.Fatalf("login requests = %d, want 1", got)
			}
		})
	}
}

// TestCookieReloginAfterDowngrade 覆盖先降级到 Cookie 后会话再次失效（401），仍可重新登录获取新 sid 并重放成功。
func TestCookieReloginAfterDowngrade(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	var logins atomic.Int32
	cloud.Handle(http.MethodPost, loginRoute, func(w http.ResponseWriter, _ *http.Request) {
		n := logins.Add(1)
		writeLegacyLogin(w, fmt.Sprintf("sid-%d", n), "alice")
	})

	var activeSID atomic.Value
	activeSID.Store("sid-1")
	cloud.Handle(http.MethodPost, "/api/house/metrics", func(w http.ResponseWriter, r *http.Request) {
		want := "sid=" + activeSID.Load().(string)
		if !strings.Contains(r.Header.Get("Cookie"), want) {
			clienttest.WriteJSON(w, http.StatusUnauthorized, map[string]string{"code": "unauthorized", "message": "sid expired"})
			return
		}
		clienttest.WriteJSON(w, http.StatusOK, map[string]any{"ok": true})
	})

	authed, _ := newAuthedClient(t, cloud, Options{})
	if _, err := authed.Do(context.Background(), metricsRequest()); err != nil {
		t.Fatalf("downgrade request failed: %v", err)
	}
	if got := authed.AuthMode(); got != AuthModeSessionCookie {
		t.Fatalf("auth mode = %q, want %q", got, AuthModeSessionCookie)
	}

	// 模拟服务端会话提前淘汰，后续登录会下发 sid-2。
	activeSID.Store("sid-2")
	if _, err := authed.Do(context.Background(), metricsRequest()); err != nil {
		t.Fatalf("relogin request failed: %v", err)
	}
	if got := logins.Load(); got != 2 {
		t.Fatalf("login requests = %d, want 2", got)
	}
}

// TestCookieReloginReplaysAtMostOnce 覆盖 Cookie 模式 401 重登后重放仍 401：单次 Do() 只重放一次并带诊断信息。
func TestCookieReloginReplaysAtMostOnce(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	var logins atomic.Int32
	cloud.Handle(http.MethodPost, loginRoute, func(w http.ResponseWriter, _ *http.Request) {
		n := logins.Add(1)
		writeLegacyLogin(w, fmt.Sprintf("sid-%d", n), "legacy")
	})
	cloud.Handle(http.MethodPost, "/api/house/metrics", func(w http.ResponseWriter, _ *http.Request) {
		w.Header().Set("traceid", "trace-cookie-401")
		clienttest.WriteJSON(w, http.StatusUnauthorized, map[string]string{"code": "unauthorized", "message": "session store mismatch"})
	})

	clock := clienttest.NewClock()
	authed, err := New(context.Background(), cloud.URL(), "legacy-key", Options{Now: clock.Now, Sleep: clock.Sleep})
	if err != nil {
		t.Fatalf("create legacy client: %v", err)
	}

	_, err = authed.Do(context.Background(), metricsRequest())
	if !IsAuthenticationError(err) {
		t.Fatalf("error = %v, want authentication error", err)
	}
	if got := cloud.CountFor(http.MethodPost, "/api/house/metrics"); got != 2 {
		t.Fatalf("metrics requests = %d, want 2 (initial + 1 replay)", got)
	}
	if got := logins.Load(); got != 2 {
		t.Fatalf("logins = %d, want 2 (initial + 1 relogin)", got)
	}
	for _, want := range []string{"auth_mode=session-cookie", "probe_status=404", "Trace ID: trace-cookie-401", "POST "} {
		if !strings.Contains(err.Error(), want) {
			t.Fatalf("error = %q, want substring %q", err.Error(), want)
		}
	}
}

// TestCookieJarRotationAndJSONFallback 覆盖仅 JSON 返回 sid 与服务端 Set-Cookie 轮换 sid 两种情况。
func TestCookieJarRotationAndJSONFallback(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	serveLegacyLogin(cloud, "sid-initial", "legacy")

	var step atomic.Int32
	cloud.Handle(http.MethodPost, "/api/house/metrics", func(w http.ResponseWriter, _ *http.Request) {
		if step.Add(1) == 1 {
			http.SetCookie(w, &http.Cookie{Name: "sid", Value: "sid-rotated", Path: "/"})
		}
		clienttest.WriteJSON(w, http.StatusOK, map[string]any{"ok": true})
	})

	clock := clienttest.NewClock()
	authed, err := New(context.Background(), cloud.URL(), "legacy-key", Options{Now: clock.Now, Sleep: clock.Sleep})
	if err != nil {
		t.Fatalf("create legacy client: %v", err)
	}

	if _, err := authed.Do(context.Background(), metricsRequest()); err != nil {
		t.Fatalf("first request: %v", err)
	}
	if _, err := authed.Do(context.Background(), metricsRequest()); err != nil {
		t.Fatalf("second request: %v", err)
	}

	reqs := cloud.RequestsFor(http.MethodPost, "/api/house/metrics")
	if len(reqs) != 2 {
		t.Fatalf("metrics requests = %d, want 2", len(reqs))
	}
	if c := reqs[0].Header.Get("Cookie"); !strings.Contains(c, "sid=sid-initial") {
		t.Fatalf("first request Cookie = %q, want sid=sid-initial", c)
	}
	if c := reqs[1].Header.Get("Cookie"); !strings.Contains(c, "sid=sid-rotated") || strings.Contains(c, "sid-initial") {
		t.Fatalf("second request Cookie = %q, want rotated sid only", c)
	}
}

// TestPutObjectIsolatesFromCookieJar 覆盖 Cookie 模式下 PutObject 上传到同 host 预签名 URL 时不带 Cookie 或 Authorization。
func TestPutObjectIsolatesFromCookieJar(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	serveLegacyLogin(cloud, "sid-secret", "legacy")
	cloud.ServeJSON(http.MethodPut, "/sink/media/file.bin", http.StatusOK, nil)

	clock := clienttest.NewClock()
	authed, err := New(context.Background(), cloud.URL(), "legacy-key", Options{Now: clock.Now, Sleep: clock.Sleep})
	if err != nil {
		t.Fatalf("create legacy client: %v", err)
	}
	if got := authed.AuthMode(); got != AuthModeSessionCookie {
		t.Fatalf("auth mode = %q, want %q", got, AuthModeSessionCookie)
	}

	if _, err := authed.PutObject(context.Background(), cloud.URL()+"/sink/media/file.bin", strings.NewReader("data"), 4, "application/octet-stream"); err != nil {
		t.Fatalf("put object: %v", err)
	}
	reqs := cloud.RequestsFor(http.MethodPut, "/sink/media/file.bin")
	if len(reqs) != 1 {
		t.Fatalf("put requests = %d, want 1", len(reqs))
	}
	if got := reqs[0].Header.Get("Cookie"); got != "" {
		t.Fatalf("PutObject must not leak Cookie, got %q", got)
	}
	if got := reqs[0].Header.Get("Authorization"); got != "" {
		t.Fatalf("PutObject must not send Authorization, got %q", got)
	}
}

// TestLoginReadErrorIsRetryable 覆盖旧后端登录响应读取中断：保留重试语义。
func TestLoginReadErrorIsRetryable(t *testing.T) {
	_, err := New(context.Background(), "https://api.example.com", "smoke-key",
		Options{BaseTransport: truncatedBodyTransport{verifyStatus: http.StatusNotFound}})
	if !IsRetryable(err) || IsInvalidResponse(err) {
		t.Fatalf("error = %v, want retryable transport error", err)
	}
}

// TestParseExpiredAt 覆盖登录响应过期时间的多种排版。
func TestParseExpiredAt(t *testing.T) {
	want := time.Date(2999, 1, 1, 0, 0, 0, 0, time.UTC)
	cases := []string{
		"2999-01-01T00:00:00.000000Z",
		"2999-01-01T00:00:00Z",
		"2999-01-01T00:00:00",
	}
	for _, tc := range cases {
		got, err := parseExpiredAt(tc)
		if err != nil {
			t.Fatalf("parseExpiredAt(%q): %v", tc, err)
		}
		if !got.Equal(want) {
			t.Fatalf("parseExpiredAt(%q) = %v, want %v", tc, got, want)
		}
	}
	if _, err := parseExpiredAt(""); err == nil {
		t.Fatal("empty expiredAt must be rejected")
	}
	if _, err := parseExpiredAt("tomorrow"); err == nil {
		t.Fatal("unparsable expiredAt must be rejected")
	}
}

// TestCookieLoginNormalizesRestrictedSetCookie 覆盖登录响应带 Secure（HTTP 自部署）或省略 Path（默认 /api/login）时，
// 业务路由仍能正确携带 sid Cookie。
func TestCookieLoginNormalizesRestrictedSetCookie(t *testing.T) {
	cases := []struct {
		name   string
		sid    string
		cookie *http.Cookie
	}{
		{
			name:   "secure_cookie_on_http",
			sid:    "sid-http-secure",
			cookie: &http.Cookie{Name: "sid", Value: "sid-http-secure", Path: "/", Secure: true},
		},
		{
			name:   "missing_path_defaults_to_login_prefix",
			sid:    "sid-narrow-path",
			cookie: &http.Cookie{Name: "sid", Value: "sid-narrow-path"},
		},
	}

	for _, tc := range cases {
		t.Run(tc.name, func(t *testing.T) {
			cloud := clienttest.NewCloud(t)
			cloud.Handle(http.MethodPost, loginRoute, func(w http.ResponseWriter, _ *http.Request) {
				http.SetCookie(w, tc.cookie)
				writeLegacyLogin(w, tc.sid, "legacy")
			})
			cloud.ServeJSON(http.MethodPost, "/api/house/metrics", http.StatusOK, map[string]any{"ok": true})

			clock := clienttest.NewClock()
			authed, err := New(context.Background(), cloud.URL(), "legacy-key", Options{Now: clock.Now, Sleep: clock.Sleep})
			if err != nil {
				t.Fatalf("create legacy client: %v", err)
			}
			if _, err := authed.Do(context.Background(), metricsRequest()); err != nil {
				t.Fatalf("do request: %v", err)
			}
			reqs := cloud.RequestsFor(http.MethodPost, "/api/house/metrics")
			if len(reqs) != 1 {
				t.Fatalf("metrics requests = %d, want 1", len(reqs))
			}
			if got := reqs[0].Header.Get("Cookie"); !strings.Contains(got, "sid="+tc.sid) {
				t.Fatalf("Cookie = %q, want sid=%s", got, tc.sid)
			}
		})
	}
}

// TestRejectedProbeWithTransientLoginErrorIsRetryable 覆盖旧网关探测 401 且登录遇 503 时，
// 保留可重试错误而非误报为不可重试的鉴权失败。
func TestRejectedProbeWithTransientLoginErrorIsRetryable(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	cloud.ServeJSON(http.MethodGet, verifyRoute, http.StatusUnauthorized, map[string]string{
		"code": "unauthorized", "message": "ApiKey not supported",
	})
	cloud.ServeJSON(http.MethodPost, loginRoute, http.StatusServiceUnavailable, map[string]string{
		"code": "unavailable", "message": "temporary outage",
	})

	clock := clienttest.NewClock()
	authed, err := New(context.Background(), cloud.URL(), "smoke-key", Options{
		MaxRetries: 1,
		Now:        clock.Now,
		Sleep:      clock.Sleep,
	})
	if authed != nil {
		t.Fatal("client must be nil on transient login failure")
	}
	if !IsRetryable(err) || IsAuthenticationError(err) {
		t.Fatalf("error = %v, want retryable 503 instead of auth error", err)
	}
}

// TestAPIKeyModeIgnoresServerSetCookie 覆盖 ApiKey 模式下服务端下发 Set-Cookie 时，
// gatedCookieJar 保持静默，不存不发 Cookie，避免同时发送双凭证。
func TestAPIKeyModeIgnoresServerSetCookie(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	cloud.Handle(http.MethodGet, verifyRoute, func(w http.ResponseWriter, _ *http.Request) {
		http.SetCookie(w, &http.Cookie{Name: "sid", Value: "sid-from-verify", Path: "/"})
		clienttest.WriteJSON(w, http.StatusOK, apiKeyProfile("alice"))
	})
	cloud.Handle(http.MethodPost, "/api/house/metrics", func(w http.ResponseWriter, _ *http.Request) {
		http.SetCookie(w, &http.Cookie{Name: "sid", Value: "sid-from-biz", Path: "/"})
		clienttest.WriteJSON(w, http.StatusOK, map[string]any{"ok": true})
	})

	clock := clienttest.NewClock()
	authed, err := New(context.Background(), cloud.URL(), "smoke-key", Options{Now: clock.Now, Sleep: clock.Sleep})
	if err != nil {
		t.Fatalf("create apikey client: %v", err)
	}
	for i := 0; i < 2; i++ {
		if _, err := authed.Do(context.Background(), metricsRequest()); err != nil {
			t.Fatalf("request %d failed: %v", i, err)
		}
	}
	for i, req := range cloud.RequestsFor(http.MethodPost, "/api/house/metrics") {
		if got := req.Header.Get("Authorization"); got != "ApiKey smoke-key" {
			t.Fatalf("request %d Authorization = %q, want ApiKey smoke-key", i, got)
		}
		if got := req.Header.Get("Cookie"); got != "" {
			t.Fatalf("request %d Cookie = %q, want empty in ApiKey mode", i, got)
		}
	}
}

// TestRuntimeDowngradeRespectsNoRetries 覆盖 ApiKey 运行期降级时遵循请求级 NoRetries()：
// 登录遇 503 只尝试一次（不叠加传输层重试），并保留可重试语义以便上层管线恢复。
func TestRuntimeDowngradeRespectsNoRetries(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	var loginDown atomic.Bool
	loginDown.Store(true)
	cloud.Handle(http.MethodPost, loginRoute, func(w http.ResponseWriter, _ *http.Request) {
		if loginDown.Load() {
			clienttest.WriteJSON(w, http.StatusServiceUnavailable, map[string]string{"code": "unavailable"})
			return
		}
		writeLegacyLogin(w, "sid-no-retry", "alice")
	})
	cloud.Handle(http.MethodPost, "/api/house/metrics", func(w http.ResponseWriter, r *http.Request) {
		if strings.Contains(r.Header.Get("Cookie"), "sid=sid-no-retry") {
			clienttest.WriteJSON(w, http.StatusOK, map[string]any{"ok": true})
			return
		}
		clienttest.WriteJSON(w, http.StatusUnauthorized, map[string]string{"code": "unauthorized"})
	})

	authed, clock := newAuthedClient(t, cloud, Options{})
	spec := metricsRequest()
	spec.Retries = NoRetries()

	_, err := authed.Do(context.Background(), spec)
	if !IsRetryable(err) {
		t.Fatalf("error = %v, want retryable 503", err)
	}
	if got := cloud.CountFor(http.MethodPost, loginRoute); got != 1 {
		t.Fatalf("login requests = %d, want 1 under NoRetries()", got)
	}
	if got := len(clock.Sleeps()); got != 0 {
		t.Fatalf("sleeps = %v, want none under NoRetries()", clock.Sleeps())
	}
	if got := authed.AuthMode(); got != AuthModeAPIKey {
		t.Fatalf("auth mode = %q, want %q", got, AuthModeAPIKey)
	}

	loginDown.Store(false)
	if _, err := authed.Do(context.Background(), spec); err != nil {
		t.Fatalf("recovery request failed: %v", err)
	}
	if got := authed.AuthMode(); got != AuthModeSessionCookie {
		t.Fatalf("auth mode after recovery = %q, want %q", got, AuthModeSessionCookie)
	}
}

// TestCookieReloginRespectsNoRetries 覆盖 Cookie 模式运行期重登同样遵循请求级 NoRetries()：
// 重登遇 503 只尝试一次（不叠加传输层重试），恢复后下一次请求可重登成功。
func TestCookieReloginRespectsNoRetries(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	var logins atomic.Int32
	var loginDown atomic.Bool
	cloud.Handle(http.MethodPost, loginRoute, func(w http.ResponseWriter, _ *http.Request) {
		if loginDown.Load() {
			clienttest.WriteJSON(w, http.StatusServiceUnavailable, map[string]string{"code": "unavailable"})
			return
		}
		n := logins.Add(1)
		writeLegacyLogin(w, fmt.Sprintf("sid-%d", n), "legacy")
	})
	var activeSID atomic.Value
	activeSID.Store("sid-1")
	cloud.Handle(http.MethodPost, "/api/house/metrics", func(w http.ResponseWriter, r *http.Request) {
		want := "sid=" + activeSID.Load().(string)
		if !strings.Contains(r.Header.Get("Cookie"), want) {
			clienttest.WriteJSON(w, http.StatusUnauthorized, map[string]string{"code": "unauthorized"})
			return
		}
		clienttest.WriteJSON(w, http.StatusOK, map[string]any{"ok": true})
	})

	clock := clienttest.NewClock()
	authed, err := New(context.Background(), cloud.URL(), "legacy-key", Options{Now: clock.Now, Sleep: clock.Sleep})
	if err != nil {
		t.Fatalf("create legacy client: %v", err)
	}

	activeSID.Store("sid-2")
	loginDown.Store(true)
	spec := metricsRequest()
	spec.Retries = NoRetries()

	_, err = authed.Do(context.Background(), spec)
	if !IsRetryable(err) {
		t.Fatalf("error = %v, want retryable 503", err)
	}
	// 初始登录 1 次 + 401 重登 1 次（NoRetries 下不得重试 5 次）。
	if got := cloud.CountFor(http.MethodPost, loginRoute); got != 2 {
		t.Fatalf("login requests = %d, want 2 (1 initial + 1 relogin under NoRetries)", got)
	}
	if got := len(clock.Sleeps()); got != 0 {
		t.Fatalf("sleeps = %v, want none under NoRetries()", clock.Sleeps())
	}

	loginDown.Store(false)
	if _, err := authed.Do(context.Background(), spec); err != nil {
		t.Fatalf("recovery request failed: %v", err)
	}
	if got := logins.Load(); got != 2 {
		t.Fatalf("successful logins = %d, want 2", got)
	}
}
