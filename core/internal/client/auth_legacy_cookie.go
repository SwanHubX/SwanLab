package client

import (
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"net/http"
	"net/http/cookiejar"
	"net/url"
	"sync"
	"sync/atomic"
	"time"

	"github.com/swanhubx/swanlab/core/internal/pkg/console"
)

// Deprecated: 仅用于 identify < v2.1 网关的旧版 sid Cookie 登录。
// TODO(auth-legacy-cookie): 等部署升级到 identify >= v2.1 后删除。
const (
	loginPath                   = "/login/api_key"
	sidCookieName               = "sid"
	errCodeInvalidLoginResponse = "invalid_login_response"
	refreshBuffer               = 7 * 24 * time.Hour
)

// gatedCookieJar 默认关闭，切换到 Cookie 模式后才启用，确保 ApiKey 模式不保存、不发送 Cookie。
type gatedCookieJar struct {
	inner   http.CookieJar
	enabled atomic.Bool
}

func newGatedCookieJar() (*gatedCookieJar, error) {
	inner, err := cookiejar.New(nil)
	if err != nil {
		return nil, err
	}
	return &gatedCookieJar{inner: inner}, nil
}

func (g *gatedCookieJar) SetCookies(u *url.URL, cookies []*http.Cookie) {
	if g.enabled.Load() {
		g.inner.SetCookies(u, cookies)
	}
}

func (g *gatedCookieJar) Cookies(u *url.URL) []*http.Cookie {
	if !g.enabled.Load() {
		return nil
	}
	return g.inner.Cookies(u)
}

func enableLegacyJar(httpClient *http.Client) {
	if httpClient == nil {
		return
	}
	if g, ok := httpClient.Jar.(*gatedCookieJar); ok {
		g.enabled.Store(true)
	}
}

func backingCookieJar(httpClient *http.Client) http.CookieJar {
	if httpClient == nil {
		return nil
	}
	if g, ok := httpClient.Jar.(*gatedCookieJar); ok {
		return g.inner
	}
	return httpClient.Jar
}

// renegotiator 在业务请求返回 401/403 时重新鉴权。
// failedGen 是请求发出时的鉴权状态版本；如果它已经变化，说明其他请求完成了切换。
type renegotiator interface {
	authorizeWithGen(ctx context.Context, req *http.Request) (uint64, error)
	renegotiate(ctx context.Context, failedGen uint64, status int) (retry bool, err error)
}

// cookieAuth 是旧版登录方式：当后端或网关不支持 ApiKey 时，
// 通过 POST /api/login/api_key 换取 sid Cookie，之后由 apiHTTP.Jar 自动发送和更新。
type cookieAuth struct {
	apiBase string
	apiKey  string
	version string
	http    *http.Client
	now     func() time.Time

	mu        sync.Mutex
	sid       string
	expiredAt time.Time
	user      *Profile
}

var _ authenticator = (*cookieAuth)(nil)

func (a *cookieAuth) mode() AuthMode { return AuthModeSessionCookie }

func (a *cookieAuth) authorize(ctx context.Context, _ *http.Request) error {
	// Cookie 由 apiHTTP.Jar 自动写入请求头，避免和手工 AddCookie 重复添加 sid。
	a.mu.Lock()
	defer a.mu.Unlock()
	if a.sid != "" && a.now().Add(refreshBuffer).Before(a.expiredAt) {
		return nil
	}
	return a.loginLocked(ctx)
}

func (a *cookieAuth) profile() *Profile {
	a.mu.Lock()
	defer a.mu.Unlock()
	return a.user
}

// login 串行执行获取 sid（用于首次登录和 401 后重新登录）。
func (a *cookieAuth) login(ctx context.Context) error {
	a.mu.Lock()
	defer a.mu.Unlock()
	return a.loginLocked(ctx)
}

func (a *cookieAuth) loginLocked(ctx context.Context) error {
	endpoint := a.apiBase + loginPath
	req, err := http.NewRequestWithContext(ctx, http.MethodPost, endpoint, nil)
	if err != nil {
		return newTransportError(http.MethodPost, endpoint, err)
	}
	// 登录接口直接使用 api_key（与 Python bootstrap.login_by_api_key 一致）。
	req.Header.Set("authorization", a.apiKey)
	req.Header.Set(sdkVersionHeader, a.version)

	resp, err := a.http.Do(req)
	if err != nil {
		if ctxErr := ctx.Err(); ctxErr != nil {
			return ctxErr
		}
		return newTransportError(http.MethodPost, endpoint, err)
	}
	defer func() { _ = resp.Body.Close() }()
	body, readErr := io.ReadAll(io.LimitReader(resp.Body, maxResponseBytes))
	if resp.StatusCode != http.StatusOK {
		return newAPIError(http.MethodPost, endpoint, resp.StatusCode, resp.Header, body)
	}
	if readErr != nil {
		if ctxErr := ctx.Err(); ctxErr != nil {
			return ctxErr
		}
		return newTransportError(http.MethodPost, endpoint, readErr)
	}

	var payload loginResponse
	if decodeErr := json.Unmarshal(body, &payload); decodeErr != nil {
		return NewProtocolError(http.MethodPost, endpoint, errCodeInvalidLoginResponse, decodeErr.Error(), decodeErr)
	}
	if payload.SID == "" {
		return NewProtocolError(http.MethodPost, endpoint, errCodeInvalidLoginResponse, "login response missing sid", nil)
	}
	expiredAt, expireErr := parseExpiredAt(payload.ExpiredAt)
	if expireErr != nil {
		return NewProtocolError(http.MethodPost, endpoint, errCodeInvalidLoginResponse, expireErr.Error(), expireErr)
	}
	user := &Profile{Username: payload.UserInfo.Username}
	if user.Username == "" {
		return NewProtocolError(
			http.MethodPost, endpoint, errCodeInvalidLoginResponse, "login response missing userInfo.username", nil)
	}

	a.storeSIDInJar(req.URL, payload.SID, resp.Cookies())
	a.sid = payload.SID
	a.expiredAt = expiredAt
	a.user = user
	console.Debug("refreshed SwanLab session cookie")
	return nil
}

// storeSIDInJar 确保业务请求能带上本次登录的 sid。
// 先保存服务端返回的 Set-Cookie，再检查 /api/ 路径下是否能读到 sid；
// 如果读不到（没有 Set-Cookie、HTTP 下带 Secure、或 Path 只覆盖 /api/login），
// 就手动写入 Path="/" 的非 Secure Cookie。
func (a *cookieAuth) storeSIDInJar(loginURL *url.URL, sid string, respCookies []*http.Cookie) {
	jar := backingCookieJar(a.http)
	if jar == nil {
		return
	}
	if len(respCookies) > 0 && loginURL != nil {
		jar.SetCookies(loginURL, respCookies)
	}
	baseURL, err := url.Parse(a.apiBase)
	if err != nil {
		return
	}
	probeURL := *baseURL
	probeURL.Path = apiPrefix + "/"
	probeURL.RawQuery = ""
	probeURL.Fragment = ""
	for _, c := range jar.Cookies(&probeURL) {
		if c.Name == sidCookieName && c.Value == sid {
			return
		}
	}
	rootURL := probeURL
	rootURL.Path = "/"
	jar.SetCookies(&rootURL, []*http.Cookie{{
		Name:  sidCookieName,
		Value: sid,
		Path:  "/",
	}})
}

// loginResponse 是 POST /api/login/api_key 的响应体。
type loginResponse struct {
	SID       string `json:"sid"`
	ExpiredAt string `json:"expiredAt"`
	UserInfo  struct {
		Username string `json:"username"`
	} `json:"userInfo"`
}

// parseExpiredAt 解析后端返回的过期时间（ISO 8601，通常带微秒）。
// 兼容带/不带小数秒、带/不带 Z 的写法，避免后端格式变化导致鉴权失败。
func parseExpiredAt(value string) (time.Time, error) {
	if value == "" {
		return time.Time{}, errors.New("login response missing expiredAt")
	}
	layouts := []string{
		time.RFC3339Nano,
		"2006-01-02T15:04:05.999999999",
		"2006-01-02T15:04:05",
	}
	for _, layout := range layouts {
		if at, err := time.Parse(layout, value); err == nil {
			return at.UTC(), nil
		}
	}
	return time.Time{}, fmt.Errorf("invalid expiredAt %q", value)
}

// authState 同时保存当前 Cookie 登录状态和版本号，保证读取时两者一致。
type authState struct {
	cookie *cookieAuth
	gen    uint64
}

// legacyFallbackAuth 保存当前鉴权状态。
// 正常 ApiKey 请求只读一次状态，不需要加锁。
//
// Deprecated: 仅用于 identify < v2.1 网关的旧版 sid Cookie 登录。
// TODO(auth-legacy-cookie): 等部署升级到 identify >= v2.1 后删除。
type legacyFallbackAuth struct {
	httpClient  *http.Client
	apiBase     string
	rawAPIKey   string
	version     string
	now         func() time.Time
	apiKey      *apiKeyAuth
	probeStatus int

	mu                sync.Mutex
	state             atomic.Pointer[authState]
	downgradeDisabled bool
}

var (
	_ authenticator = (*legacyFallbackAuth)(nil)
	_ renegotiator  = (*legacyFallbackAuth)(nil)
)

func newLegacyFallbackAuth(
	httpClient *http.Client,
	apiBase, rawAPIKey, version string,
	now func() time.Time,
	probeStatus int,
	apiKey *apiKeyAuth,
	initialCookie *cookieAuth,
) *legacyFallbackAuth {
	auth := &legacyFallbackAuth{
		httpClient:  httpClient,
		apiBase:     apiBase,
		rawAPIKey:   rawAPIKey,
		version:     version,
		now:         now,
		apiKey:      apiKey,
		probeStatus: probeStatus,
	}
	if initialCookie != nil {
		enableLegacyJar(httpClient)
	}
	auth.state.Store(&authState{cookie: initialCookie, gen: 1})
	return auth
}

func (a *legacyFallbackAuth) authorizeWithGen(ctx context.Context, req *http.Request) (uint64, error) {
	st := a.state.Load()
	if st.cookie != nil {
		return st.gen, st.cookie.authorize(ctx, req)
	}
	return st.gen, a.apiKey.authorize(ctx, req)
}

func (a *legacyFallbackAuth) authorize(ctx context.Context, req *http.Request) error {
	_, err := a.authorizeWithGen(ctx, req)
	return err
}

func (a *legacyFallbackAuth) profile() *Profile {
	if st := a.state.Load(); st.cookie != nil {
		return st.cookie.profile()
	}
	return a.apiKey.profile()
}

func (a *legacyFallbackAuth) mode() AuthMode {
	if a.state.Load().cookie != nil {
		return AuthModeSessionCookie
	}
	return AuthModeAPIKey
}

// renegotiate 处理业务请求返回的 401/403：
//   - 如果其他请求已经切换过鉴权方式，直接重试当前请求；
//   - ApiKey 模式：尝试用 API Key 换取 sid Cookie，成功则切换并重试；
//   - Cookie 模式：401 时重新登录；403 可能是权限不足，不重新登录。
//
// 登录返回 401/403/404 时不再尝试切换；临时错误保留下次重试机会。
// 返回 retry=true 表示调用方应重试一次。
func (a *legacyFallbackAuth) renegotiate(ctx context.Context, failedGen uint64, status int) (bool, error) {
	a.mu.Lock()
	defer a.mu.Unlock()

	cur := a.state.Load()
	if cur.gen != failedGen {
		return true, nil
	}

	if cur.cookie != nil {
		// 403 可能是权限不足，也可能是 sid 失效，无法仅凭状态码区分。
		// 这里不重新登录，避免权限不足时每个请求都请求一次登录接口。
		if status == http.StatusForbidden {
			return false, nil
		}
		if err := cur.cookie.login(ctx); err != nil {
			return false, err
		}
		a.state.Store(&authState{cookie: cur.cookie, gen: cur.gen + 1})
		console.Debug(fmt.Sprintf("session cookie rejected with %d, refreshed sid via login", status))
		return true, nil
	}

	if a.downgradeDisabled {
		return false, nil
	}

	c := &cookieAuth{
		apiBase: a.apiBase,
		apiKey:  a.rawAPIKey,
		version: a.version,
		http:    a.httpClient,
		now:     a.now,
	}
	if err := c.login(ctx); err != nil {
		if IsAuthenticationError(err) {
			a.downgradeDisabled = true
			return false, err
		}
		if IsNotFound(err) {
			a.downgradeDisabled = true
			return false, nil
		}
		return false, err
	}

	enableLegacyJar(a.httpClient)
	a.state.Store(&authState{cookie: c, gen: cur.gen + 1})
	console.Warning(
		fmt.Sprintf("request rejected with %d under ApiKey auth (probe_status=%d),", status, a.probeStatus),
		"falling back to legacy session-cookie authentication;",
		"please upgrade your SwanLab gateway to enable ApiKey authentication.",
	)
	return true, nil
}

// fallbackOnProbe 在启动检查 /api/auth/verify 返回 404/401/403 或异常的 200 时，尝试 Cookie 登录。
func fallbackOnProbe(
	ctx context.Context,
	httpClient *http.Client,
	apiBase, apiKey, version string,
	now func() time.Time,
	probeStatus int,
	probeErr error,
) (authenticator, error) {
	logProbeFallbackWarning(probeStatus)

	cookie := &cookieAuth{
		apiBase: apiBase,
		apiKey:  apiKey,
		version: version,
		http:    httpClient,
		now:     now,
	}
	if err := cookie.login(ctx); err != nil {
		if IsAuthenticationError(err) {
			return nil, attachAuthDiagnostics(err, AuthModeSessionCookie, probeStatus)
		}
		// 现代部署移除 /api/login/api_key（404）时，保留启动检查的原始错误（401/403 或协议错误）。
		if probeStatus != http.StatusNotFound && IsNotFound(err) {
			return nil, attachAuthDiagnostics(probeErr, AuthModeAPIKey, probeStatus)
		}
		return nil, err
	}
	return newLegacyFallbackAuth(httpClient, apiBase, apiKey, version, now, probeStatus, nil, cookie), nil
}

func logProbeFallbackWarning(probeStatus int) {
	switch probeStatus {
	case http.StatusNotFound:
		console.Warning(
			"backend does not expose /api/auth/verify, falling back to legacy session-cookie authentication;",
			"please upgrade your SwanLab deployment to enable ApiKey authentication.",
		)
	case http.StatusOK:
		console.Warning(
			"backend returned unexpected /api/auth/verify response (status=200),",
			"falling back to legacy session-cookie authentication;",
			"please upgrade your SwanLab deployment to enable ApiKey authentication.",
		)
	default:
		console.Warning(
			fmt.Sprintf("backend rejected ApiKey authentication (status=%d),", probeStatus),
			"falling back to legacy session-cookie authentication;",
			"please upgrade your SwanLab deployment to enable ApiKey authentication.",
		)
	}
}

// decorateLegacyAuthError 为鉴权错误补充当前登录方式和启动检查状态码，便于排查网关或会话问题。
func decorateLegacyAuthError(auth authenticator, err error) error {
	if err == nil || !IsAuthenticationError(err) {
		return err
	}
	probeStatus := 0
	if legacy, ok := auth.(*legacyFallbackAuth); ok {
		probeStatus = legacy.probeStatus
	}
	return attachAuthDiagnostics(err, auth.mode(), probeStatus)
}

func attachAuthDiagnostics(err error, mode AuthMode, probeStatus int) error {
	var apiErr *APIError
	if !errors.As(err, &apiErr) || apiErr == nil || !IsAuthenticationError(apiErr) {
		return err
	}
	clone := *apiErr
	clone.Message = fmt.Sprintf("%s (auth_mode=%s, probe_status=%d)", apiErr.Message, mode, probeStatus)
	return &clone
}
