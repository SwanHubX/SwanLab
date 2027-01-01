package client

import (
	"context"
	"encoding/json"
	"fmt"
	"io"
	"net/http"
	"net/url"
	"strings"
	"time"
)

// verifyPath 是启动期 ApiKey 鉴权探活端点（相对于 api_host + /api）。
const (
	verifyPath                = "/auth/verify"
	errCodeInvalidAuthProfile = "invalid_auth_profile"
)

// Profile 是后端返回的当前身份信息。
//
// 只强校验鉴权必需字段（uid 为正、username 非空、createdAt 非空）；
// name / avatar / verified 允许后端省略，缺失时归一化为零值。
type Profile struct {
	UID       int64  `json:"uid"`
	Username  string `json:"username"`
	Name      string `json:"name"`
	Avatar    string `json:"avatar"`
	Verified  bool   `json:"verified"`
	CreatedAt string `json:"createdAt"`
}

// validate 校验鉴权必需字段，缺失或非法都视为协议错误（不能建立运行时客户端）。
func (p *Profile) validate(method, path string) error {
	switch {
	case p == nil:
		return NewProtocolError(method, path, errCodeInvalidAuthProfile, "empty auth profile", nil)
	case p.UID <= 0:
		return NewProtocolError(method, path, errCodeInvalidAuthProfile, "auth profile uid must be a positive integer", nil)
	case p.Username == "":
		return NewProtocolError(method, path, errCodeInvalidAuthProfile, "auth profile username must not be empty", nil)
	case p.CreatedAt == "":
		return NewProtocolError(method, path, errCodeInvalidAuthProfile, "auth profile createdAt must be a string", nil)
	}
	return nil
}

// authenticator 负责把身份注入每个请求，具体的鉴权切换逻辑对上层透明。
type authenticator interface {
	// authorize 在请求发出前注入凭证。
	authorize(ctx context.Context, req *http.Request) error
	// profile 返回初始化时校验通过的身份信息。
	profile() *Profile
	// mode 返回当前生效的鉴权形态。
	mode() AuthMode
}

// apiKeyAuth 是目标形态：无状态常驻请求头 Authorization: ApiKey <key>。
type apiKeyAuth struct {
	key  string
	user *Profile
}

var _ authenticator = (*apiKeyAuth)(nil)

func (a *apiKeyAuth) authorize(_ context.Context, req *http.Request) error {
	req.Header.Set("Authorization", "ApiKey "+a.key)
	return nil
}

func (a *apiKeyAuth) profile() *Profile { return a.user }
func (a *apiKeyAuth) mode() AuthMode    { return AuthModeAPIKey }

// authenticate 探测后端鉴权能力并构造身份注入器。
//
// 探测结果仅用于选择初始模式，运行期若因网关/后端未对齐遇到 401，仍可由 legacyFallbackAuth 重新协商。
func authenticate(
	ctx context.Context,
	httpClient *http.Client,
	apiBase, apiKey, version string,
	now func() time.Time,
) (authenticator, error) {
	endpoint := apiBase + verifyPath
	req, err := http.NewRequestWithContext(WithRetries(ctx, 0), http.MethodGet, endpoint, nil)
	if err != nil {
		return nil, newTransportError(http.MethodGet, endpoint, err)
	}
	req.Header.Set("Authorization", "ApiKey "+apiKey)
	req.Header.Set(sdkVersionHeader, version)

	resp, err := httpClient.Do(req)
	if err != nil {
		return nil, newTransportError(http.MethodGet, endpoint, err)
	}
	defer func() { _ = resp.Body.Close() }()
	body, readErr := io.ReadAll(io.LimitReader(resp.Body, maxResponseBytes))

	// TODO(auth-legacy-cookie): remove legacy cookie fallback once all deployments support ApiKey auth.
	switch resp.StatusCode {
	case http.StatusNotFound, http.StatusUnauthorized, http.StatusForbidden:
		probeErr := newAPIError(http.MethodGet, endpoint, resp.StatusCode, resp.Header, body)
		return fallbackOnProbe(ctx, httpClient, apiBase, apiKey, version, now, resp.StatusCode, probeErr)
	}
	// 读取中断属于传输层问题，保留重试语义，不能当成协议错误终结。
	if readErr != nil {
		return nil, newTransportError(http.MethodGet, endpoint, readErr)
	}
	if resp.StatusCode != http.StatusOK {
		return nil, newAPIError(http.MethodGet, endpoint, resp.StatusCode, resp.Header, body)
	}

	var profile Profile
	if decodeErr := json.Unmarshal(body, &profile); decodeErr != nil {
		// TODO(auth-legacy-cookie): remove invalid-200 fallback once proxy/SPA fallbacks are gone.
		probeErr := NewProtocolError(http.MethodGet, endpoint, errCodeInvalidAuthProfile, decodeErr.Error(), decodeErr)
		return fallbackOnProbe(ctx, httpClient, apiBase, apiKey, version, now, resp.StatusCode, probeErr)
	}
	if validateErr := profile.validate(http.MethodGet, endpoint); validateErr != nil {
		// TODO(auth-legacy-cookie): remove invalid-200 fallback once proxy/SPA fallbacks are gone.
		return fallbackOnProbe(ctx, httpClient, apiBase, apiKey, version, now, resp.StatusCode, validateErr)
	}

	// TODO(auth-legacy-cookie): return &apiKeyAuth{key: apiKey, user: &profile} directly after identify >= v2.1 rollout.
	return newLegacyFallbackAuth(
		httpClient, apiBase, apiKey, version, now, resp.StatusCode, &apiKeyAuth{key: apiKey, user: &profile}, nil,
	), nil
}

// NormalizeHost 规范化 api_host：剥离路由与查询串，缺协议时补 https，去掉末尾斜杠。
// 与 Python nrc.fmt 保持一致，确保同一个站点不会因书写差异被当成两个身份。
func NormalizeHost(raw string) (string, error) {
	host := strings.TrimSpace(raw)
	if host == "" {
		return "", ErrMissingAPIHost
	}
	candidate := host
	if !hasScheme(host) {
		candidate = "https://" + host
	}
	parsed, err := url.Parse(candidate)
	if err != nil || parsed.Host == "" {
		return "", fmt.Errorf("%w: %q", ErrMissingAPIHost, raw)
	}
	scheme := parsed.Scheme
	if scheme == "" {
		scheme = "https"
	}
	// 直接使用 parsed.Host：它保留 IPv6 的方括号与端口，且不含 userinfo。
	return scheme + "://" + parsed.Host, nil
}

// hasScheme 判断是否已经带协议前缀。
func hasScheme(host string) bool {
	return strings.Contains(host, "://")
}
