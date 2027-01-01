// Package service 提供 swanlab-core 的 RPC 协议接入层实现。
//
// 职责：
// - 实现 CoreService / CoreSyncService 业务契约，校验请求参数；
// - 拦截未就绪服务的业务调用，前置统一做状态检查；
// - 将内部领域错误（manager / syncer）映射为规范 RPC 状态码（InvalidArgument、NotFound 等）；
// - 将服务退出指令委派给 internal/server 控制器执行。
package service

import (
	"context"
	"crypto/rand"
	"crypto/subtle"
	"encoding/hex"
	"errors"
	"sync"
	"time"

	"google.golang.org/protobuf/types/known/emptypb"

	"github.com/swanhubx/swanlab/core/internal/client"
	"github.com/swanhubx/swanlab/core/internal/config"
	"github.com/swanhubx/swanlab/core/internal/manager"
	"github.com/swanhubx/swanlab/core/internal/pkg/console"
	"github.com/swanhubx/swanlab/core/internal/pkg/rpcstatus"
	"github.com/swanhubx/swanlab/core/internal/server"
	corev1 "github.com/swanhubx/swanlab/core/proto/swanlab/grpc/core/v1"
	columnv1 "github.com/swanhubx/swanlab/core/proto/swanlab/metric/column/v1"
	datav1 "github.com/swanhubx/swanlab/core/proto/swanlab/metric/data/v1"
	operationv1 "github.com/swanhubx/swanlab/core/proto/swanlab/operation/v1"
	runv1 "github.com/swanhubx/swanlab/core/proto/swanlab/run/v1"
	savev1 "github.com/swanhubx/swanlab/core/proto/swanlab/save/v1"
	settingsv1 "github.com/swanhubx/swanlab/core/proto/swanlab/settings/core/v1"
	terminalv1 "github.com/swanhubx/swanlab/core/proto/swanlab/terminal/v1"
)

const (
	// DefaultSessionLease 是控制连接断开后保留 session 等待 reattach 的时长。
	// 它是可恢复窗口，不是清理协程超时；窗口到期后才 drain 并释放 session。
	DefaultSessionLease = 30 * time.Minute
	// maxCompletedBatches 限制每个 session 保留的幂等完成记录数量，防止无限增长。
	maxCompletedBatches = 4096
)

type inflightBatch struct {
	done    chan struct{}
	err     error
	waiters int
}

type sessionBinding struct {
	connID        uint64
	token         string
	epoch         uint64
	resumeCapable bool
	detached      bool
	leaseGen      uint64
	leaseTimer    *time.Timer
	holdActive    bool

	completed      map[string]struct{}
	completedOrder []string
	inflight       map[string]*inflightBatch
}

func newSessionBinding(connID uint64, token string, resumeCapable bool) *sessionBinding {
	return &sessionBinding{
		connID:        connID,
		token:         token,
		epoch:         1,
		resumeCapable: resumeCapable,
		completed:     make(map[string]struct{}),
		inflight:      make(map[string]*inflightBatch),
	}
}

func (b *sessionBinding) rememberCompleted(key string) {
	if _, exists := b.completed[key]; exists {
		return
	}
	if len(b.completedOrder) >= maxCompletedBatches {
		delete(b.completed, b.completedOrder[0])
		b.completedOrder = b.completedOrder[1:]
	}
	b.completed[key] = struct{}{}
	b.completedOrder = append(b.completedOrder, key)
}

// RunManager 是 service 依赖的会话编排接口，由 manager.Manager 实现；
// RPC 单测可注入 Fake，避免每个 RPC 用例都依赖真实云端。
type RunManager interface {
	DeliverRunStart(context.Context, config.Settings, *runv1.StartRecord) (*manager.StartResult, error)
	UpsertColumns(context.Context, string, []*columnv1.ColumnRecord) error
	UpsertScalars(context.Context, string, []*datav1.ScalarRecord) error
	UpsertMedia(context.Context, string, []*datav1.MediaRecord) error
	UpsertHistograms(context.Context, string, []*datav1.HistogramRecord) error
	UpsertLogs(context.Context, string, []*terminalv1.LogRecord) error
	UpsertSaves(context.Context, string, []*savev1.SaveRecord) error
	DeliverRunFinish(context.Context, string, *runv1.FinishRecord) error
	State(string) (manager.RunState, error)
	Stats(string) (*operationv1.OperationStats, error)
	Confirm(context.Context, string) (manager.ConfirmResult, error)
	DisconnectSession(context.Context, string) error
}

// CoreService 实现 CoreService 的业务接入网关。
type CoreService struct {
	controller *server.Controller
	lifecycle  *server.Lifecycle
	runs       RunManager

	connMu    sync.Mutex
	byConn    map[uint64]map[string]struct{}
	bySession map[string]uint64
	sessions  map[string]*sessionBinding
	cleanups  *disconnectPool

	sessionLease time.Duration
	onHold       func()
	onRelease    func()
}

// NewCoreService 创建 CoreService 接入服务实例，关联服务生命周期控制器与 Run 会话管理器。
func NewCoreService(controller *server.Controller, runManager RunManager) *CoreService {
	return &CoreService{
		controller:   controller,
		lifecycle:    controller.Lifecycle(),
		runs:         runManager,
		byConn:       make(map[uint64]map[string]struct{}),
		bySession:    make(map[string]uint64),
		sessions:     make(map[string]*sessionBinding),
		cleanups:     newDisconnectPool(defaultDisconnectGrace),
		sessionLease: DefaultSessionLease,
	}
}

// SetSessionLease 配置连接断开后的 session 保留窗口；必须为正时长。
func (s *CoreService) SetSessionLease(lease time.Duration) {
	if lease <= 0 {
		return
	}
	s.connMu.Lock()
	s.sessionLease = lease
	s.connMu.Unlock()
}

// SetLeaseHooks 注册逻辑会话保留/释放回调，供 IdleMonitor 在租约窗口内阻止空转退出。
func (s *CoreService) SetLeaseHooks(onHold, onRelease func()) {
	s.connMu.Lock()
	s.onHold = onHold
	s.onRelease = onRelease
	s.connMu.Unlock()
}

// requireReady 检查服务是否处于就绪状态，未就绪时返回 FailedPrecondition 错误。
func (s *CoreService) requireReady() error {
	if s.lifecycle.Ready() {
		return nil
	}
	return rpcstatus.Error(rpcstatus.FailedPrecondition, "service is not ready; call SpinupService first")
}

// SpinupService 执行服务启动握手，将服务状态置为就绪（Ready）。
func (s *CoreService) SpinupService(
	_ context.Context,
	_ *corev1.SpinupServiceRequest,
) (*corev1.SpinupServiceResponse, error) {
	if !s.lifecycle.Spinup() {
		return nil, rpcstatus.Error(rpcstatus.FailedPrecondition, "service is stopping or closed")
	}
	return &corev1.SpinupServiceResponse{}, nil
}

// TeardownService 请求关闭整个 Core 服务，异步触发控制器的关闭流程。
func (s *CoreService) TeardownService(
	_ context.Context,
	_ *corev1.TeardownServiceRequest,
) (*corev1.TeardownServiceResponse, error) {
	s.controller.Shutdown("teardown")
	return &corev1.TeardownServiceResponse{}, nil
}

// DeliverRunStart 接收并校验启动记录，创建新的 Run 会话并返回对应的 session_id。
// 每次调用创建一个独立会话：同一 run_id 可能来自多个进程（多 rank、resume 复用实验），
// 它们共享实验身份，但缓冲与上传状态必须各自独立。
// run_id 由 SDK 生成后透传，core 不补写。
func (s *CoreService) DeliverRunStart(
	ctx context.Context,
	req *corev1.DeliverRunStartRequest,
) (*corev1.DeliverRunStartResponse, error) {
	if err := s.requireReady(); err != nil {
		return nil, err
	}
	record := req.GetStartRecord()
	if record == nil {
		return nil, rpcstatus.Error(rpcstatus.InvalidArgument, "start_record must not be nil")
	}
	settings, err := settingsFromProto(req.GetCoreSettings())
	if err != nil {
		return nil, rpcstatus.Error(rpcstatus.InvalidArgument, err.Error())
	}
	result, err := s.runs.DeliverRunStart(ctx, settings, record)
	if err != nil {
		return nil, managerStartStatus(err)
	}
	if result.Path == "" && settings.NormalizedMode() == config.ModeOnline && !settings.RecoverOnline {
		s.cleanupDisconnectedSessions([]string{result.SessionID})
		return nil, rpcstatus.Error(rpcstatus.InvalidArgument, "project path is empty; online mode requires a path")
	}
	resumeToken, tokenErr := newResumeToken()
	if tokenErr != nil {
		s.cleanupDisconnectedSessions([]string{result.SessionID})
		return nil, rpcstatus.Errorf(rpcstatus.Internal, "generate resume token: %v", tokenErr)
	}
	epoch, bound := s.bindSession(ctx, result.SessionID, resumeToken, req.GetSupportsSessionResume())
	if !bound {
		s.cleanupDisconnectedSessions([]string{result.SessionID})
		return nil, rpcstatus.Error(rpcstatus.Canceled, "client connection closed during DeliverRunStart")
	}
	return &corev1.DeliverRunStartResponse{
		Success:          true,
		Run:              result.Run,
		Path:             result.Path,
		Name:             result.Name,
		GlobalStep:       result.GlobalStep,
		GlobalSystemStep: result.GlobalSystemStep,
		NewExperiment:    result.NewExperiment,
		SessionId:        result.SessionID,
		ResumeToken:      resumeToken,
		Epoch:            epoch,
	}, nil
}

// settingsFromProto 把 CoreSettings 一一映射为纯 Go 配置，并补齐 pydantic 未覆盖的下界。
func settingsFromProto(in *settingsv1.CoreSettings) (config.Settings, error) {
	settings, err := protoToSettings(in)
	if err != nil {
		return config.Settings{}, err
	}
	if settings.NormalizedMode() == config.ModeOnline {
		if settings.APIHost == "" {
			return config.Settings{}, errors.New("api_host must not be empty")
		}
		if settings.APIKey == "" {
			return config.Settings{}, errors.New("api_key must not be empty")
		}
	}
	if err := settings.Validate(); err != nil {
		return config.Settings{}, err
	}
	return settings, nil
}

func protoToSettings(in *settingsv1.CoreSettings) (config.Settings, error) {
	if in == nil {
		return config.Settings{}, errors.New("core_settings must not be nil")
	}
	return config.Settings{
		RunID:          in.GetRunId(),
		RunDir:         in.GetRunDir(),
		Mode:           modeFromProto(in.GetMode()),
		SectionRule:    in.GetSectionRule(),
		RecordBatch:    in.GetRecordBatch(),
		RecordInterval: in.GetRecordInterval(),
		SaveSize:       in.GetSaveSize(),
		SaveSplit:      in.GetSaveSplit(),
		SavePart:       in.GetSavePart(),
		SaveBatch:      in.GetSaveBatch(),
		SkipStore:      in.GetSkipStore(),
		RecoverOnline:  in.GetRecoverOnline(),
		APIKey:         in.GetApiKey(),
		APIHost:        in.GetApiHost(),
		WebHost:        in.GetWebHost(),

		UploadBudgetRecords:    in.GetUploadBudgetRecords(),
		UploadBudgetBytes:      in.GetUploadBudgetBytes(),
		HealthProbeInterval:    in.GetHealthProbeInterval(),
		HealthProbeTimeout:     in.GetHealthProbeTimeout(),
		HealthDegradeThreshold: in.GetHealthDegradeThreshold(),
		HealthRecoverThreshold: in.GetHealthRecoverThreshold(),
	}, nil
}

// modeFromProto 把 proto 枚举转换为 config.Mode；UNSPECIFIED 按 online 处理。
func modeFromProto(mode settingsv1.CoreMode) config.Mode {
	switch mode {
	case settingsv1.CoreMode_CORE_MODE_LOCAL:
		return config.ModeLocal
	case settingsv1.CoreMode_CORE_MODE_OFFLINE:
		return config.ModeOffline
	case settingsv1.CoreMode_CORE_MODE_DISABLED:
		return config.ModeDisabled
	default:
		return config.ModeOnline
	}
}

// UpsertColumns 定义一批指标列；空列表是合法的 no-op。
func (s *CoreService) UpsertColumns(
	ctx context.Context,
	req *corev1.UpsertColumnsRequest,
) (*emptypb.Empty, error) {
	if err := s.requireReady(); err != nil {
		return nil, err
	}
	if err := s.runIdempotentUpsert(ctx, req.GetSessionId(), req.GetSessionEpoch(), "columns", req.GetBatchId(), func() error {
		return s.runs.UpsertColumns(ctx, req.GetSessionId(), req.GetColumns())
	}); err != nil {
		return nil, mutationStatus(err)
	}
	return &emptypb.Empty{}, nil
}

// UpsertScalars 提交一批标量记录；空列表是合法的 no-op。
func (s *CoreService) UpsertScalars(
	ctx context.Context,
	req *corev1.UpsertScalarsRequest,
) (*emptypb.Empty, error) {
	if err := s.requireReady(); err != nil {
		return nil, err
	}
	if err := s.runIdempotentUpsert(ctx, req.GetSessionId(), req.GetSessionEpoch(), "scalars", req.GetBatchId(), func() error {
		return s.runs.UpsertScalars(ctx, req.GetSessionId(), req.GetData())
	}); err != nil {
		return nil, mutationStatus(err)
	}
	return &emptypb.Empty{}, nil
}

// UpsertMedia 提交一批媒体指标；空列表是合法的 no-op。
func (s *CoreService) UpsertMedia(
	ctx context.Context,
	req *corev1.UpsertMediaRequest,
) (*emptypb.Empty, error) {
	if err := s.requireReady(); err != nil {
		return nil, err
	}
	if err := s.runIdempotentUpsert(ctx, req.GetSessionId(), req.GetSessionEpoch(), "media", req.GetBatchId(), func() error {
		return s.runs.UpsertMedia(ctx, req.GetSessionId(), req.GetData())
	}); err != nil {
		return nil, mutationStatus(err)
	}
	return &emptypb.Empty{}, nil
}

// UpsertHistograms 提交一批直方图记录；空列表是合法的 no-op。
func (s *CoreService) UpsertHistograms(
	ctx context.Context,
	req *corev1.UpsertHistogramsRequest,
) (*emptypb.Empty, error) {
	if err := s.requireReady(); err != nil {
		return nil, err
	}
	if err := s.runIdempotentUpsert(ctx, req.GetSessionId(), req.GetSessionEpoch(), "histograms", req.GetBatchId(), func() error {
		return s.runs.UpsertHistograms(ctx, req.GetSessionId(), req.GetData())
	}); err != nil {
		return nil, mutationStatus(err)
	}
	return &emptypb.Empty{}, nil
}

// UpsertLogs 提交一批终端日志；空列表是合法的 no-op。
func (s *CoreService) UpsertLogs(
	ctx context.Context,
	req *corev1.UpsertLogsRequest,
) (*emptypb.Empty, error) {
	if err := s.requireReady(); err != nil {
		return nil, err
	}
	if err := s.runIdempotentUpsert(ctx, req.GetSessionId(), req.GetSessionEpoch(), "logs", req.GetBatchId(), func() error {
		return s.runs.UpsertLogs(ctx, req.GetSessionId(), req.GetLogs())
	}); err != nil {
		return nil, mutationStatus(err)
	}
	return &emptypb.Empty{}, nil
}

// UpsertSaves 提交一批保存记录；空列表是合法的 no-op。
func (s *CoreService) UpsertSaves(
	ctx context.Context,
	req *corev1.UpsertSavesRequest,
) (*emptypb.Empty, error) {
	if err := s.requireReady(); err != nil {
		return nil, err
	}
	if err := s.runIdempotentUpsert(ctx, req.GetSessionId(), req.GetSessionEpoch(), "saves", req.GetBatchId(), func() error {
		return s.runs.UpsertSaves(ctx, req.GetSessionId(), req.GetSaves())
	}); err != nil {
		return nil, mutationStatus(err)
	}
	return &emptypb.Empty{}, nil
}

// DeliverRunFinish 执行指定会话的收尾序列。
// 收尾失败（Intake.Close 中断）不是 RPC 错误，而是 success=false + message，
// 会话保留供 Confirm 重试；参数错误与状态错误仍走 RPC 状态码。
func (s *CoreService) DeliverRunFinish(
	ctx context.Context,
	req *corev1.DeliverRunFinishRequest,
) (*corev1.DeliverRunFinishResponse, error) {
	if err := s.requireReady(); err != nil {
		return nil, err
	}
	record := req.GetFinishRecord()
	if record == nil {
		return nil, rpcstatus.Error(rpcstatus.InvalidArgument, "finish_record must not be nil")
	}
	if err := s.validateLifecycleEpoch(req.GetSessionId(), req.GetSessionEpoch(), false); err != nil {
		return nil, mutationStatus(err)
	}
	if err := s.runs.DeliverRunFinish(ctx, req.GetSessionId(), record); err != nil {
		if errors.Is(err, manager.ErrRunFailed) {
			return &corev1.DeliverRunFinishResponse{Success: false, Message: err.Error()}, nil
		}
		return nil, managerStatus(err)
	}
	return &corev1.DeliverRunFinishResponse{Success: true}, nil
}

// GetOperationStats 查询指定会话的当前运行与排空状态。
func (s *CoreService) GetOperationStats(
	_ context.Context,
	req *corev1.GetOperationStatsRequest,
) (*corev1.GetOperationStatsResponse, error) {
	if err := s.requireReady(); err != nil {
		return nil, err
	}
	runState, err := s.runs.State(req.GetSessionId())
	if err != nil {
		return nil, managerStatus(err)
	}
	stats, err := s.runs.Stats(req.GetSessionId())
	if err != nil {
		return nil, managerStatus(err)
	}
	stats.State = coreState(runState)
	return &corev1.GetOperationStatsResponse{
		Success: true,
		Stats:   stats,
	}, nil
}

// coreState 把内部生命周期状态映射为对外的 CoreState。
// DRAINING 仍对外表现 RUNNING，直到 uploader 真正排空。
func coreState(state manager.RunState) operationv1.CoreState {
	switch state {
	case manager.RunStateDrained, manager.RunStateFailed:
		return operationv1.CoreState_CORE_STATE_FINISHED
	default:
		return operationv1.CoreState_CORE_STATE_RUNNING
	}
}

// ConfirmRunFinish 确认会话已完成并释放相关资源。
// stop_experiment 失败通过 success=false + 本地副本提示返回，会话保留可重试。
func (s *CoreService) ConfirmRunFinish(
	ctx context.Context,
	req *corev1.ConfirmRunFinishRequest,
) (*corev1.ConfirmRunFinishResponse, error) {
	if err := s.requireReady(); err != nil {
		return nil, err
	}
	if err := s.validateLifecycleEpoch(req.GetSessionId(), req.GetSessionEpoch(), true); err != nil {
		return nil, mutationStatus(err)
	}
	result, err := s.runs.Confirm(ctx, req.GetSessionId())
	if err != nil {
		return nil, managerStatus(err)
	}
	if result.Released || !result.ReleaseFailed {
		s.unbindSession(req.GetSessionId())
	}
	message := result.Message
	if message == "" {
		message = "OK"
	}
	if result.ReleaseFailed && result.Retryable {
		// 可重试的释放失败返回 Unavailable；确定性失败仍返回 success=false。
		return nil, rpcstatus.Error(rpcstatus.Unavailable, message)
	}
	return &corev1.ConfirmRunFinishResponse{
		Success: !result.ReleaseFailed,
		Message: message,
	}, nil
}

// validateLifecycleEpoch 校验 Finish/Confirm 等生命周期请求来自当前附着连接。
// allowReleased=true 用于 Confirm：binding 已因成功释放而删除时仍允许进入 manager，
// 由其 released 缓存对“响应丢失后的重复 Confirm”做幂等返回。
func (s *CoreService) validateLifecycleEpoch(sessionID string, epoch uint64, allowReleased bool) error {
	if epoch == 0 {
		return nil // 兼容尚未携带 epoch 的旧客户端
	}
	s.connMu.Lock()
	defer s.connMu.Unlock()
	binding := s.sessions[sessionID]
	if binding == nil {
		if allowReleased {
			return nil
		}
		return manager.ErrSessionNotFound
	}
	if binding.detached {
		return rpcstatus.Error(rpcstatus.Unavailable, "session is temporarily detached; reattach required")
	}
	if binding.epoch != epoch {
		return rpcstatus.Errorf(
			rpcstatus.Unavailable,
			"session epoch %d is stale; current epoch is %d",
			epoch,
			binding.epoch,
		)
	}
	return nil
}

// managerStartStatus 将启动阶段错误映射为 RPC 状态码。
//
// 服务端响应/协议/网络错误统一映射为 Unavailable，让 SDK 进入 on_online_error
// 的恢复或降级路径，而不是因服务端状态中断训练；本地配置/参数错误仍沿用 managerStatus。
func managerStartStatus(err error) error {
	if errors.Is(err, manager.ErrResumeCreated) {
		return rpcstatus.Error(rpcstatus.FailedPrecondition, err.Error())
	}
	if client.IsAuthenticationError(err) {
		return rpcstatus.Error(rpcstatus.Unauthenticated, err.Error())
	}
	var apiErr *client.APIError
	if errors.As(err, &apiErr) || client.IsInvalidResponse(err) || errors.Is(err, manager.ErrServerUnreachable) {
		return rpcstatus.Error(rpcstatus.Unavailable, err.Error())
	}
	return managerStatus(err)
}

// managerStatus 将 manager 层的领域错误转换为对应的 RPC 状态码。
func managerStatus(err error) error {
	switch {
	case errors.Is(err, manager.ErrEmptySessionID):
		return rpcstatus.Error(rpcstatus.InvalidArgument, err.Error())
	case errors.Is(err, manager.ErrSessionNotFound):
		return rpcstatus.Error(rpcstatus.NotFound, err.Error())
	case errors.Is(err, manager.ErrRunNotFinished):
		return rpcstatus.Error(rpcstatus.FailedPrecondition, err.Error())
	case errors.Is(err, manager.ErrRunFailed):
		return rpcstatus.Error(rpcstatus.FailedPrecondition, err.Error())
	case errors.Is(err, manager.ErrNotRunning):
		return rpcstatus.Error(rpcstatus.FailedPrecondition, err.Error())
	case errors.Is(err, manager.ErrStoreUnavailable):
		// 本地存储已降级，无法落盘，按确定性失败处理，避免客户端重试。
		return rpcstatus.Error(rpcstatus.FailedPrecondition, err.Error())
	case errors.Is(err, manager.ErrOverloaded):
		return rpcstatus.Error(rpcstatus.ResourceExhausted, err.Error())
	case errors.Is(err, manager.ErrInvalidSettings), errors.Is(err, manager.ErrInvalidStartRecord),
		errors.Is(err, manager.ErrInvalidFinishRecord), errors.Is(err, manager.ErrInvalidRecord),
		errors.Is(err, manager.ErrRequestTooLarge):
		return rpcstatus.Error(rpcstatus.InvalidArgument, err.Error())
	case errors.Is(err, client.ErrMissingAPIKey), errors.Is(err, client.ErrMissingAPIHost):
		return rpcstatus.Error(rpcstatus.InvalidArgument, err.Error())
	case errors.Is(err, manager.ErrTooManySessions):
		return rpcstatus.Error(rpcstatus.ResourceExhausted, err.Error())
	case errors.Is(err, manager.ErrServerUnreachable):
		return rpcstatus.Error(rpcstatus.Unavailable, err.Error())
	case client.IsAuthenticationError(err):
		return rpcstatus.Error(rpcstatus.Unauthenticated, err.Error())
	case client.IsNotFound(err):
		return rpcstatus.Error(rpcstatus.NotFound, err.Error())
	case client.IsInvalidResponse(err):
		// 云端响应不符合协议是服务端问题，不归为调用方参数错误。
		return rpcstatus.Error(rpcstatus.Internal, err.Error())
	case client.IsRetryable(err):
		return rpcstatus.Error(rpcstatus.Unavailable, err.Error())
	case errors.Is(err, context.DeadlineExceeded):
		return rpcstatus.Error(rpcstatus.DeadlineExceeded, err.Error())
	case errors.Is(err, context.Canceled):
		return rpcstatus.Error(rpcstatus.Canceled, err.Error())
	default:
		return rpcstatus.Error(rpcstatus.Internal, err.Error())
	}
}

func newResumeToken() (string, error) {
	var raw [32]byte
	if _, err := rand.Read(raw[:]); err != nil {
		return "", err
	}
	return hex.EncodeToString(raw[:]), nil
}

func (s *CoreService) bindSession(ctx context.Context, sessionID, resumeToken string, resumeCapable bool) (uint64, bool) {
	if sessionID == "" {
		return 0, true
	}
	connID, _ := server.ConnIDFromContext(ctx)
	s.connMu.Lock()
	defer s.connMu.Unlock()
	if s.cleanups.isClosed() || server.IsConnClosed(ctx) {
		return 0, false
	}
	binding := newSessionBinding(connID, resumeToken, resumeCapable)
	s.sessions[sessionID] = binding
	if connID != 0 {
		sessions := s.byConn[connID]
		if sessions == nil {
			sessions = make(map[string]struct{})
			s.byConn[connID] = sessions
		}
		sessions[sessionID] = struct{}{}
		s.bySession[sessionID] = connID
	}
	return binding.epoch, true
}

func (s *CoreService) unbindSession(sessionID string) {
	if sessionID == "" {
		return
	}
	s.connMu.Lock()
	if binding := s.sessions[sessionID]; binding != nil {
		if binding.leaseTimer != nil {
			binding.leaseTimer.Stop()
			binding.leaseTimer = nil
		}
		if binding.holdActive {
			binding.holdActive = false
			if s.onRelease != nil {
				s.onRelease()
			}
		}
		delete(s.sessions, sessionID)
	}
	if connID, ok := s.bySession[sessionID]; ok {
		delete(s.bySession, sessionID)
		if sessions := s.byConn[connID]; sessions != nil {
			delete(sessions, sessionID)
			if len(sessions) == 0 {
				delete(s.byConn, connID)
			}
		}
	}
	s.connMu.Unlock()
}

func mutationStatus(err error) error {
	var statusErr *rpcstatus.StatusError
	if errors.As(err, &statusErr) {
		return err
	}
	return managerStatus(err)
}

// runIdempotentUpsert 校验 session epoch，并按 Idempotency-Key（batch_id）做同 session 内去重。
// epoch=0 保留给旧客户端；新 SDK 总是携带 DeliverRunStart 返回的正 epoch。
func (s *CoreService) runIdempotentUpsert(
	ctx context.Context,
	sessionID string,
	epoch uint64,
	kind string,
	batchID string,
	fn func() error,
) error {
	if epoch == 0 {
		return fn()
	}
	key := kind + "\x00" + batchID
	for {
		s.connMu.Lock()
		binding := s.sessions[sessionID]
		if binding == nil {
			s.connMu.Unlock()
			return manager.ErrSessionNotFound
		}
		if binding.detached {
			s.connMu.Unlock()
			return rpcstatus.Error(rpcstatus.Unavailable, "session is temporarily detached; reattach required")
		}
		if binding.epoch != epoch {
			s.connMu.Unlock()
			return rpcstatus.Errorf(
				rpcstatus.Unavailable,
				"session epoch %d is stale; current epoch is %d",
				epoch,
				binding.epoch,
			)
		}
		if batchID == "" {
			s.connMu.Unlock()
			return fn()
		}
		if _, ok := binding.completed[key]; ok {
			s.connMu.Unlock()
			return nil
		}
		if inflight, ok := binding.inflight[key]; ok {
			inflight.waiters++
			done := inflight.done
			s.connMu.Unlock()
			select {
			case <-ctx.Done():
				return ctx.Err()
			case <-done:
			}
			// leader 因自身请求上下文取消而退出时，不代表批次被确定性拒绝；
			// 当前等待者重新竞争执行权，用自己的上下文继续提交同一 Idempotency-Key。
			if errors.Is(inflight.err, context.Canceled) || errors.Is(inflight.err, context.DeadlineExceeded) {
				if err := ctx.Err(); err != nil {
					return err
				}
				continue
			}
			return inflight.err
		}
		inflight := &inflightBatch{done: make(chan struct{})}
		binding.inflight[key] = inflight
		s.connMu.Unlock()

		err := s.runInflightUpsert(binding, key, inflight, fn)
		return err
	}
}

func (s *CoreService) runInflightUpsert(
	binding *sessionBinding,
	key string,
	inflight *inflightBatch,
	fn func() error,
) (err error) {
	defer func() {
		if recovered := recover(); recovered != nil {
			err = rpcstatus.Errorf(rpcstatus.Internal, "idempotent upsert panicked: %v", recovered)
			s.finishInflightUpsert(binding, key, inflight, err)
			panic(recovered)
		}
		s.finishInflightUpsert(binding, key, inflight, err)
	}()
	return fn()
}

func (s *CoreService) finishInflightUpsert(
	binding *sessionBinding,
	key string,
	inflight *inflightBatch,
	err error,
) {
	s.connMu.Lock()
	inflight.err = err
	if binding.inflight[key] == inflight {
		delete(binding.inflight, key)
	}
	if err == nil {
		binding.rememberCompleted(key)
	}
	close(inflight.done)
	s.connMu.Unlock()
}

// ResumeRunSession 用新的控制连接重新附着仍处于租约窗口内的 session。
// 允许新连接接管尚未被服务端察觉已关闭的旧连接；epoch 递增用于 fencing 旧请求。
func (s *CoreService) ResumeRunSession(
	ctx context.Context,
	req *corev1.ResumeRunSessionRequest,
) (*corev1.ResumeRunSessionResponse, error) {
	if err := s.requireReady(); err != nil {
		return nil, err
	}
	sessionID := req.GetSessionId()
	if sessionID == "" {
		return nil, rpcstatus.Error(rpcstatus.InvalidArgument, manager.ErrEmptySessionID.Error())
	}
	connID, ok := server.ConnIDFromContext(ctx)
	if !ok || connID == 0 {
		return nil, rpcstatus.Error(rpcstatus.FailedPrecondition, "resume requires a tracked transport connection")
	}

	s.connMu.Lock()
	binding := s.sessions[sessionID]
	if binding == nil {
		s.connMu.Unlock()
		return nil, managerStatus(manager.ErrSessionNotFound)
	}
	token := req.GetResumeToken()
	if token == "" || subtle.ConstantTimeCompare([]byte(binding.token), []byte(token)) != 1 {
		s.connMu.Unlock()
		return nil, rpcstatus.Error(rpcstatus.Unauthenticated, "invalid resume token")
	}
	if s.cleanups.isClosed() || server.IsConnClosed(ctx) {
		s.connMu.Unlock()
		return nil, rpcstatus.Error(rpcstatus.Unavailable, "client connection closed during ResumeRunSession")
	}

	// 新连接接管旧连接：旧 StateClosed 回调迟到时会因找不到映射而成为 no-op。
	if binding.connID != 0 {
		if sessions := s.byConn[binding.connID]; sessions != nil {
			delete(sessions, sessionID)
			if len(sessions) == 0 {
				delete(s.byConn, binding.connID)
			}
		}
	}
	if binding.leaseTimer != nil {
		binding.leaseTimer.Stop()
		binding.leaseTimer = nil
	}
	binding.leaseGen++
	if binding.holdActive {
		binding.holdActive = false
		if s.onRelease != nil {
			s.onRelease()
		}
	}
	binding.detached = false
	binding.connID = connID
	binding.epoch++
	epoch := binding.epoch

	sessions := s.byConn[connID]
	if sessions == nil {
		sessions = make(map[string]struct{})
		s.byConn[connID] = sessions
	}
	sessions[sessionID] = struct{}{}
	s.bySession[sessionID] = connID
	leaseMs := uint64(0)
	if s.sessionLease > 0 {
		leaseMs = uint64(s.sessionLease / time.Millisecond)
	}
	s.connMu.Unlock()

	return &corev1.ResumeRunSessionResponse{
		Success:    true,
		Message:    "OK",
		Epoch:      epoch,
		LeaseTtlMs: leaseMs,
	}, nil
}

// HandleConnDisconnect 将断开连接名下的 session 置为 detached，并在租约窗口内等待 reattach。
// 只有租约到期仍未恢复时才异步排空并释放 session；重复断连回调幂等。
func (s *CoreService) HandleConnDisconnect(connID uint64) {
	if connID == 0 {
		return
	}
	s.connMu.Lock()
	bound := s.byConn[connID]
	if len(bound) == 0 {
		delete(s.byConn, connID)
		s.connMu.Unlock()
		return
	}
	delete(s.byConn, connID)
	var immediateCleanup []string
	for sessionID := range bound {
		binding := s.sessions[sessionID]
		if binding == nil || binding.connID != connID {
			continue
		}
		if !binding.resumeCapable {
			delete(s.sessions, sessionID)
			delete(s.bySession, sessionID)
			immediateCleanup = append(immediateCleanup, sessionID)
			continue
		}
		binding.connID = 0
		binding.detached = true
		binding.leaseGen++
		gen := binding.leaseGen
		if !binding.holdActive {
			binding.holdActive = true
			if s.onHold != nil {
				s.onHold()
			}
		}
		lease := s.sessionLease
		if lease <= 0 {
			lease = DefaultSessionLease
		}
		binding.leaseTimer = time.AfterFunc(lease, func() {
			s.expireDetachedSession(sessionID, gen)
		})
	}
	s.connMu.Unlock()
	if len(immediateCleanup) > 0 {
		s.cleanupDisconnectedSessions(immediateCleanup)
	}
}

func (s *CoreService) expireDetachedSession(sessionID string, gen uint64) {
	s.connMu.Lock()
	binding := s.sessions[sessionID]
	if binding == nil || !binding.detached || binding.connID != 0 || binding.leaseGen != gen {
		s.connMu.Unlock()
		return
	}
	delete(s.sessions, sessionID)
	delete(s.bySession, sessionID)
	if binding.leaseTimer != nil {
		binding.leaseTimer.Stop()
		binding.leaseTimer = nil
	}
	if binding.holdActive {
		binding.holdActive = false
		if s.onRelease != nil {
			s.onRelease()
		}
	}
	s.connMu.Unlock()

	s.cleanupDisconnectedSessions([]string{sessionID})
}

func (s *CoreService) cleanupDisconnectedSessions(sessions []string) {
	if len(sessions) == 0 {
		return
	}
	s.cleanups.goRun(func(ctx context.Context) {
		for _, sid := range sessions {
			if err := s.runs.DisconnectSession(ctx, sid); err != nil {
				console.Warningf("disconnect cleanup for session %q failed: %v", sid, err)
			}
		}
	})
}

// WaitDisconnectCleanups 封闭新的断连清理派发并等待在途清理协程结束；超时后取消清理上下文。
func (s *CoreService) WaitDisconnectCleanups(ctx context.Context) error {
	s.connMu.Lock()
	for sessionID, binding := range s.sessions {
		if binding.leaseTimer != nil {
			binding.leaseTimer.Stop()
			binding.leaseTimer = nil
		}
		if binding.holdActive {
			binding.holdActive = false
			if s.onRelease != nil {
				s.onRelease()
			}
		}
		delete(s.sessions, sessionID)
		delete(s.bySession, sessionID)
	}
	s.byConn = make(map[uint64]map[string]struct{})
	s.connMu.Unlock()
	return s.cleanups.wait(ctx)
}
