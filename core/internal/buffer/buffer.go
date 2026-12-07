// Package buffer 实现会话入口分发器 intake：两阶段接收、容量预留与双通道路由。
//
// Reserve 只做只读预检与容量预留；Commit 分配 storeSeq、写本地并分流到上传。
// 本地 run-*.swanlab 是唯一事实源：
//   - 数据类记录同时进入本地与上传；
//   - Start(-1)/Finish(-2) 只落本地；
//   - 崩溃 error_log 只上传；
//   - SAVE_POLICY_END 先落本地、Close 时再上传。
//
// 本地通道满时只做有界反压，调用方保留数据后重试；只有真实写失败才降级为
// 上传兜底。暂停投递期间保留未确认落盘的记录，写盘失败时重新投入上传。
// skip_store 是启动期配置，运行期磁盘写满只置 storeDegraded，不会修改配置。
package buffer

import (
	"context"
	"errors"
	"fmt"
	"sync"
	"sync/atomic"
	"time"

	"google.golang.org/protobuf/proto"

	"github.com/swanhubx/swanlab/core/internal/budget"
	"github.com/swanhubx/swanlab/core/internal/pkg/console"
	"github.com/swanhubx/swanlab/core/internal/pkg/record"
	"github.com/swanhubx/swanlab/core/internal/store"
	recordv1 "github.com/swanhubx/swanlab/core/proto/swanlab/record/v1"
)

const (
	// DefaultQueueWait 是本地通道、上传预算或上传槽位不足时的有界等待上限。
	DefaultQueueWait = 2 * time.Second
	// DefaultUploadQueue 是上传通道的默认容量，与单批上限对齐。
	DefaultUploadQueue = 10_000
	// DefaultPendingDeferred 是 Close 前暂存的 SAVE_POLICY_END 记录上限。
	// 延迟记录不占上传预算，靠这个条数上限保持 pending 有界。
	DefaultPendingDeferred = 1024
	// defaultStorePollInterval 是等待本地或上传通道腾出空间时的轮询间隔。
	defaultStorePollInterval = 10 * time.Millisecond
)

var (
	// ErrClosed 表示 intake 入口已经封闭。
	ErrClosed = errors.New("buffer: intake is closed")
	// ErrOverloaded 表示容量在等待上限内没有释放，调用方保留数据后可重试。
	ErrOverloaded = errors.New("buffer: capacity exhausted")
	// ErrBatchTooLarge 表示单批超过通道容量，重试不会成功。
	ErrBatchTooLarge = errors.New("buffer: batch exceeds queue capacity")
	// ErrOverReserved 表示本次提交超出 Reserve 预留的配额，属于调用方错误。
	ErrOverReserved = errors.New("buffer: commit exceeds reservation")
	// ErrStoreDegraded 表示 StoreOnly 会话无法落盘，重试不会成功。
	ErrStoreDegraded = errors.New("buffer: local store is degraded")
	// ErrNotPaused 表示上传投递未暂停或已经恢复，无需补投。
	ErrNotPaused = errors.New("buffer: uploads are not paused")
	// ErrBackfillStale 表示补投尾部与最新提交不一致，需要重新读取后再交接。
	ErrBackfillStale = errors.New("buffer: backfill tail is stale")
	// ErrBackfillBlocked 表示上传通道暂时没有容纳尾部的槽位，可重试。
	ErrBackfillBlocked = errors.New("buffer: backfill tail waits for upload capacity")
	// errQueueWait 标记本地通道等待超时；与调用方 ctx 取消区分开。
	errQueueWait = errors.New("buffer: local queue wait exceeded")
)

// Options 是 Intake 的构造参数。
type Options struct {
	// SkipStore 是启动期配置，创建后只读；为 true 时不写本地，Store 必须为 nil。
	SkipStore bool
	// StoreOnly 为 true 时所有记录只写本地，不进入上传通道（local/offline）。
	StoreOnly bool
	// Store 是 AsyncWriter 的写入入口，容量应不小于单批最大记录数。
	Store chan<- store.Request
	// StartSeq 是续传时已有本地记录条数；新记录的 storeSeq 从 StartSeq+1 开始。
	StartSeq int64
	// UploadQueue 是上传通道容量，应不小于单批最大记录数；<=0 取 DefaultUploadQueue。
	UploadQueue int
	// PendingDeferred 是 Close 前暂存的 SAVE_POLICY_END 记录上限；<=0 取 DefaultPendingDeferred。
	PendingDeferred int
	// Budget 是会话级上传预算。
	Budget *budget.Budget
	// Degraded 是运行期 storeDegraded 标志：写/Flush/序列化失败置位，
	// 容量不足不置位；不会回写配置。为 nil 时内部自建（测试用）。
	Degraded *atomic.Bool
	// Flushed 返回已完整落盘的 storeSeq；!SkipStore 时必填。
	// 用于确认暂停期间的记录已安全落盘，不得回调 Intake。
	Flushed func() int64
	// IsSuspended 返回站点健康状态是否要求暂停上传投递；nil 表示未降级。
	// 回调必须非阻塞，且不得反向调用 Intake。
	IsSuspended func() bool
	// OnAdmit 在记录首次进入上传管线时回调待上传条数（Start/Finish 不计）；
	// Close 补投、recovery 与重试都不会再次回调。回调必须非阻塞。
	OnAdmit func(n int64)
	// OnPause 在暂停状态发布后回调首个未投递记录的 storeSeq；已在暂停时不重复调用。
	// 回调必须非阻塞。
	OnPause func(storeSeq int64)
	// OnStored 在记录写入本地通道并分配 storeSeq 后、投递上传前回调（仍在 Intake.mu 内）。
	// 暂停期间（seq >= pauseSeq）的记录在 Commit 时跳过，恢复后由 backfill 读取本地文件时再通知。
	// 回调必须非阻塞，且不得反向调用 Intake。
	OnStored func(rec *recordv1.Record, storeSeq int64)
	// QueueWait 是容量不足时的有界等待上限，<=0 取 DefaultQueueWait。
	QueueWait time.Duration
	// StorePollInterval 是本地通道等待的轮询间隔，<=0 取 10ms。
	StorePollInterval time.Duration
}

// Demand 是一次提交对两条通道的容量需求。
type Demand struct {
	// Store 是需要写入本地通道的记录数；SkipStore 时忽略。
	Store int
	// Upload 是需要立即进入上传通道的记录数（不含 Deferred）。
	Upload int
	// Deferred 是 SAVE_POLICY_END 记录数：先落本地，Close 时上传。
	// 只占 pending 条数上限（Options.PendingDeferred），不占上传预算；
	// Close 投递时才补扣，可能短暂超额。
	Deferred int
	// Bytes 是 Upload 记录的序列化字节数估算。
	Bytes int64
}

// Ticket 是 Reserve 返回的预留凭证，由 Commit 消费或 Release 归还。
type Ticket struct {
	store   int
	upload  int // 已占用的上传预算条数，仅覆盖立即投递的记录
	slots   int // 已预留的上传通道槽位，仅覆盖立即投递的记录
	pending int // 已占用的延迟记录暂存名额
	bytes   int64
	paused  bool
}

// Intake 是单个会话的入口分发器，并发安全。
type Intake struct {
	skipStore   bool
	storeOnly   bool
	storeOut    chan<- store.Request
	upload      chan *recordv1.Record
	budget      *budget.Budget
	degraded    *atomic.Bool
	flushed     func() int64
	isSuspended func() bool
	onAdmit     func(int64)
	onPause     func(int64)
	onStored    func(*recordv1.Record, int64)
	wait        time.Duration
	poll        time.Duration
	uploadCap   int

	mu              sync.Mutex
	closeMu         sync.Mutex
	closeOnce       sync.Once
	nextSeq         int64
	pendingStore    int
	pendingUpload   int
	pendingDeferred int // 已预留、尚未落入 pending 的延迟记录条数
	pendingCap      int
	pending         []*recordv1.Record
	unconfirmed     []unconfirmedRec
	recovery        []*recordv1.Record
	pauseSeq        int64 // 0 表示未暂停；非零为首个未投递记录的 storeSeq
	closed          bool
}

// New 校验参数并创建 intake。
func New(opts Options) (*Intake, error) {
	if opts.Budget == nil {
		return nil, errors.New("buffer: nil budget")
	}
	if !opts.SkipStore && opts.Store == nil {
		return nil, errors.New("buffer: nil store channel")
	}
	if opts.SkipStore && opts.StoreOnly {
		return nil, errors.New("buffer: store_only requires the local store")
	}
	if !opts.SkipStore && opts.Flushed == nil {
		return nil, errors.New("buffer: nil flushed callback")
	}
	if opts.QueueWait <= 0 {
		opts.QueueWait = DefaultQueueWait
	}
	if opts.StorePollInterval <= 0 {
		opts.StorePollInterval = defaultStorePollInterval
	}
	degraded := opts.Degraded
	if degraded == nil {
		degraded = &atomic.Bool{}
	}
	queue := opts.UploadQueue
	if queue <= 0 {
		queue = DefaultUploadQueue
	}
	upload := make(chan *recordv1.Record, queue)
	pendingCap := opts.PendingDeferred
	if pendingCap <= 0 {
		pendingCap = DefaultPendingDeferred
	}
	t := &Intake{
		skipStore:   opts.SkipStore,
		storeOnly:   opts.StoreOnly,
		storeOut:    opts.Store,
		upload:      upload,
		budget:      opts.Budget,
		degraded:    degraded,
		flushed:     opts.Flushed,
		isSuspended: opts.IsSuspended,
		onAdmit:     opts.OnAdmit,
		onPause:     opts.OnPause,
		onStored:    opts.OnStored,
		wait:        opts.QueueWait,
		poll:        opts.StorePollInterval,
		uploadCap:   cap(upload),
		pendingCap:  pendingCap,
		nextSeq:     opts.StartSeq,
	}
	return t, nil
}

// UploadOut 返回上传通道；intake 在 Close 时封闭它，消费方读尽缓冲区后退出。
func (t *Intake) UploadOut() <-chan *recordv1.Record { return t.upload }

// Reserve 预留本地通道、上传预算、上传槽位与延迟记录暂存名额，不修改记录状态。
//
// 预留失败不产生任何副作用。本地通道满时在 QueueWait 内有界等待，仍失败
// 返回 ErrOverloaded，由调用方保留数据后重试。
//
// 本地副本完整时，若已暂停、站点异常、预算不足或上传通道满，
// 立即记录直接只写本地，不阻塞调用方。延迟记录（SAVE_POLICY_END）
// 不占预算，只占 pending 上限，Close 投递时再补扣。没有本地副本时禁止暂停，
// 立即记录在 QueueWait 内等待预算与通道空间，超时返回 ErrOverloaded。
func (t *Intake) Reserve(ctx context.Context, d Demand) (Ticket, error) {
	if d.Store < 0 || d.Upload < 0 || d.Deferred < 0 || d.Bytes < 0 {
		return Ticket{}, fmt.Errorf("buffer: invalid demand store=%d upload=%d deferred=%d bytes=%d",
			d.Store, d.Upload, d.Deferred, d.Bytes)
	}
	if t.storeOnly {
		d.Upload, d.Deferred, d.Bytes = 0, 0, 0
	}

	t.mu.Lock()
	if t.closed {
		t.mu.Unlock()
		return Ticket{}, ErrClosed
	}
	if t.storeOnly && t.degraded.Load() {
		t.mu.Unlock()
		return Ticket{}, fmt.Errorf("%w: no local copy in store-only mode", ErrStoreDegraded)
	}
	paused := t.pauseSeq != 0
	if t.degraded.Load() {
		t.collectUnconfirmedLocked()
	}
	t.trimUnconfirmedLocked()
	t.mu.Unlock()

	local := !t.skipStore && !t.degraded.Load()
	tk, err := t.reserveStoreSide(ctx, d, local)
	if err != nil {
		return Ticket{}, err
	}
	if d.Upload == 0 && d.Deferred == 0 {
		return tk, nil
	}
	if !t.reserveDeferred(d.Deferred) {
		// 暂存的 END 保存有条数上限：占满时反压调用方。
		t.releaseStore(tk.store)
		return Ticket{}, overload(nil)
	}
	tk.pending = d.Deferred
	res, err := t.reserveUploadSide(ctx, d, local, paused, tk)
	if err != nil {
		t.releaseDeferred(tk.pending)
		return Ticket{}, err
	}
	return res, nil
}

// reserveStoreSide 预留本地通道；降级或 skip_store 时归还本地预留。
func (t *Intake) reserveStoreSide(ctx context.Context, d Demand, local bool) (Ticket, error) {
	var tk Ticket
	if local && d.Store > 0 {
		err := t.reserveStore(ctx, d.Store)
		switch {
		case err == nil:
			tk.store = d.Store
		case errors.Is(err, ErrBatchTooLarge):
			return Ticket{}, err
		case errors.Is(err, errQueueWait):
			// 本地是唯一事实源：容量不足时反压调用方重试，绝不丢弃/降级。
			return Ticket{}, overload(err)
		case errors.Is(err, context.Canceled), errors.Is(err, context.DeadlineExceeded):
			return Ticket{}, err
		default:
			return Ticket{}, overload(err)
		}
	}
	if !local {
		t.releaseStore(tk.store)
		tk.store = 0
	}
	return tk, nil
}

// reserveUploadSide 为立即上传记录预留预算与通道空间；有完整本地副本且无法立即投递时改为只写本地。
func (t *Intake) reserveUploadSide(ctx context.Context, d Demand, local, paused bool, tk Ticket) (Ticket, error) {
	if d.Upload == 0 {
		return tk, nil
	}
	if local {
		if paused || (t.isSuspended != nil && t.isSuspended()) {
			// 已在暂停或站点降级：立即记录只落本地。
			tk.paused = true
			return tk, nil
		}
		if !t.budget.TryAcquire(int64(d.Upload), d.Bytes) {
			// 预算已满：只标记票据暂停，由 Commit 在真正提交时发布全局暂停状态。
			// 票据被放弃或提交失败时不能遗留暂停，否则后续批次会绕过预算获取。
			tk.paused = true
			return tk, nil
		}
		if !t.tryReserveUpload(d.Upload) {
			// 上传通道已满：归还刚占用的预算，改为只写本地。
			t.budget.Release(int64(d.Upload), d.Bytes)
			tk.paused = true
			return tk, nil
		}
		tk.upload, tk.bytes = d.Upload, d.Bytes
		tk.slots = d.Upload
		return tk, nil
	}

	// 无完整本地副本：立即记录必须占用配额与槽位，禁止暂停投递。
	actx, cancel := context.WithTimeoutCause(ctx, t.wait, errQueueWait)
	err := t.budget.Acquire(actx, int64(d.Upload), d.Bytes)
	cause := context.Cause(actx)
	cancel()
	if err != nil {
		t.releaseStore(tk.store)
		if errors.Is(cause, errQueueWait) {
			return Ticket{}, overload(err)
		}
		return Ticket{}, err
	}
	tk.upload, tk.bytes = d.Upload, d.Bytes

	// 上传通道槽位只覆盖立即投递的记录，延迟记录在 Close 时才入队。
	if err := t.reserveUpload(ctx, d.Upload); err != nil {
		t.budget.Release(int64(tk.upload), tk.bytes)
		t.releaseStore(tk.store)
		if errors.Is(err, ErrBatchTooLarge) ||
			errors.Is(err, context.Canceled) || errors.Is(err, context.DeadlineExceeded) {
			return Ticket{}, err
		}
		return Ticket{}, overload(err)
	}
	tk.slots = d.Upload
	return tk, nil
}

// Commit 分配 storeSeq、写本地并分流到上传。票据在返回后即被消费，
// 未使用的预留会自动归还。
//
// 本地已降级时跳过本地写入、继续上传；暂停投递的批次若本地副本已不可用，
// 会改走上传（可能短暂超出预算）以免丢记录。
func (t *Intake) Commit(tk Ticket, records []*recordv1.Record) error {
	if len(records) == 0 {
		t.Release(tk)
		return nil
	}
	for _, rec := range records {
		if rec == nil {
			t.Release(tk)
			return errors.New("buffer: nil record")
		}
	}
	// StoreOnly 没有上传兜底：本地已降级时直接失败，不能把记录转入回收队列后假装成功。
	if t.storeOnly && t.degraded.Load() {
		t.Release(tk)
		return fmt.Errorf("%w: no local copy in store-only mode", ErrStoreDegraded)
	}

	var immediate, deferred []int
	if !t.storeOnly {
		immediate, deferred = routeRecords(records)
	}
	uploadable := len(immediate) + len(deferred)
	payloads, wantStore := t.encodeStore(records)
	if t.storeOnly && (!wantStore || t.degraded.Load()) {
		// 序列化失败同样会置降级；在发送到本地通道之前拦截。
		t.Release(tk)
		return fmt.Errorf("%w: local store became unavailable", ErrStoreDegraded)
	}

	pausedNow, pausedAt, err := t.commitLocked(tk, records, immediate, deferred, uploadable, payloads, wantStore)
	if err != nil {
		t.Release(tk)
		return err
	}

	t.notifyPause(pausedNow, pausedAt)
	return nil
}

func (t *Intake) commitLocked(
	tk Ticket,
	records []*recordv1.Record,
	immediate, deferred []int,
	uploadable int,
	payloads [][]byte,
	wantStore bool,
) (pausedNow bool, pausedAt int64, err error) {
	t.mu.Lock()
	defer t.mu.Unlock()

	if t.closed {
		return false, 0, ErrClosed
	}
	if wantStore && len(records) > tk.store {
		return false, 0, fmt.Errorf("%w: store %d > reserved %d", ErrOverReserved, len(records), tk.store)
	}
	// 延迟记录只占 pending 条数名额，且必须在 Reserve 预留。
	if len(deferred) > tk.pending {
		return false, 0, fmt.Errorf("%w: deferred %d > reserved %d", ErrOverReserved, len(deferred), tk.pending)
	}
	// 票据自身的暂停标记在 Handover 之后仍然生效。
	paused := t.pauseSeq != 0 || tk.paused
	switch {
	case paused:
		// 暂停批次：立即记录只落本地，延迟记录照常暂存。
	case len(immediate) > tk.upload:
		return false, 0, fmt.Errorf("%w: upload %d > reserved %d", ErrOverReserved, len(immediate), tk.upload)
	case len(immediate) > tk.slots:
		return false, 0, fmt.Errorf("%w: immediate %d > slots %d", ErrOverReserved, len(immediate), tk.slots)
	}
	if !wantStore && tk.store > 0 {
		t.releaseStoreLocked(tk.store)
		tk.store = 0
	}
	t.trimUnconfirmedLocked()

	// 本地通道：预留空间在握，发送不会阻塞。
	seqOf := make([]int64, len(records))
	t.sendStoreLocked(records, payloads, wantStore, seqOf)
	if tk.store > len(records) {
		t.releaseStoreLocked(tk.store - len(records))
	}

	storeOK := wantStore && !t.degraded.Load()
	if !storeOK && !t.skipStore {
		// 本地已不可用：把此前暂停、尚未确认落盘的记录转入回收队列。
		t.collectUnconfirmedLocked()
	}
	t.admit(uploadable)
	switch {
	case paused && storeOK:
		pausedNow = t.pauseLocked(records, immediate, deferred, tk, seqOf)
		pausedAt = t.pauseSeq
		// seq >= pauseSeq 的记录等后续 backfill 扫描时再登记，避免进度追踪器长期持有指针；
		// 之前的记录（或尚未设置 pauseSeq）仍立即通知，避免进度停滞。
		t.notifyStoredLocked(records, seqOf, wantStore, t.pauseSeq)
	case !storeOK && !t.skipStore && !t.storeOnly:
		// 本批没有可靠本地副本：先通知再并入回收队列按序补传，不能越过更早的记录。
		t.notifyStoredLocked(records, seqOf, wantStore, 0)
		t.recoveryUploadLocked(records, immediate, deferred, tk)
	default:
		t.notifyStoredLocked(records, seqOf, wantStore, 0)
		t.uploadLocked(records, immediate, deferred, tk, payloads)
	}
	// 预留的名额已转为 pending 长度，这里核销票据中的延迟名额。
	t.releaseDeferredLocked(tk.pending)
	return pausedNow, pausedAt, nil
}

// notifyPause 输出暂停提示并通知上层；必须在释放锁之后调用。
func (t *Intake) notifyPause(published bool, storeSeq int64) {
	if !published {
		return
	}
	// 站点降级已由探针打印 Warning，这里降为 Debug 避免重复刷屏；本地预算或队列满时保留 Warning。
	if t.isSuspended != nil && t.isSuspended() {
		console.Debug("pausing upload delivery while site health is degraded")
	} else {
		console.Warning("pausing upload delivery; records will stay in the local store")
	}
	if t.onPause != nil {
		t.onPause(storeSeq)
	}
}

// admit 把首次进入上传管线的条数上报给 total_records 记账方。
// 暂停、recovery 与 Close 补投都沿用这次计数，不会重复回调。
func (t *Intake) admit(n int) {
	if n > 0 && t.onAdmit != nil {
		t.onAdmit(int64(n))
	}
}

// routeRecords 按记录类型拆出立即上传与延迟上传（SAVE_POLICY_END）的下标。
func routeRecords(records []*recordv1.Record) (immediate, deferred []int) {
	immediate = make([]int, 0, len(records))
	deferred = make([]int, 0, len(records))
	for i, rec := range records {
		switch {
		case record.IsDeferredSave(rec):
			deferred = append(deferred, i)
		case record.IsImmediateUploadable(rec):
			immediate = append(immediate, i)
		}
	}
	return immediate, deferred
}

// encodeStore 预先序列化落盘 payload；失败则降级并继续上传。
func (t *Intake) encodeStore(records []*recordv1.Record) ([][]byte, bool) {
	if t.skipStore || t.degraded.Load() {
		return nil, false
	}
	payloads := make([][]byte, len(records))
	for i, rec := range records {
		payload, err := proto.Marshal(rec)
		if err != nil {
			t.degrade(fmt.Errorf("marshal record %d for local store: %w", rec.GetNum(), err))
			return nil, false
		}
		payloads[i] = payload
	}
	return payloads, true
}

// sendStoreLocked 把记录写入本地通道并分配 storeSeq；调用方需持有 mu。
func (t *Intake) sendStoreLocked(records []*recordv1.Record, payloads [][]byte, wantStore bool, seqOf []int64) {
	if !wantStore {
		return
	}
	for i := range records {
		t.nextSeq++
		seqOf[i] = t.nextSeq
		t.storeOut <- store.Request{StoreSeq: t.nextSeq, Payload: payloads[i]}
		t.pendingStore--
	}
}

// notifyStoredLocked 回调 OnStored，skipFrom > 0 时跳过 seq >= skipFrom 的记录；调用方需持有 mu。
func (t *Intake) notifyStoredLocked(records []*recordv1.Record, seqOf []int64, wantStore bool, skipFrom int64) {
	if !wantStore || t.onStored == nil {
		return
	}
	for i, rec := range records {
		seq := seqOf[i]
		if skipFrom > 0 && seq >= skipFrom {
			continue
		}
		t.onStored(rec, seq)
	}
}

// uploadLocked 修正立即记录的预算并投入上传通道，延迟记录暂存到 Close；需持有 mu。
// 上传槽位已在 Reserve 预留，发送不会阻塞。payloads 是本批写本地时的序列化结果，
// 长度就是记录尺寸；不写本地时传 nil，改回 record.Size 计算。
func (t *Intake) uploadLocked(
	records []*recordv1.Record,
	immediate, deferred []int,
	tk Ticket,
	payloads [][]byte,
) {
	actual := int64(0)
	for _, i := range immediate {
		if payloads != nil {
			actual += int64(len(payloads[i]))
			continue
		}
		actual += record.Size(records[i])
	}
	t.budget.Adjust(int64(len(immediate)-tk.upload), actual-tk.bytes)
	for _, i := range immediate {
		t.upload <- records[i]
	}
	for _, i := range deferred {
		t.pending = append(t.pending, records[i])
	}
	// 已发出的记录由通道长度计入容量，预留槽位整体归还。
	t.releaseUploadLocked(tk.slots)
}

// CommitUploadOnly 提交只上传、不落盘的记录（崩溃 error_log）。
// 没有本地副本，因此在预算内阻塞等待，失败返回错误由调用方重试。
func (t *Intake) CommitUploadOnly(ctx context.Context, rec *recordv1.Record) error {
	if rec == nil {
		return errors.New("buffer: nil record")
	}
	size := record.Size(rec)
	if err := t.budget.Acquire(ctx, 1, size); err != nil {
		// ErrTooLarge 是确定性错误：重试不会成功，必须原样透传。
		if errors.Is(err, budget.ErrTooLarge) ||
			errors.Is(err, context.Canceled) || errors.Is(err, context.DeadlineExceeded) {
			return err
		}
		return overload(err)
	}
	if err := t.reserveUpload(ctx, 1); err != nil {
		t.budget.Release(1, size)
		if errors.Is(err, context.Canceled) || errors.Is(err, context.DeadlineExceeded) {
			return err
		}
		return overload(err)
	}

	t.mu.Lock()
	defer t.mu.Unlock()
	if t.closed {
		t.budget.Release(1, size)
		t.releaseUploadLocked(1)
		return ErrClosed
	}
	t.admit(1)
	t.upload <- rec
	t.releaseUploadLocked(1)
	return nil
}

// Release 归还一张未被 Commit 消费的票据；可安全用于零值票据。
func (t *Intake) Release(tk Ticket) {
	if tk.store == 0 && tk.upload == 0 && tk.slots == 0 && tk.pending == 0 {
		return
	}
	t.mu.Lock()
	defer t.mu.Unlock()
	t.releaseStoreLocked(tk.store)
	if tk.upload > 0 {
		t.budget.Release(int64(tk.upload), tk.bytes)
	}
	t.releaseUploadLocked(tk.slots)
	t.releaseDeferredLocked(tk.pending)
}

// Close 先补投回收队列与暂存的 SAVE_POLICY_END 记录，再关闭上传通道；可重复调用。
// 调用方应在本方法之前关闭本地 store，并在其失败时先调用 DrainRecovery。
func (t *Intake) Close(ctx context.Context) error {
	t.closeMu.Lock()
	defer t.closeMu.Unlock()

	t.mu.Lock()
	t.closed = true
	if t.degraded.Load() {
		t.collectUnconfirmedLocked()
	} else {
		t.unconfirmed = nil
	}
	pending := t.pending
	t.pending = nil
	recovery := t.recovery
	t.recovery = nil
	t.mu.Unlock()

	if !t.storeOnly {
		for i := range recovery {
			size := record.Size(recovery[i])
			t.budget.Adjust(1, size)
			select {
			case t.upload <- recovery[i]:
			case <-ctx.Done():
				t.budget.Adjust(-1, -size)
				t.restoreRecovery(recovery[i:])
				// 延迟记录尚未开始投递，必须随本次失败一起放回。
				t.restorePending(pending)
				return ctx.Err()
			}
		}
		for i := range pending {
			// 延迟记录在 Reserve 时不占预算，投递前补扣（可短暂超额），由 uploader 归还。
			size := record.Size(pending[i])
			t.budget.Adjust(1, size)
			select {
			case t.upload <- pending[i]:
			case <-ctx.Done():
				t.budget.Adjust(-1, -size)
				t.restorePending(pending[i:])
				return ctx.Err()
			}
		}
	}

	t.closeOnce.Do(func() { close(t.upload) })
	return nil
}

// reserveStore 在有界等待内为 n 条记录预留本地通道空间。
// 容量不足只返回可重试错误；队列满时按 poll 间隔重试。
func (t *Intake) reserveStore(ctx context.Context, n int) error {
	if n > cap(t.storeOut) {
		return fmt.Errorf("%w: batch %d > capacity %d", ErrBatchTooLarge, n, cap(t.storeOut))
	}
	return t.reserveSlots(ctx, n, t.tryReserveStore)
}

// reserveUpload 在有界等待内为 n 条记录预留上传通道槽位。
func (t *Intake) reserveUpload(ctx context.Context, n int) error {
	if n <= 0 {
		return nil
	}
	if n > t.uploadCap {
		return fmt.Errorf("%w: upload batch %d > capacity %d", ErrBatchTooLarge, n, t.uploadCap)
	}
	return t.reserveSlots(ctx, n, t.tryReserveUpload)
}

// reserveSlots 在有界等待内反复尝试占用 n 个槽位。
func (t *Intake) reserveSlots(ctx context.Context, n int, try func(int) bool) error {
	if try(n) {
		return nil
	}
	actx, cancel := context.WithTimeoutCause(ctx, t.wait, errQueueWait)
	defer cancel()
	ticker := time.NewTicker(t.poll)
	defer ticker.Stop()
	for {
		select {
		case <-actx.Done():
			return context.Cause(actx)
		case <-ticker.C:
		}
		if try(n) {
			return nil
		}
	}
}

// tryReserveStore 在空间足够时原子占用 n 个位置。
func (t *Intake) tryReserveStore(n int) bool {
	t.mu.Lock()
	defer t.mu.Unlock()
	if cap(t.storeOut)-len(t.storeOut)-t.pendingStore < n {
		return false
	}
	t.pendingStore += n
	return true
}

// releaseStore 归还本地通道预留；调用方不得持有 mu。
func (t *Intake) releaseStore(n int) {
	if n <= 0 {
		return
	}
	t.mu.Lock()
	defer t.mu.Unlock()
	t.releaseStoreLocked(n)
}

// releaseStoreLocked 归还本地通道预留；调用方需持有 mu。
func (t *Intake) releaseStoreLocked(n int) {
	if n <= 0 {
		return
	}
	if n > t.pendingStore {
		panic("buffer: released more local slots than reserved")
	}
	t.pendingStore -= n
}

// reserveDeferred 预留延迟记录暂存名额；条数上限保证 pending 有界，且不与补投争预算。
func (t *Intake) reserveDeferred(n int) bool {
	if n <= 0 {
		return true
	}
	t.mu.Lock()
	defer t.mu.Unlock()
	if len(t.pending)+t.pendingDeferred+n > t.pendingCap {
		return false
	}
	t.pendingDeferred += n
	return true
}

// releaseDeferred 归还延迟记录暂存名额；调用方不得持有 mu。
func (t *Intake) releaseDeferred(n int) {
	if n <= 0 {
		return
	}
	t.mu.Lock()
	defer t.mu.Unlock()
	t.releaseDeferredLocked(n)
}

// releaseDeferredLocked 归还延迟记录暂存名额；调用方需持有 mu。
func (t *Intake) releaseDeferredLocked(n int) {
	if n <= 0 {
		return
	}
	if n > t.pendingDeferred {
		panic("buffer: released more pending slots than reserved")
	}
	t.pendingDeferred -= n
}

func (t *Intake) tryReserveUpload(n int) bool {
	t.mu.Lock()
	defer t.mu.Unlock()
	return t.tryReserveUploadLocked(n)
}

// tryReserveUploadLocked 在槽位足够时原子占用 n 个位置；调用方需持有 mu。
func (t *Intake) tryReserveUploadLocked(n int) bool {
	if n <= 0 {
		return true
	}
	if t.uploadCap-len(t.upload)-t.pendingUpload < n {
		return false
	}
	t.pendingUpload += n
	return true
}

// releaseUploadLocked 归还上传通道槽位；调用方需持有 mu。
func (t *Intake) releaseUploadLocked(n int) {
	if n <= 0 {
		return
	}
	if n > t.pendingUpload {
		panic("buffer: released more upload slots than reserved")
	}
	t.pendingUpload -= n
}

// restorePending 把未发出的延迟记录放回队头，保持原有顺序。
func (t *Intake) restorePending(items []*recordv1.Record) {
	if len(items) == 0 {
		return
	}
	t.mu.Lock()
	rest := append([]*recordv1.Record(nil), items...)
	t.pending = append(rest, t.pending...)
	t.mu.Unlock()
}

// degrade 置为本地存储降级状态并告警一次，只在真实写入失败时调用。
func (t *Intake) degrade(err error) {
	if t.degraded.CompareAndSwap(false, true) {
		console.Error("local store is unavailable, continuing without a local copy:", err)
	}
}

// overload 包装为可重试的容量耗尽错误，保留底层原因。
func overload(err error) error {
	if err == nil {
		return ErrOverloaded
	}
	return fmt.Errorf("%w: %v", ErrOverloaded, err)
}
