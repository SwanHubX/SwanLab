package metrics

import (
	"errors"
	"fmt"

	"github.com/swanhubx/swanlab/core/internal/pkg/builder"
	columnv1 "github.com/swanhubx/swanlab/core/proto/swanlab/metric/column/v1"
)

// Summary 是云端实验摘要中与指标恢复相关的部分。
// 纯 Go 结构：云端 JSON 的解析由 api 层完成。
type Summary struct {
	// Log 控制台日志摘要，取第一条的 Step 作为 console_epoch
	//（DeliverRunStartResponse 需要还原终端行号）。
	Log []SummaryItem
	// Media 媒体列摘要（key + 已到达的最大 step）。
	Media []SummaryItem
	// Scalar 标量列摘要；系统列（__swanlab__. 前缀）计入 global_system_step。
	Scalar []SummaryItem
	// Histogram 直方图列摘要；直方图恒为用户自定义列，计入 global_step。
	Histogram []SummaryItem
}

// SummaryItem 是单列摘要：该列在云端已记录到的最大 step。
type SummaryItem struct {
	Key  string
	Step int64
}

// ResumeResult 是 NewFromSummary 的恢复结果。
type ResumeResult struct {
	Metrics *RunMetrics
	// ConsoleEpoch 恢复的终端行号（日志摘要为空时为 0）。
	ConsoleEpoch int64
	// GlobalStep 用户侧指标（自定义列 + 媒体列）的最大 step，未恢复时为 -1。
	GlobalStep int64
	// GlobalSystemStep 系统采集侧指标的最大 step，未恢复时为 -1。
	GlobalSystemStep int64
}

// ResumeWatermarks 保存恢复启动前各列已落盘的最高 step 和终端行号。
// 断网期间新写的记录不能证明之前已追平云端。
type ResumeWatermarks struct {
	records int64
	epoch   int64
	columns map[string]columnWatermark
}

type columnWatermark struct {
	kind Kind
	step int64
}

// 摘要中的媒体列只有占位类型，比较指标类别即可。
func checkResumeKind(key string, local, cloud Kind) error {
	if local != cloud {
		return fmt.Errorf("metric %q: %w between cloud and local history", key, ErrTypeMismatch)
	}
	return nil
}

// HasRecovery 表示本次重建需要恢复前一次未完成的云端核验。
func (r *RebuildResult) HasRecovery() bool {
	return r != nil && r.recovery != nil
}

// BeginResume 在接受新记录前保存各列最高 step，并开始跟踪新增记录的最低 step。
// 重启时复用首次断网前的快照，保留重建过程中已发现的待核验记录。
func (r *RebuildResult) BeginResume() ResumeWatermarks {
	if r == nil || r.Metrics == nil {
		return ResumeWatermarks{}
	}
	if r.recovery != nil {
		return *r.recovery
	}
	return r.snapshot()
}

func (r *RebuildResult) snapshot() ResumeWatermarks {
	w := ResumeWatermarks{records: r.Records, epoch: r.Epoch, columns: make(map[string]columnWatermark, r.Metrics.Len())}
	for key, m := range r.Metrics.metrics {
		step := m.minStep
		if !m.steps.IsEmpty() {
			step = max(step, int64(m.steps.Maximum()))
		}
		w.columns[key] = columnWatermark{kind: m.kind, step: step}
		m.pendingMin = MaxStep + 1
	}
	return w
}

// ApplyResume 只在全部列校验通过后抬升云端水位。调用方须持有会话写锁，避免检查后又插入旧 step。
func (w ResumeWatermarks) ApplyResume(current *RunMetrics, cloud *ResumeResult) error {
	if cloud.ConsoleEpoch > w.epoch {
		return fmt.Errorf("cloud console epoch %d exceeds local epoch %d", cloud.ConsoleEpoch, w.epoch)
	}
	for key, m := range cloud.Metrics.metrics {
		local, ok := w.columns[key]
		if !ok {
			return fmt.Errorf("cloud metric %q has no local history", key)
		}
		if err := checkResumeKind(key, local.kind, m.kind); err != nil {
			return err
		}
		if m.minStep > local.step {
			return fmt.Errorf("metric %q: cloud step %d exceeds local step %d", key, m.minStep, local.step)
		}
		// 本地位图可能稀疏。断网期间显式补写的较小 step 也可能落在云端已有历史内。
		if step := current.metrics[key].pendingMin; step <= m.minStep {
			return fmt.Errorf("metric %q: pending step %d overlaps cloud history through step %d", key, step, m.minStep)
		}
	}
	for key, m := range cloud.Metrics.metrics {
		mt := current.metrics[key]
		mt.minStep = max(mt.minStep, m.minStep)
		mt.pendingMin = 0
	}
	return nil
}

// NewFromSummary 依据云端实验摘要恢复指标状态机：
//
//   - 媒体列构建 UNSPECIFIED 占位列，min_step 置为云端已到达的 step；
//   - 标量列按系统/自定义分类构建降级列，分别推进两条 step 水位线；
//   - 直方图列构建 HISTOGRAM 列，min_step 置为云端已到达的 step；
//   - 各列位图从空开始，靠 min_step 水位线拦截历史 step。
//
// 摘要中出现重复 key 视为云端数据异常，返回错误。
func NewFromSummary(s *Summary) (*ResumeResult, error) {
	res := &ResumeResult{Metrics: New(), GlobalStep: -1, GlobalSystemStep: -1}
	return mergeSummary(res, s)
}

// ErrReplayConflict 表示断网期间保存的记录无法安全补传到已有云端历史。
var ErrReplayConflict = errors.New("cannot safely replay unverified local records")

// MergeSummary 把本地 Rebuild 结果与可选云端摘要合并：
//
//   - 本地已定义的列保留原列定义、位图与标量极值；若云端 minStep 更高，仅抬升其水位线；
//   - 仅存在于云端的列补充占位定义并设置 minStep；
//   - ConsoleEpoch、GlobalStep、GlobalSystemStep 取两侧最大值。
func MergeSummary(local *RebuildResult, s *Summary) (*ResumeResult, error) {
	res := &ResumeResult{Metrics: New(), GlobalStep: -1, GlobalSystemStep: -1}
	if local != nil {
		if local.Metrics != nil {
			res.Metrics = local.Metrics
		}
		res.ConsoleEpoch = local.Epoch
		res.GlobalStep = local.GlobalStep
		res.GlobalSystemStep = local.GlobalSystemStep
	}
	if s != nil && local.HasRecovery() && local.recovery.records < local.Records {
		// 正常联网重启也必须先核验上次断网写入的记录。云端不能领先或新增列，
		// 因此检查通过后全局步数和日志行号沿用本地值即可。
		cloud, err := NewFromSummary(s)
		if err != nil {
			return nil, err
		}
		if err := local.recovery.ApplyResume(res.Metrics, cloud); err != nil {
			return nil, fmt.Errorf("%w: %w", ErrReplayConflict, err)
		}
		return res, nil
	}
	return mergeSummary(res, s)
}

func mergeSummary(res *ResumeResult, s *Summary) (*ResumeResult, error) {
	if s == nil {
		return res, nil
	}

	if len(s.Log) > 0 && s.Log[0].Step > res.ConsoleEpoch {
		res.ConsoleEpoch = s.Log[0].Step
	}

	seen := make(map[string]struct{}, len(s.Media)+len(s.Scalar)+len(s.Histogram))
	for _, item := range s.Media {
		if item.Step > res.GlobalStep {
			res.GlobalStep = item.Step
		}
		if err := mergeSummaryItem(res.Metrics, seen, item.Key, item.Step, KindMedia, "media", func() *columnv1.ColumnRecord {
			return builder.BuildResumeColumn(item.Key, true, false)
		}); err != nil {
			return nil, err
		}
	}

	for _, item := range s.Scalar {
		system := builder.IsSystemKey(item.Key)
		if system {
			if item.Step > res.GlobalSystemStep {
				res.GlobalSystemStep = item.Step
			}
		} else if item.Step > res.GlobalStep {
			res.GlobalStep = item.Step
		}
		if err := mergeSummaryItem(res.Metrics, seen, item.Key, item.Step, KindScalar, "scalar", func() *columnv1.ColumnRecord {
			return builder.BuildResumeColumn(item.Key, false, system)
		}); err != nil {
			return nil, err
		}
	}

	for _, item := range s.Histogram {
		if item.Step > res.GlobalStep {
			res.GlobalStep = item.Step
		}
		if err := mergeSummaryItem(res.Metrics, seen, item.Key, item.Step, KindHistogram, "histogram", func() *columnv1.ColumnRecord {
			return builder.BuildHistogramResumeColumn(item.Key)
		}); err != nil {
			return nil, err
		}
	}

	return res, nil
}

func mergeSummaryItem(
	m *RunMetrics,
	seen map[string]struct{},
	key string,
	step int64,
	kind Kind,
	label string,
	buildCol func() *columnv1.ColumnRecord,
) error {
	if step > MaxStep {
		return fmt.Errorf("restore %s metric %q at step %d: %w", label, key, step, ErrStepLimit)
	}
	if _, dup := seen[key]; dup {
		return fmt.Errorf("restore %s metric %q: %w", label, key, ErrColumnExists)
	}
	seen[key] = struct{}{}
	if mt, exists := m.metrics[key]; exists {
		if err := checkResumeKind(key, mt.kind, kind); err != nil {
			return err
		}
		if step > mt.minStep {
			mt.minStep = step
		}
		return nil
	}
	if err := m.Define(key, buildCol(), step, kind); err != nil {
		return fmt.Errorf("restore %s metric %q: %w", label, key, err)
	}
	return nil
}
