package metrics

import (
	"errors"
	"testing"

	columnv1 "github.com/swanhubx/swanlab/core/proto/swanlab/metric/column/v1"
	datav1 "github.com/swanhubx/swanlab/core/proto/swanlab/metric/data/v1"
)

func TestNewFromSummaryNil(t *testing.T) {
	// 无摘要（新实验）：全默认值，等价于 New()
	res, err := NewFromSummary(nil)
	if err != nil {
		t.Fatal(err)
	}
	if res.ConsoleEpoch != 0 || res.GlobalStep != -1 || res.GlobalSystemStep != -1 {
		t.Fatalf("默认值 = (%d, %d, %d), want (0, -1, -1)",
			res.ConsoleEpoch, res.GlobalStep, res.GlobalSystemStep)
	}
	if res.Metrics.Len() != 0 {
		t.Fatal("空状态机应无指标")
	}

	res2, err := NewFromSummary(&Summary{})
	if err != nil {
		t.Fatal(err)
	}
	if res2.GlobalStep != -1 || res2.GlobalSystemStep != -1 || res2.ConsoleEpoch != 0 {
		t.Fatalf("空摘要默认值错误: %+v", res2)
	}
}

func TestNewFromSummaryFull(t *testing.T) {
	s := &Summary{
		Log:   []SummaryItem{{Key: "stdout", Step: 42}},
		Media: []SummaryItem{{Key: "pic", Step: 100}},
		Scalar: []SummaryItem{
			{Key: "loss", Step: 88},
			{Key: "__swanlab__.gpu.util", Step: 66},
			{Key: "acc", Step: 12},
		},
	}
	res, err := NewFromSummary(s)
	if err != nil {
		t.Fatal(err)
	}
	if res.ConsoleEpoch != 42 {
		t.Fatalf("ConsoleEpoch = %d, want 42", res.ConsoleEpoch)
	}
	// 媒体 100 与标量最大 88 竞争 GlobalStep；系统列只推进 GlobalSystemStep
	if res.GlobalStep != 100 {
		t.Fatalf("GlobalStep = %d, want 100", res.GlobalStep)
	}
	if res.GlobalSystemStep != 66 {
		t.Fatalf("GlobalSystemStep = %d, want 66", res.GlobalSystemStep)
	}

	m := res.Metrics
	if m.Len() != 4 {
		t.Fatalf("恢复指标数 = %d, want 4", m.Len())
	}
	// 水位线就位
	for key, want := range map[string]int64{"pic": 100, "loss": 88, "__swanlab__.gpu.util": 66, "acc": 12} {
		got, ok := m.MinStep(key)
		if !ok || got != want {
			t.Fatalf("MinStep(%q) = (%d,%v), want %d", key, got, ok, want)
		}
	}
	// 媒体恢复列是 UNSPECIFIED 占位，任意媒体类型放行
	if col := m.metrics["pic"].column; col.ColumnType != columnv1.ColumnType_COLUMN_TYPE_UNSPECIFIED {
		t.Fatalf("媒体恢复列类型 = %v, want UNSPECIFIED", col.ColumnType)
	}
	if _, err := m.CommitMedia(&datav1.MediaRecord{
		Key: "pic", Step: 101,
		Type: columnv1.ColumnType_COLUMN_TYPE_VIDEO,
	}, nil); err != nil {
		t.Fatalf("占位列收到 VIDEO 媒体应放行: %v", err)
	}
	// 标量恢复列类型 SCALAR；系统列类别 SYSTEM、自定义列类别 CUSTOM
	if col := m.metrics["loss"].column; col.ColumnType != columnv1.ColumnType_COLUMN_TYPE_SCALAR ||
		col.ColumnClass != columnv1.ColumnClass_COLUMN_CLASS_CUSTOM {
		t.Fatalf("自定义标量恢复列 = %+v", col)
	}
	if col := m.metrics["__swanlab__.gpu.util"].column; col.ColumnClass != columnv1.ColumnClass_COLUMN_CLASS_SYSTEM {
		t.Fatalf("系统恢复列类别 = %v", col.ColumnClass)
	}
}

func TestResumeWatermarkRejectsHistory(t *testing.T) {
	// 恢复后：≤ 水位线的 step 全部拒绝，水位线 +1 起接纳；位图从空开始不重建历史
	res, err := NewFromSummary(&Summary{Scalar: []SummaryItem{{Key: "loss", Step: 100}}})
	if err != nil {
		t.Fatal(err)
	}
	m := res.Metrics
	for _, step := range []int64{99, 100} {
		if ok, err := m.CommitScalar(scalarRec("loss", step, 1.0), nil); ok || err != nil {
			t.Fatalf("恢复后 step %d = (%v, %v), want 拒绝", step, ok, err)
		}
	}
	if ok, err := m.CommitScalar(scalarRec("loss", 101, 1.0), nil); !ok || err != nil {
		t.Fatalf("恢复后 step 101 = (%v, %v), want 接纳", ok, err)
	}
	if m.cardinality("loss") != 1 {
		t.Fatalf("恢复位图计数 = %d, want 1（仅新接纳的 step）", m.cardinality("loss"))
	}
	// 预检同样尊重水位线
	if p := m.PrecheckScalar(scalarRec("loss", 100, 1.0)); p.Decision != DecisionSkip || p.Err != nil {
		t.Fatalf("预检 = %+v, want Skip", p)
	}
}

func TestApplyResumeRejectsOverlapWithoutChangingOtherColumns(t *testing.T) {
	local := &RebuildResult{Metrics: New()}
	m := local.Metrics
	if _, err := m.CommitMedia(mediaRec("image", 5), &columnv1.ColumnRecord{ColumnType: columnv1.ColumnType_COLUMN_TYPE_IMAGE}); err != nil {
		t.Fatal(err)
	}
	if _, err := m.CommitHistogram(histogramRec("weights", 8), &columnv1.ColumnRecord{ColumnType: columnv1.ColumnType_COLUMN_TYPE_HISTOGRAM}); err != nil {
		t.Fatal(err)
	}
	initial := local.BeginResume()
	if ok, err := m.CommitMedia(mediaRec("image", 3), nil); !ok || err != nil {
		t.Fatalf("pending image step 3 = (%v, %v)", ok, err)
	}
	if ok, err := m.CommitHistogram(histogramRec("weights", 0), nil); !ok || err != nil {
		t.Fatalf("pending weights step 0 = (%v, %v)", ok, err)
	}
	cloud, err := NewFromSummary(&Summary{
		Media:     []SummaryItem{{Key: "image", Step: 2}},
		Histogram: []SummaryItem{{Key: "weights", Step: 1}},
	})
	if err != nil {
		t.Fatal(err)
	}
	if err := initial.ApplyResume(m, cloud); err == nil {
		t.Fatal("accepted a pending histogram point below the cloud watermark")
	}
	for _, key := range []string{"image", "weights"} {
		if step, _ := m.MinStep(key); step != -1 {
			t.Fatalf("MinStep(%q) after failure = %d, want -1", key, step)
		}
	}
}

func TestNewFromSummaryHistogram(t *testing.T) {
	res, err := NewFromSummary(&Summary{Histogram: []SummaryItem{{Key: "weights", Step: 30}}})
	if err != nil {
		t.Fatal(err)
	}
	// 直方图恒为用户自定义列，与标量共用 GlobalStep
	if res.GlobalStep != 30 {
		t.Fatalf("GlobalStep = %d, want 30", res.GlobalStep)
	}
	if res.Metrics.Len() != 1 {
		t.Fatalf("恢复指标数 = %d, want 1", res.Metrics.Len())
	}
	if step, ok := res.Metrics.MinStep("weights"); !ok || step != 30 {
		t.Fatalf("MinStep(weights) = (%d,%v), want (30,true)", step, ok)
	}
	col := res.Metrics.metrics["weights"].column
	if col.ColumnType != columnv1.ColumnType_COLUMN_TYPE_HISTOGRAM ||
		col.ColumnClass != columnv1.ColumnClass_COLUMN_CLASS_CUSTOM {
		t.Fatalf("直方图恢复列 = %+v", col)
	}
	// 水位线之内的历史 step 拒绝，水位线 +1 起接纳
	if ok, err := res.Metrics.CommitHistogram(histogramRec("weights", 30), nil); ok || err != nil {
		t.Fatalf("恢复后 step 30 = (%v, %v), want 跳过", ok, err)
	}
	if ok, err := res.Metrics.CommitHistogram(histogramRec("weights", 31), nil); !ok || err != nil {
		t.Fatalf("恢复后 step 31 = (%v, %v), want 接纳", ok, err)
	}
}

func TestNewFromSummaryDuplicateKey(t *testing.T) {
	s := &Summary{Scalar: []SummaryItem{{Key: "loss", Step: 1}, {Key: "loss", Step: 2}}}
	if _, err := NewFromSummary(s); err == nil {
		t.Fatal("摘要重复 key 应报错")
	} else if !errors.Is(err, ErrColumnExists) {
		t.Fatalf("err = %v, want wrap ErrColumnExists", err)
	}
	// 媒体列走同一条定义路径，重复同样视为异常摘要
	s = &Summary{Media: []SummaryItem{{Key: "pic", Step: 1}, {Key: "pic", Step: 2}}}
	if _, err := NewFromSummary(s); !errors.Is(err, ErrColumnExists) {
		t.Fatalf("媒体重复 key err = %v, want wrap ErrColumnExists", err)
	}
}

func TestNewFromSummaryNegativeSteps(t *testing.T) {
	// 摘要含负 step（异常数据）：非负 step 可写，负 step 在写位图前拒绝。
	res, err := NewFromSummary(&Summary{Scalar: []SummaryItem{{Key: "loss", Step: -3}}})
	if err != nil {
		t.Fatal(err)
	}
	if ok, err := res.Metrics.CommitScalar(scalarRec("loss", -2, 1.0), nil); ok || !errors.Is(err, ErrStepNegative) {
		t.Fatalf("step -2 = (%v, %v), want ErrStepNegative", ok, err)
	}
	if ok, err := res.Metrics.CommitScalar(scalarRec("loss", -3, 1.0), nil); ok || err != nil {
		t.Fatalf("step == 水位线 = (%v, %v), want Skip", ok, err)
	}
	if ok, err := res.Metrics.CommitScalar(scalarRec("loss", 0, 1.0), nil); !ok || err != nil {
		t.Fatalf("step 0 = (%v, %v), want 接纳", ok, err)
	}
}

func TestMergeSummaryCombinesLocalAndCloud(t *testing.T) {
	localMetrics := New()
	lossCol := &columnv1.ColumnRecord{ColumnKey: "loss", ColumnType: columnv1.ColumnType_COLUMN_TYPE_SCALAR}
	if _, err := localMetrics.CommitScalar(scalarRec("loss", 5, 0.5), lossCol); err != nil {
		t.Fatal(err)
	}
	local := &RebuildResult{
		Metrics:          localMetrics,
		Epoch:            10,
		GlobalStep:       5,
		GlobalSystemStep: 2,
	}

	cloud := &Summary{
		Log: []SummaryItem{{Key: "stdout", Step: 15}},
		Scalar: []SummaryItem{
			{Key: "loss", Step: 8},
			{Key: "__swanlab__.cpu", Step: 4},
		},
		Histogram: []SummaryItem{{Key: "weights", Step: 6}},
	}
	res, err := MergeSummary(local, cloud)
	if err != nil {
		t.Fatalf("MergeSummary: %v", err)
	}
	if res.ConsoleEpoch != 15 || res.GlobalStep != 8 || res.GlobalSystemStep != 4 {
		t.Fatalf("merged = (epoch=%d, step=%d, sys=%d), want (15, 8, 4)",
			res.ConsoleEpoch, res.GlobalStep, res.GlobalSystemStep)
	}
	// loss 保留原定义且水位线被抬升到 8；step=8 跳过、step=9 放行。
	if pre := res.Metrics.PrecheckScalar(scalarRec("loss", 8, 0.2)); pre.NeedsColumn || pre.Decision != DecisionSkip {
		t.Fatalf("precheck step 8 = %+v, want NeedsColumn=false Skip", pre)
	}
	if pre := res.Metrics.PrecheckScalar(scalarRec("loss", 9, 0.1)); pre.NeedsColumn || pre.Decision != DecisionAccept {
		t.Fatalf("precheck step 9 = %+v, want NeedsColumn=false Accept", pre)
	}
	// 仅云端存在的 histogram 列已补齐，且拦截 <=6。
	if pre := res.Metrics.PrecheckHistogram(histogramRec("weights", 6)); pre.NeedsColumn || pre.Decision != DecisionSkip {
		t.Fatalf("precheck weights step 6 = %+v, want Skip", pre)
	}
	if pre := res.Metrics.PrecheckHistogram(histogramRec("weights", 7)); pre.NeedsColumn || pre.Decision != DecisionAccept {
		t.Fatalf("precheck weights step 7 = %+v, want Accept", pre)
	}
}

func TestMergeSummaryChecksKindAndPreservesMediaType(t *testing.T) {
	local := &RebuildResult{Metrics: New()}
	for _, typ := range []columnv1.ColumnType{
		columnv1.ColumnType_COLUMN_TYPE_IMAGE,
		columnv1.ColumnType_COLUMN_TYPE_UNSPECIFIED,
	} {
		key := typ.String()
		col := &columnv1.ColumnRecord{ColumnKey: key, ColumnType: typ}
		if err := local.Metrics.DefineMedia(key, col, 2); err != nil {
			t.Fatal(err)
		}
		items := []SummaryItem{{Key: key, Step: 5}}
		if _, err := MergeSummary(local, &Summary{Histogram: items}); !errors.Is(err, ErrTypeMismatch) {
			t.Fatalf("merging histogram into %v: %v, want ErrTypeMismatch", typ, err)
		}
		if step, _ := local.Metrics.MinStep(key); step != 2 {
			t.Fatalf("conflict advanced %q to %d", key, step)
		}
		if _, err := MergeSummary(local, &Summary{Media: items}); err != nil {
			t.Fatal(err)
		}
		if mt := local.Metrics.metrics[key]; mt.minStep != 5 || mt.column.GetColumnType() != typ {
			t.Fatalf("unexpected merged metric: %+v", mt)
		}
	}
}

func TestMergeSummaryNilCloudPreservesLocal(t *testing.T) {
	localMetrics := New()
	lossCol := &columnv1.ColumnRecord{ColumnKey: "loss", ColumnType: columnv1.ColumnType_COLUMN_TYPE_SCALAR}
	if _, err := localMetrics.CommitScalar(scalarRec("loss", 3, 1.0), lossCol); err != nil {
		t.Fatal(err)
	}
	local := &RebuildResult{
		Metrics:          localMetrics,
		Epoch:            7,
		GlobalStep:       3,
		GlobalSystemStep: -1,
	}
	res, err := MergeSummary(local, nil)
	if err != nil {
		t.Fatalf("MergeSummary(nil cloud): %v", err)
	}
	if res.Metrics != localMetrics || res.ConsoleEpoch != 7 || res.GlobalStep != 3 || res.GlobalSystemStep != -1 {
		t.Fatalf("res = %+v, want preserved local", res)
	}
}

func TestAllowReplayResetsMinStepAndKeepsBitmap(t *testing.T) {
	res, err := NewFromSummary(&Summary{
		Scalar:    []SummaryItem{{Key: "loss", Step: 5}},
		Media:     []SummaryItem{{Key: "img", Step: 4}},
		Histogram: []SummaryItem{{Key: "weights", Step: 6}},
	})
	if err != nil {
		t.Fatal(err)
	}
	if pre := res.Metrics.PrecheckScalar(scalarRec("loss", 3, 0.5)); pre.Decision != DecisionSkip {
		t.Fatalf("before AllowReplay step 3 = %+v, want Skip", pre)
	}

	res.Metrics.AllowReplay()

	for _, key := range []string{"loss", "img", "weights"} {
		if ms, ok := res.Metrics.MinStep(key); !ok || ms != -1 {
			t.Fatalf("MinStep(%q) = (%d, %v), want (-1, true)", key, ms, ok)
		}
	}
	if ok, err := res.Metrics.CommitScalar(scalarRec("loss", 3, 0.5), nil); !ok || err != nil {
		t.Fatalf("after AllowReplay step 3 = (%v, %v), want accept", ok, err)
	}
	// 同一次回放内重复 step 仍由位图拦截。
	if ok, err := res.Metrics.CommitScalar(scalarRec("loss", 3, 0.4), nil); ok || err != nil {
		t.Fatalf("duplicate step 3 = (%v, %v), want skip", ok, err)
	}
	if ok, err := res.Metrics.CommitMedia(mediaRec("img", 2), nil); !ok || err != nil {
		t.Fatalf("after AllowReplay media step 2 = (%v, %v), want accept", ok, err)
	}
	if ok, err := res.Metrics.CommitHistogram(histogramRec("weights", 1), nil); !ok || err != nil {
		t.Fatalf("after AllowReplay histogram step 1 = (%v, %v), want accept", ok, err)
	}
	if ok, err := res.Metrics.CommitScalar(scalarRec("loss", -1, 0.1), nil); ok || err != nil {
		t.Fatalf("step -1 after AllowReplay = (%v, %v), want skip (false, nil)", ok, err)
	}

	var nilMetrics *RunMetrics
	nilMetrics.AllowReplay()
}
