package manager

import (
	"context"
	"encoding/json"
	"errors"
	"net/http"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"sync/atomic"
	"testing"
	"time"

	"google.golang.org/protobuf/proto"
	"google.golang.org/protobuf/types/known/timestamppb"

	"github.com/swanhubx/swanlab/core/internal/api"
	"github.com/swanhubx/swanlab/core/internal/client"
	"github.com/swanhubx/swanlab/core/internal/clienttest"
	"github.com/swanhubx/swanlab/core/internal/config"
	"github.com/swanhubx/swanlab/core/internal/metrics"
	"github.com/swanhubx/swanlab/core/internal/pkg/record"
	"github.com/swanhubx/swanlab/core/internal/runctx"
	"github.com/swanhubx/swanlab/core/internal/store"
	columnv1 "github.com/swanhubx/swanlab/core/proto/swanlab/metric/column/v1"
	datav1 "github.com/swanhubx/swanlab/core/proto/swanlab/metric/data/v1"
	operationv1 "github.com/swanhubx/swanlab/core/proto/swanlab/operation/v1"
	recordv1 "github.com/swanhubx/swanlab/core/proto/swanlab/record/v1"
	runv1 "github.com/swanhubx/swanlab/core/proto/swanlab/run/v1"
)

func seedLocalRunFile(t *testing.T, cfg config.Settings, name, color string, scalars int, checkpointSeq int64) {
	t.Helper()
	if err := os.MkdirAll(cfg.RunDir, 0o755); err != nil {
		t.Fatalf("mkdir run_dir: %v", err)
	}
	runFile := runFilePath(t, cfg)
	w, err := store.Create(runFile)
	if err != nil {
		t.Fatalf("store.Create: %v", err)
	}
	writeRec := func(rec *recordv1.Record) int64 {
		payload, marshalErr := proto.Marshal(rec)
		if marshalErr != nil {
			t.Fatalf("marshal record: %v", marshalErr)
		}
		if writeErr := w.Write(payload); writeErr != nil {
			t.Fatalf("store.Write: %v", writeErr)
		}
		return w.Offset()
	}
	startRec := &recordv1.Record{
		Num: record.NumStart,
		RecordType: &recordv1.Record_Start{Start: &runv1.StartRecord{
			Id:      cfg.RunID,
			Project: "demo",
			Name:    name,
			Color:   color,
		}},
	}
	var seq int64 = 1
	off := writeRec(startRec)
	var cpOff int64
	if checkpointSeq == seq {
		cpOff = off
	}

	for i := 1; i <= scalars; i++ {
		rec := &recordv1.Record{
			Num: int64(i),
			RecordType: &recordv1.Record_Scalar{Scalar: &datav1.ScalarRecord{
				Key:       "loss",
				Step:      int64(i),
				Type:      columnv1.ColumnType_COLUMN_TYPE_SCALAR,
				Value:     &datav1.ScalarValue{Number: float64(i)},
				Timestamp: timestamppb.New(time.Unix(1_700_000_000, 0)),
			}},
		}
		seq++
		off = writeRec(rec)
		if seq == checkpointSeq {
			cpOff = off
		}
	}
	if err := w.Close(); err != nil {
		t.Fatalf("store.Close: %v", err)
	}
	if checkpointSeq > 0 {
		if cpOff == 0 {
			t.Fatalf("checkpointSeq %d not reached (wrote %d records)", checkpointSeq, seq)
		}
		if err := store.WriteCheckpoint(runFile+".checkpoint.json", store.Checkpoint{
			Version:  store.CheckpointVersion,
			RunID:    cfg.RunID,
			StoreSeq: checkpointSeq,
			Offset:   cpOff,
		}); err != nil {
			t.Fatalf("WriteCheckpoint: %v", err)
		}
	}
}

func TestDeliverRunStartRecoverOnlineNewExperiment(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	var backendUp atomic.Bool
	cloud.ServeRun(clienttest.RunSpec{
		ExpID:    "exp-recover",
		Slug:     "run-recover-slug",
		ServerUp: &backendUp,
	})
	uploaded := serveMetricsUploadOK(cloud)

	var createBody atomic.Value
	cloud.Handle(http.MethodPost, "/api/project/alice/demo/experiment", func(w http.ResponseWriter, r *http.Request) {
		var body map[string]any
		_ = json.NewDecoder(r.Body).Decode(&body)
		createBody.Store(body)
		clienttest.WriteJSON(w, http.StatusCreated, map[string]any{
			"cuid": "exp-recover",
			"slug": "run-recover-slug",
			"name": body["name"],
		})
	})

	mgr := newInstantTestManager()
	cfg := startSettings(t, cloud)
	cfg.RecoverOnline = true
	cfg.HealthProbeInterval = 0.005
	cfg.HealthProbeTimeout = 0.2
	cfg.HealthDegradeThreshold = 1
	cfg.HealthRecoverThreshold = 1

	startRec := &runv1.StartRecord{
		Id:      cfg.RunID,
		Project: "demo",
		Name:    "fixed-name",
		Color:   "#112233",
		Resume:  runv1.ResumeMode_RESUME_MODE_NEVER,
	}
	res, err := mgr.DeliverRunStart(context.Background(), cfg, startRec)
	if err != nil {
		t.Fatalf("DeliverRunStart: %v", err)
	}
	t.Cleanup(func() { closeStartedSession(t, mgr, res.SessionID) })

	if res.Path != "" || !res.NewExperiment || res.Name != "fixed-name" {
		t.Fatalf("StartResult = %+v, want empty path, NewExperiment=true, Name=fixed-name", res)
	}
	stats, err := mgr.Stats(res.SessionID)
	if err != nil {
		t.Fatalf("Stats: %v", err)
	}
	if stats.GetCloud().GetState() != operationv1.CloudState_CLOUD_STATE_PENDING {
		t.Fatalf("initial cloud state = %v, want PENDING", stats.GetCloud().GetState())
	}

	// 云端实验创建前连续写入两条标量，应只写本地而不发往云端。
	for step := int64(1); step <= 2; step++ {
		if upsertErr := mgr.UpsertScalars(context.Background(), res.SessionID, []*datav1.ScalarRecord{
			{
				Key:       "loss",
				Step:      step,
				Type:      columnv1.ColumnType_COLUMN_TYPE_SCALAR,
				Value:     &datav1.ScalarValue{Number: float64(step) * 0.1},
				Timestamp: timestamppb.New(time.Unix(1_700_000_000, 0)),
			},
		}); upsertErr != nil {
			t.Fatalf("UpsertScalars: %v", upsertErr)
		}
	}
	if cloud.CountFor(http.MethodPost, "/api/house/metrics") != 0 {
		t.Fatal("records must not be uploaded before cloud attach completes")
	}

	// 后端恢复后自动创建实验并上传全部历史记录。
	backendUp.Store(true)
	s, err := mgr.session(res.SessionID)
	if err != nil {
		t.Fatalf("session: %v", err)
	}
	waitAttachDone(t, s)

	timer := time.NewTimer(5 * time.Second)
	defer timer.Stop()
	select {
	case <-uploaded:
	case <-timer.C:
		t.Fatal("timed out waiting for scalar upload after backend recovery")
	}

	if got := cloud.CountFor(http.MethodPost, "/api/project/alice/demo/experiment"); got != 1 {
		t.Fatalf("experiment create count = %d, want 1", got)
	}
	body, ok := createBody.Load().(map[string]any)
	colors, _ := body["colors"].([]any)
	if !ok || body["name"] != "fixed-name" || body["cuid"] != cfg.RunID ||
		len(colors) != 2 || colors[0] != "#112233" || colors[1] != "#112233" {
		t.Fatalf("create payload = %#v, want fixed cuid/name/colors", createBody.Load())
	}
	statsAfter, err := mgr.Stats(res.SessionID)
	if err != nil {
		t.Fatalf("Stats after attach: %v", err)
	}
	if statsAfter.GetCloud().GetState() != operationv1.CloudState_CLOUD_STATE_ATTACHED ||
		statsAfter.GetCloud().GetPath() != "/alice/demo/run-recover-slug" {
		t.Fatalf("cloud stats after attach = %+v", statsAfter.GetCloud())
	}
}

func TestDeliverRunStartRecoverOnlineWithExistingLocalRun(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	var backendUp atomic.Bool
	cloud.ServeRun(clienttest.RunSpec{
		ExpID:     "exp-existing",
		Slug:      "slug-existing",
		ExpStatus: http.StatusOK,
		CreatedAt: "2026-01-02T00:00:00.000Z",
		ServerUp:  &backendUp,
	})
	cloud.ServeSummary("", "exp-existing", map[string]any{"scalar": []api.ColumnStep{{Key: "loss", Step: 1}}})
	uploaded := serveMetricsUploadOK(cloud)

	mgr := newInstantTestManager()
	cfg := startSettings(t, cloud)
	cfg.RecoverOnline = true
	cfg.HealthProbeInterval = 0.005
	cfg.HealthProbeTimeout = 0.2
	cfg.HealthDegradeThreshold = 1
	cfg.HealthRecoverThreshold = 1

	// 本地已有 Start + 3 条标量，checkpoint 落在第 2 条记录（seq=2），还有 2 条待上传。
	seedLocalRunFile(t, cfg, "local-name", "#654321", 3, 2)

	res, err := mgr.DeliverRunStart(context.Background(), cfg, &runv1.StartRecord{
		Id:      cfg.RunID,
		Project: "demo",
		Resume:  runv1.ResumeMode_RESUME_MODE_ALLOW,
	})
	if err != nil {
		t.Fatalf("DeliverRunStart: %v", err)
	}
	t.Cleanup(func() { closeStartedSession(t, mgr, res.SessionID) })

	if res.NewExperiment {
		t.Fatal("NewExperiment = true, want false when reusing existing local run")
	}
	if res.Run.GetName() != "local-name" || res.Run.GetColor() != "#654321" {
		t.Fatalf("StartRecord lost local identity: name=%q color=%q", res.Run.GetName(), res.Run.GetColor())
	}
	stats, err := mgr.Stats(res.SessionID)
	if err != nil {
		t.Fatalf("Stats: %v", err)
	}
	if stats.GetTotalRecords() != 2 {
		t.Fatalf("TotalRecords = %d, want 2 unconfirmed records from checkpoint", stats.GetTotalRecords())
	}

	backendUp.Store(true)
	s, err := mgr.session(res.SessionID)
	if err != nil {
		t.Fatalf("session: %v", err)
	}
	waitAttachDone(t, s)

	timer := time.NewTimer(5 * time.Second)
	defer timer.Stop()
	select {
	case <-uploaded:
	case <-timer.C:
		t.Fatal("timed out waiting for checkpointed replay after attach")
	}

	// 后台接入已有实验前必须先确认云端没有领先于本地记录。
	if summaryCalls := cloud.CountFor(http.MethodGet, "/api/house/metrics/summaries/proj-1/exp-existing"); summaryCalls != 1 {
		t.Fatalf("ExperimentSummary called %d times, want 1", summaryCalls)
	}
	// 确认只上传 checkpoint 之后的记录（step 2 与 step 3，不重复上传 step 1）。
	waitManagerCond(t, "uploaded count reaches 2", func() bool {
		return s.tracker.Snapshot().GetUploadedRecords() == 2
	})
}

func TestStartInvalidCloudSummaryIsProtocolError(t *testing.T) {
	for _, tc := range []struct {
		name    string
		summary map[string]any
		want    error
	}{
		{"duplicate", map[string]any{
			"scalar": []api.ColumnStep{{Key: "loss", Step: 1}},
			"media":  []api.ColumnStep{{Key: "loss", Step: 2}},
		}, metrics.ErrColumnExists},
		{"empty key", map[string]any{"scalar": []api.ColumnStep{{Step: 3}}}, metrics.ErrEmptyKey},
		{"too large", map[string]any{"histogram": []api.ColumnStep{{Key: "x", Step: metrics.MaxStep + 1}}}, metrics.ErrStepLimit},
	} {
		t.Run(tc.name, func(t *testing.T) {
			cloud := clienttest.NewCloud(t)
			cloud.ServeRun(clienttest.RunSpec{ExpStatus: http.StatusOK, CreatedAt: "2026-01-02T00:00:00Z"})
			cloud.ServeSummary("", "", tc.summary)
			cfg := startSettings(t, cloud)
			mgr := newInstantTestManager()
			_, err := mgr.DeliverRunStart(context.Background(), cfg, &runv1.StartRecord{
				Id: cfg.RunID, Project: "demo", Resume: runv1.ResumeMode_RESUME_MODE_ALLOW,
			})
			if !client.IsInvalidResponse(err) || !errors.Is(err, tc.want) {
				t.Fatalf("start error = %v, want ErrInvalidResponse wrapping %v", err, tc.want)
			}
		})
	}
}

func TestResumeWorkspaceIdentity(t *testing.T) {
	for _, tc := range []struct {
		name      string
		requested string
		owner     string
		offline   bool
	}{
		{name: "inherit when reconnecting", owner: "team"},
		{name: "inherit offline", offline: true},
		{name: "explicit conflict", requested: "other"},
		{name: "explicit conflict offline", requested: "other", offline: true},
		{name: "resolved owner conflict", owner: "other"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			cloud := clienttest.NewCloud(t)
			var up atomic.Bool
			cloud.ServeRun(clienttest.RunSpec{Owner: "team", GroupOwner: tc.owner, ServerUp: &up})
			cfg := fastRecoverSettings(t, cloud, "run-1", filepath.Join(t.TempDir(), "run"))
			if tc.offline {
				cfg.Mode, cfg.RecoverOnline = config.ModeOffline, false
			}
			writeTestRecords(t, runFilePath(t, cfg), makeStartRecord(cfg.RunID, "team", "demo"))
			req := &runv1.StartRecord{
				Id: cfg.RunID, Project: "demo", Workspace: tc.requested, Resume: runv1.ResumeMode_RESUME_MODE_ALLOW,
			}
			mgr := newInstantTestManager()
			res, err := mgr.DeliverRunStart(context.Background(), cfg, req)
			if tc.requested == "other" {
				if !errors.Is(err, ErrInvalidStartRecord) {
					t.Fatalf("explicit workspace conflict: %v, want ErrInvalidStartRecord", err)
				}
				return
			}
			if err != nil {
				t.Fatal(err)
			}
			t.Cleanup(func() { closeStartedSession(t, mgr, res.SessionID) })
			if res.Run.GetWorkspace() != "team" || req.GetWorkspace() != "" {
				t.Fatalf("workspace: result=%q request=%q", res.Run.GetWorkspace(), req.GetWorkspace())
			}
			if tc.offline {
				return
			}
			s, err := mgr.session(res.SessionID)
			if err != nil {
				t.Fatal(err)
			}
			up.Store(true)
			waitAttachDone(t, s)
			state, path, failure := s.cloudStatus()
			if tc.owner == "other" {
				if state != operationv1.CloudState_CLOUD_STATE_FAILED || path != "" || failure == nil ||
					!strings.Contains(failure.Error(), "existing workspace") {
					t.Fatalf("unexpected cloud status: (%v, %q, %v)", state, path, failure)
				}
				if cloud.CountFor(http.MethodPost, "/api/project/other/demo/experiment") != 0 || s.uploader() != nil {
					t.Fatal("must reject another workspace before creating or uploading an experiment")
				}
				return
			}
			if state != operationv1.CloudState_CLOUD_STATE_ATTACHED || path != "/team/demo/run-1" || failure != nil {
				t.Fatalf("expected attach to team: (%v, %q, %v)", state, path, failure)
			}
		})
	}
}

func TestOnlineResumeRejectsMetricKindMismatch(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	cloud.ServeRun(clienttest.RunSpec{ExpStatus: http.StatusOK, CreatedAt: "2026-01-02T00:00:00Z"})
	cloud.ServeSummary("", "", map[string]any{"media": []api.ColumnStep{{Key: "loss", Step: 1}}})
	cfg := startSettings(t, cloud)
	seedLocalRunFile(t, cfg, "local", "#abcdef", 3, 0)
	mgr := newInstantTestManager()
	_, err := mgr.DeliverRunStart(context.Background(), cfg, &runv1.StartRecord{
		Id: cfg.RunID, Project: "demo", Resume: runv1.ResumeMode_RESUME_MODE_ALLOW,
	})
	if !client.IsInvalidResponse(err) || !errors.Is(err, metrics.ErrTypeMismatch) {
		t.Fatalf("expected invalid summary with metric kind mismatch, got %v", err)
	}
	if cloud.CountFor(http.MethodPost, "/api/house/metrics") != 0 {
		t.Fatal("incompatible local history was uploaded")
	}
}

func TestRecoverOnlineRejectsUnsafeHistoryBeforeUpload(t *testing.T) {
	for _, tc := range []struct {
		name    string
		summary map[string]any
		want    string
	}{
		{"ahead", map[string]any{"scalar": []api.ColumnStep{{Key: "loss", Step: 4}}}, "cloud step 4 exceeds local step 3"},
		{"unknown", map[string]any{"scalar": []api.ColumnStep{{Key: "accuracy", Step: 1}}}, "no local history"},
		{"conflict", map[string]any{"media": []api.ColumnStep{{Key: "loss", Step: 1}}}, "metric type mismatch"},
		{"console", map[string]any{"log": []api.ColumnStep{{Step: 1}}}, "cloud console epoch"},
		{"duplicate", map[string]any{"scalar": []api.ColumnStep{{Key: "loss", Step: 1}, {Key: "loss", Step: 2}}}, "invalid experiment summary"},
		{"error envelope", map[string]any{"code": "server_error", "message": "summary unavailable"}, "got error response"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			cloud := clienttest.NewCloud(t)
			var up atomic.Bool
			cloud.ServeRun(clienttest.RunSpec{ExpStatus: http.StatusOK, CreatedAt: "2026-01-02T00:00:00Z", ServerUp: &up})
			cloud.ServeSummary("", "", tc.summary)
			mgr := newInstantTestManager()
			cfg := fastRecoverSettings(t, cloud, "run-1", filepath.Join(t.TempDir(), "run"))
			seedLocalRunFile(t, cfg, "local", "#abcdef", 3, 0)
			ctx := context.Background()
			res, err := mgr.DeliverRunStart(ctx, cfg, &runv1.StartRecord{
				Id: cfg.RunID, Project: "demo", Resume: runv1.ResumeMode_RESUME_MODE_ALLOW,
			})
			if err != nil {
				t.Fatal(err)
			}
			t.Cleanup(func() { closeStartedSession(t, mgr, res.SessionID) })
			s, err := mgr.session(res.SessionID)
			if err != nil {
				t.Fatal(err)
			}
			// 断网期间写入的新 step 不得被当作恢复前已有的历史。
			if err := mgr.UpsertScalars(ctx, res.SessionID, []*datav1.ScalarRecord{scalarAtStep("loss", 5, 0.2)}); err != nil {
				t.Fatal(err)
			}
			up.Store(true)
			waitAttachDone(t, s)
			state, path, failure := s.cloudStatus()
			if state != operationv1.CloudState_CLOUD_STATE_FAILED || path != "" || failure == nil ||
				!strings.Contains(failure.Error(), tc.want) || !strings.Contains(failure.Error(), "swanlab sync") {
				t.Fatalf("cloud status = (%v, %q, %v), want FAILED with %q and sync guidance", state, path, failure, tc.want)
			}
			if got := cloud.CountFor(http.MethodGet, "/api/house/metrics/summaries/proj-1/exp-1"); got != 1 {
				t.Fatalf("summary requests = %d, want one permanent rejection", got)
			}
			if s.uploader() != nil || cloud.CountFor(http.MethodPost, "/api/house/metrics") != 0 {
				t.Fatal("unsafe recovery must not start uploads")
			}
			if err := mgr.UpsertScalars(ctx, res.SessionID, []*datav1.ScalarRecord{scalarAtStep("loss", 6, 0.1)}); err != nil {
				t.Fatalf("local recording after attach failure: %v", err)
			}
		})
	}
}

func TestRecoverOnlineDetectsOverlapAcrossRestarts(t *testing.T) {
	for _, tc := range []struct {
		name       string
		sparse     bool
		crashEarly bool
		ahead      bool
	}{
		{name: "overlap"},
		{name: "cloud ahead without overlapping steps", ahead: true},
		{name: "crash before checking cloud ahead", ahead: true, crashEarly: true},
		{name: "sparse history", sparse: true},
		{name: "crash before cloud check", crashEarly: true},
	} {
		t.Run(tc.name, func(t *testing.T) {
			cloud, uploaded := setupResumeCloud(t)
			var up atomic.Bool
			cloud.ServeHealth(&up, nil, http.StatusBadGateway)
			cloud.ServeExperiment(clienttest.ExperimentSpec{Status: http.StatusOK, CreatedAt: "2026-01-02T00:00:00Z"})
			cloudStep := int64(2)
			if tc.ahead {
				cloudStep = 4
			}
			cloud.ServeSummary("", "", map[string]any{"scalar": []api.ColumnStep{{Key: "loss", Step: cloudStep}}})
			cfg := fastRecoverSettings(t, cloud, "run-1", filepath.Join(t.TempDir(), "run"))
			path := runFilePath(t, cfg)
			want := []int64{2, 6}
			if tc.ahead {
				seedLocalRunFile(t, cfg, "local", "#abcdef", 3, 4)
				want = []int64{5, 6}
			} else if tc.sparse {
				writeTestRecords(t, path, makeStartRecord(cfg.RunID, "", "demo"), makeScalarRecord(1, "loss", 5, 0.5))
				want = []int64{2, 5, 6}
			} else {
				seedLocalRunFile(t, cfg, "local", "#abcdef", 1, 2)
			}
			req := &runv1.StartRecord{Id: cfg.RunID, Project: "demo", Resume: runv1.ResumeMode_RESUME_MODE_ALLOW}
			ctx := context.Background()
			// 两次启动之间只执行 Shutdown，模拟进程被中断且没有写入 FinishRecord。
			for attempt := range 2 {
				mgr := newInstantTestManager()
				cfg.RecoverOnline = true
				up.Store(false)
				res, err := mgr.DeliverRunStart(ctx, cfg, req)
				if err != nil {
					t.Fatal(err)
				}
				s, err := mgr.session(res.SessionID)
				if err != nil {
					t.Fatal(err)
				}
				if attempt == 0 {
					upsertScalars(t, mgr, res.SessionID, scalarInput(6, 0.6), scalarInput(want[0], 0.2))
				}
				if attempt != 0 || !tc.crashEarly {
					up.Store(true)
					waitAttachDone(t, s)
					state, _, failure := s.cloudStatus()
					if state != operationv1.CloudState_CLOUD_STATE_FAILED || failure == nil || s.uploader() != nil {
						t.Fatalf("attempt %d: state=%v failure=%v, want blocked replay", attempt, state, failure)
					}
				}
				if err := mgr.Shutdown(ctx); err != nil {
					t.Fatal(err)
				}
				// 网络正常时直接启动也不能将上一次拒绝的点视作已确认历史。
				up.Store(true)
				cfg.RecoverOnline = false
				direct := newInstantTestManager()
				if _, err := direct.DeliverRunStart(ctx, cfg, req); !errors.Is(err, metrics.ErrReplayConflict) {
					_ = direct.Shutdown(ctx)
					t.Fatalf("direct restart after attempt %d: got %v, want replay conflict", attempt, err)
				}
				if got := cloud.CountFor(http.MethodPost, "/api/house/metrics"); got != 0 {
					t.Fatalf("conflict uploaded %d batches", got)
				}
			}
			// 云端历史更正后，应允许原目录继续使用，只补传真正未确认的记录。
			cloud.ServeSummary("", "", map[string]any{"scalar": []api.ColumnStep{{Key: "loss", Step: 1}}})
			mgr := newInstantTestManager()
			res, err := mgr.DeliverRunStart(ctx, cfg, req)
			if err != nil {
				t.Fatal(err)
			}
			t.Cleanup(func() { closeStartedSession(t, mgr, res.SessionID) })
			waitForScalarCount(t, uploaded, len(want))
			uploaded.mu.Lock()
			got := slices.Clone(uploaded.scalarSteps)
			uploaded.mu.Unlock()
			slices.Sort(got)
			if !slices.Equal(got, want) {
				t.Fatalf("safe replay = %v, want %v", got, want)
			}
		})
	}
}

func TestRecoverOnlineSparseLocalSteps(t *testing.T) {
	for _, tc := range []struct {
		name      string
		pending   int64
		wantSteps []int64
	}{
		{"overlap", 2, []int64{5, 6, 2, 1, 4}},
		{"safe", 3, []int64{5, 6, 3, 4}},
	} {
		t.Run(tc.name, func(t *testing.T) {
			cloud := clienttest.NewCloud(t)
			var up atomic.Bool
			cloud.ServeRun(clienttest.RunSpec{ExpStatus: http.StatusOK, CreatedAt: "2026-01-02T00:00:00Z", ServerUp: &up})
			cloud.ServeSummary("", "", map[string]any{"scalar": []api.ColumnStep{{Key: "loss", Step: 2}}})
			serveMetricsUploadOK(cloud)
			mgr := newInstantTestManager()
			cfg := fastRecoverSettings(t, cloud, "run-1", filepath.Join(t.TempDir(), "run"))
			path := runFilePath(t, cfg)
			writeTestRecords(t, path, makeStartRecord(cfg.RunID, "", "demo"), makeScalarRecord(1, "loss", 5, 0.5))
			ctx := context.Background()
			res, err := mgr.DeliverRunStart(ctx, cfg, &runv1.StartRecord{
				Id: cfg.RunID, Project: "demo", Resume: runv1.ResumeMode_RESUME_MODE_ALLOW,
			})
			if err != nil {
				t.Fatal(err)
			}
			t.Cleanup(func() { closeStartedSession(t, mgr, res.SessionID) })
			s, err := mgr.session(res.SessionID)
			if err != nil {
				t.Fatal(err)
			}
			upsertScalars(t, mgr, res.SessionID, scalarInput(6, 0.6), scalarInput(tc.pending, 0.3))
			up.Store(true)
			waitAttachDone(t, s)
			state, _, failure := s.cloudStatus()
			if tc.pending == 2 {
				if state != operationv1.CloudState_CLOUD_STATE_FAILED || failure == nil || !strings.Contains(failure.Error(), "pending step 2") {
					t.Fatalf("cloud state = %v, error = %v, want rejection of overlapping step", state, failure)
				}
				if s.uploader() != nil || cloud.CountFor(http.MethodPost, "/api/house/metrics") != 0 {
					t.Fatal("overlapping records must remain local")
				}
			} else if state != operationv1.CloudState_CLOUD_STATE_ATTACHED {
				t.Fatalf("cloud state = %v, error = %v, want attached", state, failure)
			}
			// 接入后跳过云端水位内的 1，但仍允许补写 4；接入失败时两条都应保留在本地。
			upsertScalars(t, mgr, res.SessionID, scalarInput(1, 0.1), scalarInput(4, 0.4))
			if err := mgr.Shutdown(ctx); err != nil {
				t.Fatal(err)
			}
			var got []int64
			for _, rec := range readStore(t, path) {
				if sc := rec.GetScalar(); sc != nil {
					got = append(got, sc.GetStep())
				}
			}
			if !slices.Equal(got, tc.wantSteps) {
				t.Fatalf("stored steps = %v, want %v", got, tc.wantSteps)
			}
		})
	}
}

func TestDeliverRunStartRecoverOnlineRejectsResumeWithoutLocalFile(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	mgr := newInstantTestManager()

	for _, mode := range []runv1.ResumeMode{runv1.ResumeMode_RESUME_MODE_ALLOW, runv1.ResumeMode_RESUME_MODE_MUST} {
		cfg := startSettings(t, cloud)
		cfg.RecoverOnline = true
		_, err := mgr.DeliverRunStart(context.Background(), cfg, &runv1.StartRecord{
			Id:      cfg.RunID,
			Project: "demo",
			Resume:  mode,
		})
		if !errors.Is(err, ErrInvalidStartRecord) {
			t.Fatalf("mode %v got err=%v, want ErrInvalidStartRecord", mode, err)
		}
	}
}

func TestDeliverRunStartRecoverOnlineStoreDegradedDisablesSuspension(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	mgr := newInstantTestManager()
	s, _, cleanup := newDirectAttachSession(t, mgr, cloud, true, false)
	defer cleanup()

	if !s.shouldSuspendUploads() {
		t.Fatal("unattached online session with healthy local store should suspend uploads")
	}
	s.storeDegraded.Store(true)
	if s.shouldSuspendUploads() {
		t.Fatal("store degraded must disable upload suspension even before cloud attach")
	}
}

func TestDeliverRecoverStartInstallFailureDoesNotStartAttach(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	cloud.ServeHealth(nil, nil, 0)

	var authCalls, projectCalls, experimentCalls atomic.Int32
	cloud.Handle(http.MethodGet, "/api/auth/verify", func(w http.ResponseWriter, _ *http.Request) {
		authCalls.Add(1)
		clienttest.WriteJSON(w, http.StatusOK, map[string]any{"uid": 1, "username": "alice"})
	})
	cloud.Handle(http.MethodGet, "/api/project/alice/demo", func(w http.ResponseWriter, _ *http.Request) {
		projectCalls.Add(1)
		clienttest.WriteJSON(w, http.StatusOK, map[string]any{
			"cuid": "proj-1", "name": "demo", "path": "/@alice/demo", "version": 1,
			"group": map[string]any{"username": "alice"},
		})
	})
	cloud.Handle(http.MethodPost, "/api/project/alice/demo/experiment", func(w http.ResponseWriter, _ *http.Request) {
		experimentCalls.Add(1)
		clienttest.WriteJSON(w, http.StatusCreated, map[string]any{"cuid": "exp-1", "slug": "exp-1", "name": "exp"})
	})

	mgr := newInstantTestManager()
	// 占满注册表，让 install 在装配完成后失败；此时 startAttach 不能已经发出云端请求。
	for range maxSessions {
		if _, err := mgr.install(newSession(sessionOptions{})); err != nil {
			t.Fatalf("fill registry: %v", err)
		}
	}

	cfg := fastRecoverSettings(t, cloud, "run-full", filepath.Join(t.TempDir(), "run"))
	run, err := runctx.New(cfg)
	if err != nil {
		t.Fatalf("runctx.New: %v", err)
	}
	_, err = mgr.deliverRecoverStart(context.Background(), cfg, &runv1.StartRecord{
		Id:      cfg.RunID,
		Project: "demo",
		Name:    "full",
		Resume:  runv1.ResumeMode_RESUME_MODE_NEVER,
	}, run, api.ResumeNever, nil)
	if !errors.Is(err, ErrTooManySessions) {
		t.Fatalf("deliverRecoverStart error = %v, want ErrTooManySessions", err)
	}
	if got := authCalls.Load(); got != 0 {
		t.Fatalf("auth calls = %d, want 0", got)
	}
	if got := projectCalls.Load(); got != 0 {
		t.Fatalf("project calls = %d, want 0", got)
	}
	if got := experimentCalls.Load(); got != 0 {
		t.Fatalf("experiment calls = %d, want 0", got)
	}
}

func TestDeliverRunStartRecoverOnlinePrefersLocalIdentity(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	cloud.ServeRun(clienttest.RunSpec{
		ExpID:     "exp-local-id",
		Slug:      "slug-local-id",
		ExpStatus: http.StatusOK,
		CreatedAt: "2026-01-02T00:00:00.000Z",
	})
	cloud.ServeSummary("", "exp-local-id", nil)

	mgr := newInstantTestManager()
	cfg := fastRecoverSettings(t, cloud, "run-local-id", filepath.Join(t.TempDir(), "run"))
	seedLocalRunFile(t, cfg, "local-name", "#654321", 1, 0)

	res, err := mgr.DeliverRunStart(context.Background(), cfg, &runv1.StartRecord{
		Id:      cfg.RunID,
		Project: "demo",
		Name:    "request-name",
		Color:   "#000000",
		Resume:  runv1.ResumeMode_RESUME_MODE_ALLOW,
	})
	if err != nil {
		t.Fatalf("DeliverRunStart: %v", err)
	}
	t.Cleanup(func() { closeStartedSession(t, mgr, res.SessionID) })
	if res.Run.GetName() != "local-name" || res.Run.GetColor() != "#654321" {
		t.Fatalf("StartRecord identity = (%q, %q), want local values", res.Run.GetName(), res.Run.GetColor())
	}
}

func TestDeliverRunStartResumeUsesRequestIdentity(t *testing.T) {
	cloud := clienttest.NewCloud(t)
	cloud.ServeRun(clienttest.RunSpec{ExpID: "exp-local"})
	cloud.ServeSummary("proj-1", "exp-local", map[string]any{})

	var createBody atomic.Value
	cloud.Handle(http.MethodPost, "/api/project/alice/demo/experiment", func(w http.ResponseWriter, r *http.Request) {
		var body map[string]any
		_ = json.NewDecoder(r.Body).Decode(&body)
		createBody.Store(body)
		clienttest.WriteJSON(w, http.StatusOK, map[string]any{
			"cuid": "exp-local", "slug": "slug-local", "name": "local-name",
			"createdAt": "2026-01-02T00:00:00.000Z",
		})
	})

	mgr := newInstantTestManager()
	cfg := startSettings(t, cloud)
	seedLocalRunFile(t, cfg, "local-name", "#654321", 1, 0)

	res, err := mgr.DeliverRunStart(context.Background(), cfg, &runv1.StartRecord{
		Id:      cfg.RunID,
		Project: "demo",
		Name:    "request-name",
		Color:   "#000000",
		Resume:  runv1.ResumeMode_RESUME_MODE_ALLOW,
	})
	if err != nil {
		t.Fatalf("DeliverRunStart: %v", err)
	}
	t.Cleanup(func() { closeStartedSession(t, mgr, res.SessionID) })
	body, _ := createBody.Load().(map[string]any)
	colors, _ := body["colors"].([]any)
	if body["name"] != "request-name" || len(colors) != 2 || colors[0] != "#000000" {
		t.Fatalf("create payload = %#v, want request identity", body)
	}
}
