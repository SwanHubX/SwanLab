package resume

import (
	"errors"
	"os"
	"testing"

	"github.com/swanhubx/swanlab/core/internal/config"
	"github.com/swanhubx/swanlab/core/internal/metrics"
	"github.com/swanhubx/swanlab/core/internal/runctx"
	"github.com/swanhubx/swanlab/core/internal/store"
)

func TestRecoveryUsesOnlyValidBoundaries(t *testing.T) {
	cfg := config.Defaults()
	cfg.RunDir, cfg.RunID = t.TempDir(), "run"
	run, err := runctx.New(cfg)
	if err != nil {
		t.Fatal(err)
	}
	file, _ := run.RunFile()
	cp, _ := run.CheckpointFile()
	end := writeRecords(t, file, startRec(), scalarRec(1, 1), scalarRec(2, 2))
	local, err := LoadLocalRebuild(cfg, run)
	if err != nil {
		t.Fatal(err)
	}
	if g, openErr := OpenRecovery(run, local, false); openErr != nil || g != (Recovery{}) {
		t.Fatalf("legacy run: recovery=%+v err=%v", g, openErr)
	}
	run.SkipStore = true
	if g, openErr := OpenRecovery(run, local, true); openErr != nil || g != (Recovery{}) {
		t.Fatalf("skip_store: recovery=%+v err=%v", g, openErr)
	}
	run.SkipStore = false
	if _, statErr := os.Stat(file + recoverySuffix); !errors.Is(statErr, os.ErrNotExist) {
		t.Fatalf("unexpected recovery file: %v", statErr)
	}
	first, err := store.EndOffset(file, local.Index, 1, end)
	if err != nil {
		t.Fatal(err)
	}
	confirmed, err := store.EndOffset(file, local.Index, 2, end)
	if err != nil {
		t.Fatal(err)
	}
	if err := store.WriteCheckpoint(cp, store.Checkpoint{RunID: cfg.RunID, StoreSeq: 2, Offset: confirmed}); err != nil {
		t.Fatal(err)
	}
	// 文件尾损坏、重建截断或断点错位都不能放过尚未确认的第 3 条记录。
	for _, boundary := range []store.Checkpoint{
		{RunID: cfg.RunID, StoreSeq: 1, Offset: first},
		{RunID: cfg.RunID, StoreSeq: 4, Offset: end + 1},
		{RunID: cfg.RunID, StoreSeq: 2, Offset: end},
		{RunID: "another-run", StoreSeq: 3, Offset: end},
	} {
		if err := store.WriteCheckpoint(file+recoverySuffix, boundary); err != nil {
			t.Fatal(err)
		}
		rebuilt, err := LoadLocalRebuild(cfg, run)
		if err != nil {
			t.Fatal(err)
		}
		g, err := OpenRecovery(run, rebuilt, false)
		if err != nil || g.file == "" {
			t.Fatalf("boundary %+v: recovery=%+v err=%v", boundary, g, err)
		}
		check := func(step int64) error {
			_, err := metrics.MergeSummary(rebuilt, &metrics.Summary{Scalar: []metrics.SummaryItem{{Key: "loss", Step: step}}})
			return err
		}
		if err := check(2); !errors.Is(err, metrics.ErrReplayConflict) {
			t.Fatalf("unverified record accepted for boundary %+v: %v", boundary, err)
		}
		if err := check(1); err != nil {
			t.Fatalf("confirmed prefix ignored for boundary %+v: %v", boundary, err)
		}
		if err := g.Clear(); err != nil {
			t.Fatal(err)
		}
	}
	if _, err := os.Stat(file + recoverySuffix); !errors.Is(err, os.ErrNotExist) {
		t.Fatalf("recovery file still present: %v", err)
	}
	if saved, ok, err := store.LoadCheckpoint(cp, cfg.RunID); err != nil || !ok || saved.Offset != confirmed {
		t.Fatalf("checkpoint changed: %+v, ok=%t err=%v", saved, ok, err)
	}
}
