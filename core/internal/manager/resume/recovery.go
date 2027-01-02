package resume

import (
	"errors"
	"fmt"
	"os"

	"github.com/swanhubx/swanlab/core/internal/metrics"
	"github.com/swanhubx/swanlab/core/internal/pkg/console"
	"github.com/swanhubx/swanlab/core/internal/runctx"
	"github.com/swanhubx/swanlab/core/internal/store"
)

// Recovery 持有首次断网续跑前的文件边界。普通上传断点无法区分断网前的历史与新写的数据。
type Recovery struct {
	file string
}

const recoverySuffix = ".recovery.json"

// recoveryBoundaries 读取候选边界，重建时以最后一个有效边界为准。
// 边界损坏时仅信任已确认的上传断点。两者均无效时从文件头核验。
func recoveryBoundaries(run *runctx.RunContext, file string) ([]store.Checkpoint, error) {
	boundary, found, err := store.LoadCheckpoint(file+recoverySuffix, run.RunID)
	if err == nil && !found {
		return nil, nil
	}
	if err != nil {
		console.Warningf("resume: invalid recovery boundary in %s: %v", file, err)
	}
	checkpoint, err := run.CheckpointFile()
	if err != nil {
		return nil, err
	}
	confirmed, _, _ := store.LoadCheckpoint(checkpoint, run.RunID)
	return []store.Checkpoint{boundary, confirmed}, nil
}

// OpenRecovery 在断网续跑接受新记录前原子保存边界。反复重启时始终保留第一次的边界。
// 普通在线启动只接管已有边界，旧文件和 skip_store 不受影响。
func OpenRecovery(run *runctx.RunContext, local *metrics.RebuildResult, begin bool) (Recovery, error) {
	if run.SkipStore || local == nil || local.Records == 0 || (!begin && !local.HasRecovery()) {
		return Recovery{}, nil
	}
	file, err := run.RunFile()
	if err != nil {
		return Recovery{}, err
	}
	g := Recovery{file: file + recoverySuffix}
	if !local.HasRecovery() {
		err = store.WriteCheckpoint(g.file, store.Checkpoint{
			RunID: run.RunID, StoreSeq: local.Records, Offset: local.EndOffset,
		})
	}
	return g, err
}

// Clear 只在已确认历史安全、即将启用上传时移除边界。
func (g Recovery) Clear() error {
	if g.file == "" {
		return nil
	}
	if err := os.Remove(g.file); err != nil && !errors.Is(err, os.ErrNotExist) {
		return fmt.Errorf("resume: clear recovery boundary: %w", err)
	}
	return nil
}
