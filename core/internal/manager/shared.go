package manager

import (
	"github.com/swanhubx/swanlab/core/internal/client"
	"github.com/swanhubx/swanlab/core/internal/config"
	"github.com/swanhubx/swanlab/core/internal/metrics"
	runv1 "github.com/swanhubx/swanlab/core/proto/swanlab/run/v1"
)

type sharedBinding struct {
	requestedWorkspace, workspace, project, projectID, experimentID string
	projectVersion                                                  int32
	name, color, path                                               string
}

// sharedSnapshot requires an active, authenticated binding for this exact run.
// Never hold the registry lock while taking a session lock or copying metrics.
func (m *Manager) sharedSnapshot(cfg config.Settings, rec *runv1.StartRecord) (*sharedBinding, *metrics.ResumeResult) {
	host, err := client.NormalizeHost(cfg.APIHost)
	if err != nil || cfg.APIKey == "" || cfg.RunID == "" || rec.GetId() != cfg.RunID {
		return nil, nil
	}
	m.mu.RLock()
	var peers []*Session
	for _, s := range m.sessions {
		b := s.binding
		if b == nil || s.cfg.APIHost != host || s.cfg.APIKey != cfg.APIKey ||
			s.cfg.RunID != cfg.RunID || s.cfg.RunDir == cfg.RunDir ||
			b.requestedWorkspace != rec.GetWorkspace() || b.project != rec.GetProject() {
			continue
		}
		peers = append(peers, s)
	}
	m.mu.RUnlock()
	var binding *sharedBinding
	var state *metrics.RebuildResult
	var result *metrics.ResumeResult
	for _, s := range peers {
		if !s.mu.TryLock() {
			return nil, nil
		}
		if s.stateSnapshot() != RunStateRunning || s.localFinished.Load() || s.ctx.Err() != nil {
			s.mu.Unlock()
			continue
		}
		if binding != nil && (binding.experimentID != s.binding.experimentID ||
			binding.projectID != s.binding.projectID || binding.workspace != s.binding.workspace) {
			s.mu.Unlock()
			return nil, nil
		}
		binding = s.binding
		summary := s.metrics.Watermarks(s.epoch.Value())
		s.mu.Unlock()
		result, err = metrics.MergeSummary(state, summary)
		if err != nil {
			return nil, nil
		}
		state = &metrics.RebuildResult{
			Metrics: result.Metrics, Epoch: result.ConsoleEpoch,
			GlobalStep: result.GlobalStep, GlobalSystemStep: result.GlobalSystemStep,
		}
	}
	return binding, result
}
