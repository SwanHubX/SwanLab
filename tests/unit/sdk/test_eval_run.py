"""A bound Run can identify the same server experiment with either backend."""

import pytest

import swanlab
from swanlab.sdk.internal import runtime_client


@pytest.mark.parametrize("backend", ["core_python", "core"])
def test_evaluation_identity_during_and_after_training(backend, request, tmp_path, start_mock_cloud):
    if backend == "core":
        request.getfixturevalue("require_core_binary")
    swanlab.require(backend)
    with start_mock_cloud() as cloud:
        settings = swanlab.Settings.model_validate(
            {
                "api_key": "test-key",
                "api_host": cloud.url,
                "web_host": cloud.url,
                "log_dir": tmp_path / "logs",
                "probe": dict.fromkeys(("monitor", "hardware", "requirements", "conda", "git", "swanlab"), False),
            }
        )
        with swanlab.init(
            project="demo", id="training", resume="allow", settings=settings, on_online_error="raise"
        ) as run:
            assert runtime_client.exists()
            info = swanlab.eval.run_info(run)
            assert (info.workspace, info.project, info.project_id) == ("alice", "demo", "proj-1")
            assert info.run_id == "training" and info.host == cloud.url
            run.log({"loss": 1})
        assert not runtime_client.exists()
        assert swanlab.eval.run_info(run) == info
        assert not runtime_client.exists()
