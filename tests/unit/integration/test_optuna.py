"""
@file: test_optuna.py
@description: 测试 swanlab.integration.optuna.SwanLabCallback 的行为

测试分组：
  - TestKwargsPassthrough   : 任意 swanlab.init 参数透传
  - TestDefaults            : group/name/config/tags 默认值与用户值优先级
  - TestMetrics             : 单目标 / 多目标指标记录
  - TrialStates             : pruned / failed trial 不崩溃，状态标记正确
  - TestTrialDuration       : 可选记录 Optuna trial 耗时
  - TestActiveRun           : 已有 active run 时记入且不误关
  - TestTrackInSwanlab      : 装饰器实时记录与 per-trial run 生命周期
"""

from datetime import datetime, timedelta

import pytest

# 先探测 optuna: 集成模块顶部会导入它, 缺失时必须跳过而非收集报错
optuna = pytest.importorskip("optuna")

import swanlab  # noqa: E402
from swanlab.integration.optuna import SwanLabCallback  # noqa: E402

# ---------------------------------------------------------------------------
# swanlab 层替身
# ---------------------------------------------------------------------------


class FakeConfig:
    def __init__(self):
        self.data = {}
        self.updated = []

    def update(self, data):
        self.updated.append(dict(data))
        self.data.update(data)


class FakeRun:
    def __init__(self):
        self.config = FakeConfig()


class SwanLabMock:
    """替身 swanlab 模块层的 init/log/finish/has_run/get_run，记录调用。"""

    def __init__(self, monkeypatch):
        self.init_kwargs = []
        self.created_runs = []
        self.logged = []
        self.finished = []
        self.finished_errors = []
        self.active_run = None

        monkeypatch.setattr(swanlab, "init", self._init)
        monkeypatch.setattr(swanlab, "log", self.log)
        monkeypatch.setattr(swanlab, "finish", self._finish)
        monkeypatch.setattr(swanlab, "has_run", lambda: self.active_run is not None)
        monkeypatch.setattr(swanlab, "get_run", lambda: self.active_run)

    def _init(self, **kwargs):
        self.init_kwargs.append(kwargs)
        self.active_run = FakeRun()
        self.created_runs.append(self.active_run)
        return self.active_run

    def log(self, data):
        self.logged.append(dict(data))

    def _finish(self, state="success", error=None, **kwargs):
        self.finished.append(state)
        self.finished_errors.append(error)
        self.active_run = None

    def start_user_run(self):
        """模拟用户在 objective 内部自行 swanlab.init。"""
        self.active_run = FakeRun()
        return self.active_run


@pytest.fixture
def swanlab_mock(monkeypatch):
    return SwanLabMock(monkeypatch)


def run_study(cb, objective, *, directions=None, n_trials=2, study_name="test-study", catch=()):
    if directions is None:
        study = optuna.create_study(direction="minimize", study_name=study_name)
    else:
        study = optuna.create_study(directions=list(directions), study_name=study_name)
    study.optimize(objective, n_trials=n_trials, callbacks=[cb], catch=catch)
    return study


# ---------------------------------------------------------------------------
# TestKwargsPassthrough
# ---------------------------------------------------------------------------


class TestKwargsPassthrough:
    def test_arbitrary_init_kwargs_forwarded(self, swanlab_mock):
        cb = SwanLabCallback(
            project="optuna-demo",
            mode="local",
            workspace="my-workspace",
            description="a demo study",
            log_dir="/tmp/somewhere",
        )

        def objective(trial):
            x = trial.suggest_float("x", -10, 10)
            return (x - 2) ** 2

        run_study(cb, objective)

        assert len(swanlab_mock.init_kwargs) == 2
        for kwargs in swanlab_mock.init_kwargs:
            assert kwargs["project"] == "optuna-demo"
            assert kwargs["mode"] == "local"
            assert kwargs["workspace"] == "my-workspace"
            assert kwargs["description"] == "a demo study"
            assert kwargs["log_dir"] == "/tmp/somewhere"

    def test_per_trial_run_lifecycle(self, swanlab_mock):
        cb = SwanLabCallback()

        def objective(trial):
            return trial.suggest_float("x", -10, 10)

        run_study(cb, objective, n_trials=3)

        # 每个 trial 一个 run：3 次 init + 3 次 finish
        assert len(swanlab_mock.init_kwargs) == 3
        assert len(swanlab_mock.finished) == 3
        assert all(state == "success" for state in swanlab_mock.finished)


# ---------------------------------------------------------------------------
# TestDefaults
# ---------------------------------------------------------------------------


class TestDefaults:
    def test_default_group_is_study_name(self, swanlab_mock):
        cb = SwanLabCallback()

        def objective(trial):
            return trial.suggest_float("x", -10, 10)

        run_study(cb, objective, study_name="my-study")

        assert all(kwargs["group"] == "my-study" for kwargs in swanlab_mock.init_kwargs)

    def test_user_group_takes_precedence(self, swanlab_mock):
        cb = SwanLabCallback(group="my-group")

        def objective(trial):
            return trial.suggest_float("x", -10, 10)

        run_study(cb, objective, study_name="my-study")

        assert all(kwargs["group"] == "my-group" for kwargs in swanlab_mock.init_kwargs)

    def test_default_name_per_trial(self, swanlab_mock):
        cb = SwanLabCallback()

        def objective(trial):
            return trial.suggest_float("x", -10, 10)

        run_study(cb, objective, n_trials=2)

        assert [kwargs["name"] for kwargs in swanlab_mock.init_kwargs] == ["trial-0", "trial-1"]

    def test_user_name_gets_trial_suffix(self, swanlab_mock):
        cb = SwanLabCallback(name="fixed-name")

        def objective(trial):
            return trial.suggest_float("x", -10, 10)

        run_study(cb, objective, n_trials=2)

        assert [kwargs["name"] for kwargs in swanlab_mock.init_kwargs] == [
            "fixed-name-trial-0",
            "fixed-name-trial-1",
        ]

    def test_none_name_falls_back_to_default(self, swanlab_mock):
        cb = SwanLabCallback(name=None)

        def objective(trial):
            return trial.suggest_float("x", -10, 10)

        run_study(cb, objective, n_trials=2)

        assert [kwargs["name"] for kwargs in swanlab_mock.init_kwargs] == ["trial-0", "trial-1"]

    def test_long_user_name_is_truncated_with_trial_suffix(self, swanlab_mock):
        cb = SwanLabCallback(name="x" * 512)

        def objective(trial):
            return trial.suggest_float("x", -10, 10)

        run_study(cb, objective, n_trials=2)

        names = [kwargs["name"] for kwargs in swanlab_mock.init_kwargs]
        assert all(len(name) == 512 for name in names)
        assert names == ["x" * 504 + "-trial-0", "x" * 504 + "-trial-1"]

    def test_max_run_name_length_matches_sdk_constraint(self):
        from pydantic import TypeAdapter

        from swanlab.integration.optuna import _MAX_RUN_NAME_LENGTH
        from swanlab.sdk.internal.pkg.constraints import ExperimentName

        assert TypeAdapter(ExperimentName).json_schema()["maxLength"] == _MAX_RUN_NAME_LENGTH

    def test_params_merged_into_config_user_config_kept(self, swanlab_mock):
        cb = SwanLabCallback(config={"user_key": 42})

        def objective(trial):
            x = trial.suggest_float("x", -10, 10)
            y = trial.suggest_int("y", 1, 5)
            return x + y

        run_study(cb, objective, n_trials=1)

        config = swanlab_mock.init_kwargs[0]["config"]
        assert config["FRAMEWORK"] == "optuna"
        assert config["user_key"] == 42
        assert "x" in config and "y" in config
        assert config["trial_number"] == 0

    def test_config_file_path_loaded(self, swanlab_mock, tmp_path):
        config_file = tmp_path / "config.yaml"
        config_file.write_text("user_key: 42\n", encoding="utf-8")
        cb = SwanLabCallback(config=str(config_file))

        def objective(trial):
            x = trial.suggest_float("x", -10, 10)
            return x

        run_study(cb, objective, n_trials=1)

        config = swanlab_mock.init_kwargs[0]["config"]
        assert config["FRAMEWORK"] == "optuna"
        assert config["user_key"] == 42
        assert "x" in config
        assert config["trial_number"] == 0

    @pytest.mark.parametrize(
        "filename,content",
        [
            ("config.json", '{"user_key": 42}'),
            ("config.txt", '{"user_key": 42}'),
            ("config.txt", "user_key: 42\n"),
            ("config", '{"user_key": 42}'),
            ("config", "user_key: 42\n"),
        ],
    )
    def test_config_file_formats_loaded(self, swanlab_mock, tmp_path, filename, content):
        config_file = tmp_path / filename
        config_file.write_text(content, encoding="utf-8")
        cb = SwanLabCallback(config=str(config_file))

        def objective(trial):
            return 1.0

        run_study(cb, objective, n_trials=1)

        config = swanlab_mock.init_kwargs[0]["config"]
        assert config["FRAMEWORK"] == "optuna"
        assert config["user_key"] == 42
        assert config["trial_number"] == 0

    def test_config_file_loaded_once_and_cached(self, swanlab_mock, tmp_path):
        config_file = tmp_path / "config.yaml"
        config_file.write_text("user_key: 42\n", encoding="utf-8")
        cb = SwanLabCallback(config=str(config_file))
        config_file.write_text("user_key: 99\n", encoding="utf-8")

        def objective(trial):
            return 1.0

        run_study(cb, objective, n_trials=2)

        assert all(kwargs["config"]["user_key"] == 42 for kwargs in swanlab_mock.init_kwargs)

    def test_empty_config_file_treated_as_empty_dict(self, swanlab_mock, tmp_path):
        config_file = tmp_path / "empty.yaml"
        config_file.write_text("", encoding="utf-8")
        cb = SwanLabCallback(config=str(config_file))

        def objective(trial):
            x = trial.suggest_float("x", -10, 10)
            return x

        run_study(cb, objective, n_trials=1)

        config = swanlab_mock.init_kwargs[0]["config"]
        assert config["FRAMEWORK"] == "optuna"
        assert "x" in config
        assert config["trial_number"] == 0

    @pytest.mark.parametrize("config", [[], (), 0])
    def test_invalid_config_type_raises(self, config):
        with pytest.raises(ValueError, match="Invalid config type"):
            SwanLabCallback(config=config)

    def test_non_mapping_config_file_raises(self, tmp_path):
        config_file = tmp_path / "list.yaml"
        config_file.write_text("- a\n- b\n", encoding="utf-8")
        with pytest.raises(ValueError, match="mapping"):
            SwanLabCallback(config=str(config_file))

    def test_missing_config_file_raises(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            SwanLabCallback(config=str(tmp_path / "missing.yaml"))

    def test_user_tags_kept(self, swanlab_mock):
        cb = SwanLabCallback(tags=["baseline"])

        def objective(trial):
            return trial.suggest_float("x", -10, 10)

        run_study(cb, objective, n_trials=1)

        assert swanlab_mock.init_kwargs[0]["tags"] == ["baseline"]


# ---------------------------------------------------------------------------
# TestMetrics
# ---------------------------------------------------------------------------


class TestMetrics:
    def test_single_objective_default_metric_name(self, swanlab_mock):
        cb = SwanLabCallback()

        def objective(trial):
            x = trial.suggest_float("x", -10, 10)
            return (x - 2) ** 2

        run_study(cb, objective, n_trials=1)

        logged = swanlab_mock.logged[0]
        assert set(logged) == {"value"}
        assert logged["value"] == pytest.approx((swanlab_mock.init_kwargs[0]["config"]["x"] - 2) ** 2)

    def test_single_objective_custom_metric_name(self, swanlab_mock):
        cb = SwanLabCallback(metric_name="loss")

        def objective(trial):
            return trial.suggest_float("x", -10, 10)

        run_study(cb, objective, n_trials=1)

        assert set(swanlab_mock.logged[0]) == {"loss"}

    def test_multi_objective_generated_names(self, swanlab_mock):
        cb = SwanLabCallback()

        def objective(trial):
            x = trial.suggest_float("x", -10, 10)
            return x, -x

        run_study(cb, objective, directions=["minimize", "maximize"], n_trials=1)

        logged = swanlab_mock.logged[0]
        assert set(logged) == {"value_0", "value_1"}
        assert logged["value_0"] == pytest.approx(-logged["value_1"])

    def test_multi_objective_custom_names(self, swanlab_mock):
        cb = SwanLabCallback(metric_names=["loss", "accuracy"])

        def objective(trial):
            x = trial.suggest_float("x", -10, 10)
            return x, -x

        run_study(cb, objective, directions=["minimize", "maximize"], n_trials=1)

        assert set(swanlab_mock.logged[0]) == {"loss", "accuracy"}

    def test_metric_names_mismatch_warns_and_falls_back(self, swanlab_mock):
        cb = SwanLabCallback(metric_names=["a", "b", "c"])

        def objective(trial):
            x = trial.suggest_float("x", -10, 10)
            return x, -x

        with pytest.warns(UserWarning, match="metric_names"):
            run_study(cb, objective, directions=["minimize", "maximize"], n_trials=1)

        # 长度不匹配时回退到生成的默认名
        assert set(swanlab_mock.logged[0]) == {"value_0", "value_1"}

    def test_metric_names_match_does_not_warn(self, swanlab_mock, recwarn):
        cb = SwanLabCallback(metric_names=["loss", "accuracy"])

        def objective(trial):
            x = trial.suggest_float("x", -10, 10)
            return x, -x

        run_study(cb, objective, directions=["minimize", "maximize"], n_trials=1)

        assert len(recwarn) == 0


# ---------------------------------------------------------------------------
# TrialStates
# ---------------------------------------------------------------------------


class TestTrialStates:
    def test_pruned_trial(self, swanlab_mock):
        cb = SwanLabCallback(tags=["baseline"])

        def objective(trial):
            raise optuna.TrialPruned()

        run_study(cb, objective, n_trials=1)

        kwargs = swanlab_mock.init_kwargs[0]
        assert kwargs["tags"] == ["baseline", "PRUNED"]
        # value 为 None，不记录指标
        assert swanlab_mock.logged == []
        assert swanlab_mock.finished == ["success"]

    def test_pruned_after_report_records_last_intermediate(self, swanlab_mock):
        """带 trial.report 的 pruned trial: values 为最后一次 report 值，记录指标并打 PRUNED tag。"""
        cb = SwanLabCallback()

        def objective(trial):
            x = trial.suggest_float("x", -10, 10)
            trial.report(x, step=0)
            raise optuna.TrialPruned()

        run_study(cb, objective, n_trials=1)

        kwargs = swanlab_mock.init_kwargs[0]
        assert kwargs["tags"] == ["PRUNED"]
        # 记录的是最后一次 report 的中间值
        assert swanlab_mock.logged[0]["value"] == pytest.approx(kwargs["config"]["x"])
        assert swanlab_mock.finished == ["success"]

    def test_failed_trial(self, swanlab_mock):
        cb = SwanLabCallback()

        def objective(trial):
            raise ValueError("boom")

        # Optuna 默认 (catch=()) 下异常直接抛出、不进 callback，需显式 catch
        run_study(cb, objective, n_trials=1, catch=(ValueError,))

        kwargs = swanlab_mock.init_kwargs[0]
        assert kwargs["tags"] == ["FAIL"]
        assert swanlab_mock.logged == []
        assert swanlab_mock.finished == ["crashed"]
        assert swanlab_mock.finished_errors == ["Optuna trial failed"]

    def test_mixed_study_does_not_crash(self, swanlab_mock):
        """成功 / pruned / failed 混合的 study 全部正常记录。"""
        cb = SwanLabCallback()
        counter = {"n": 0}

        def objective(trial):
            counter["n"] += 1
            x = trial.suggest_float("x", -10, 10)
            if counter["n"] % 3 == 1:
                raise optuna.TrialPruned()
            if counter["n"] % 3 == 2:
                raise ValueError("boom")
            return x

        run_study(cb, objective, n_trials=3, catch=(ValueError,))

        assert swanlab_mock.finished == ["success", "crashed", "success"]
        assert len(swanlab_mock.logged) == 1


# ---------------------------------------------------------------------------
# TestTrialDuration
# ---------------------------------------------------------------------------


class TestTrialDuration:
    def test_records_duration_for_each_finished_trial(self, swanlab_mock):
        def objective(trial):
            if trial.number == 1:
                raise optuna.TrialPruned()
            if trial.number == 2:
                raise ValueError("boom")
            return 0.75

        cb = SwanLabCallback(log_trial_duration=True)
        study = run_study(cb, objective, n_trials=3, catch=(ValueError,))

        assert len(swanlab_mock.logged) == 3
        for trial, metrics in zip(study.trials, swanlab_mock.logged):
            assert trial.duration is not None
            expected = {"optuna/duration_seconds": trial.duration.total_seconds()}
            if trial.number == 0:
                expected["value"] = 0.75
            assert metrics == expected
        assert swanlab_mock.finished == ["success", "success", "crashed"]
        assert all("log_trial_duration" not in kwargs for kwargs in swanlab_mock.init_kwargs)

    @pytest.mark.parametrize("seconds", [None, 0.0, 86400.25])
    def test_duration_in_seconds(self, swanlab_mock, seconds):
        trial = optuna.trial.create_trial(value=0.75)
        trial.datetime_start = datetime(2026, 1, 1)
        trial.datetime_complete = None if seconds is None else trial.datetime_start + timedelta(seconds=seconds)
        cb = SwanLabCallback(log_trial_duration=True)
        cb(optuna.create_study(), trial)

        expected = {"value": 0.75}
        if seconds is not None:
            expected["optuna/duration_seconds"] = seconds
        assert swanlab_mock.logged == [expected]

    def test_multi_objective_in_active_run(self, swanlab_mock):
        run = swanlab_mock.start_user_run()
        cb = SwanLabCallback(metric_names=["loss", "accuracy"], log_trial_duration=True)
        study = run_study(cb, lambda trial: (0.2, 0.9), directions=["minimize", "maximize"], n_trials=1)

        duration = study.trials[0].duration
        assert duration is not None
        assert swanlab_mock.logged == [
            {"loss": 0.2, "accuracy": 0.9, "optuna/duration_seconds": duration.total_seconds()}
        ]
        assert swanlab_mock.active_run is run
        assert swanlab_mock.finished == []

    def test_preserves_objective_with_same_name(self, swanlab_mock):
        cb = SwanLabCallback(metric_name="optuna/duration_seconds", log_trial_duration=True)
        run_study(cb, lambda trial: 42.0, n_trials=1)

        assert swanlab_mock.logged == [{"optuna/duration_seconds": 42.0}]


# ---------------------------------------------------------------------------
# TestActiveRun
# ---------------------------------------------------------------------------


class TestActiveRun:
    def test_records_into_active_run_and_keeps_it_open(self, swanlab_mock):
        cb = SwanLabCallback(project="should-not-be-used")
        runs = []

        def objective(trial):
            x = trial.suggest_float("x", -10, 10)
            # 模拟用户在 objective 内部自行初始化 run 并实时记录
            runs.append(swanlab_mock.start_user_run())
            swanlab_mock.log({"epoch_loss": x})
            return x

        run_study(cb, objective, n_trials=1)

        # 不创建新 run，不 finish 用户的 run
        assert swanlab_mock.init_kwargs == []
        assert swanlab_mock.finished == []
        # trial 结果记入用户的 run
        assert runs[0].config.updated[0]["FRAMEWORK"] == "optuna"
        assert runs[0].config.updated[0]["trial_number"] == 0
        assert "x" in runs[0].config.updated[0]
        assert swanlab_mock.logged[-1] == {"value": pytest.approx(runs[0].config.updated[0]["x"])}

    def test_active_run_pruned_records_state_in_config(self, swanlab_mock):
        """active run 无法补 tag（init 后不可改），状态回退记录到 config。"""
        cb = SwanLabCallback()
        runs = []

        def objective(trial):
            trial.suggest_float("x", -10, 10)
            runs.append(swanlab_mock.start_user_run())
            if trial.number == 0:
                raise optuna.TrialPruned()
            return 1.0

        run_study(cb, objective, n_trials=2)

        assert runs[0].config.updated[0]["trial_state"] == "PRUNED"
        # 正常 trial 不写 trial_state
        assert "trial_state" not in runs[1].config.updated[0]


# ---------------------------------------------------------------------------
# TestTrackInSwanlab
# ---------------------------------------------------------------------------


class TestTrackInSwanlab:
    def test_logs_live_metrics_in_per_trial_run(self, swanlab_mock):
        cb = SwanLabCallback(project="optuna-demo", mode="local", config={"user_key": 42}, tags=["baseline"])

        @cb.track_in_swanlab()
        def objective(trial):
            assert swanlab.has_run()
            x = trial.suggest_float("x", -10, 10)
            swanlab_mock.log({"train_loss": x})
            return x**2

        run_study(cb, objective, n_trials=2, study_name="my-study")

        assert len(swanlab_mock.init_kwargs) == 2
        for number, kwargs in enumerate(swanlab_mock.init_kwargs):
            assert kwargs["project"] == "optuna-demo"
            assert kwargs["mode"] == "local"
            assert kwargs["group"] == "my-study"
            assert kwargs["name"] == f"trial-{number}"
            assert kwargs["tags"] == ["baseline"]
            assert kwargs["config"]["FRAMEWORK"] == "optuna"
            assert kwargs["config"]["user_key"] == 42
            assert kwargs["config"]["trial_number"] == number
        assert swanlab_mock.finished == ["success", "success"]
        assert [list(item) for item in swanlab_mock.logged] == [
            ["train_loss"],
            ["value"],
            ["train_loss"],
            ["value"],
        ]
        for run in swanlab_mock.created_runs:
            assert "x" in run.config.data
            assert "trial_state" not in run.config.data

    def test_config_file_path_loaded_in_decorator(self, swanlab_mock, tmp_path):
        config_file = tmp_path / "config.yaml"
        config_file.write_text("user_key: 42\n", encoding="utf-8")
        cb = SwanLabCallback(config=str(config_file))

        @cb.track_in_swanlab()
        def objective(trial):
            return 1.0

        run_study(cb, objective, n_trials=1)

        config = swanlab_mock.init_kwargs[0]["config"]
        assert config["FRAMEWORK"] == "optuna"
        assert config["user_key"] == 42
        assert config["trial_number"] == 0
        assert "x" not in config

    def test_user_name_gets_trial_suffix(self, swanlab_mock):
        cb = SwanLabCallback(name="fixed-name")

        @cb.track_in_swanlab()
        def objective(trial):
            return 1.0

        run_study(cb, objective, n_trials=2)

        assert [kwargs["name"] for kwargs in swanlab_mock.init_kwargs] == [
            "fixed-name-trial-0",
            "fixed-name-trial-1",
        ]

    def test_none_name_falls_back_to_default(self, swanlab_mock):
        cb = SwanLabCallback(name=None)

        @cb.track_in_swanlab()
        def objective(trial):
            return 1.0

        run_study(cb, objective, n_trials=2)

        assert [kwargs["name"] for kwargs in swanlab_mock.init_kwargs] == ["trial-0", "trial-1"]

    def test_decorates_bound_method(self, swanlab_mock):
        cb = SwanLabCallback()

        class Runner:
            @cb.track_in_swanlab()
            def objective(self, trial):
                assert swanlab.has_run()
                return 0.8

        run_study(cb, Runner().objective, n_trials=1)

        assert len(swanlab_mock.init_kwargs) == 1
        assert swanlab_mock.logged == [{"value": 0.8}]
        assert swanlab_mock.finished == ["success"]

    def test_decorates_objective_with_extra_args(self, swanlab_mock):
        cb = SwanLabCallback()

        @cb.track_in_swanlab()
        def objective(trial, offset, scale=1.0):
            return offset * scale

        run_study(cb, lambda trial: objective(trial, 2.0, scale=3.0), n_trials=1)

        assert len(swanlab_mock.init_kwargs) == 1
        assert swanlab_mock.logged == [{"value": 6.0}]
        assert swanlab_mock.finished == ["success"]

    def test_user_finished_run_does_not_create_duplicate(self, swanlab_mock):
        cb = SwanLabCallback()

        @cb.track_in_swanlab()
        def objective(trial):
            x = trial.suggest_float("x", -10, 10)
            swanlab.finish()
            return x

        run_study(cb, objective, n_trials=1)

        assert len(swanlab_mock.init_kwargs) == 1
        assert swanlab_mock.finished == ["success"]
        assert swanlab_mock.logged == []
        assert swanlab_mock.active_run is None

    def test_pruned_state_in_config(self, swanlab_mock):
        cb = SwanLabCallback(tags=["baseline"])

        @cb.track_in_swanlab()
        def objective(trial):
            trial.suggest_int("y", 1, 5)
            raise optuna.TrialPruned()

        run_study(cb, objective, n_trials=1)

        run = swanlab_mock.created_runs[0]
        assert swanlab_mock.init_kwargs[0]["tags"] == ["baseline"]
        assert run.config.data["trial_state"] == "PRUNED"
        assert run.config.data["y"] in range(1, 6)
        assert swanlab_mock.finished == ["success"]
        assert swanlab_mock.logged == []

    def test_active_run_is_reused_and_left_open(self, swanlab_mock):
        user_run = swanlab_mock.start_user_run()
        cb = SwanLabCallback(project="should-not-be-used")

        @cb.track_in_swanlab()
        def objective(trial):
            x = trial.suggest_float("x", -10, 10)
            swanlab_mock.log({"train_loss": x})
            return x

        run_study(cb, objective, n_trials=1)

        assert swanlab_mock.init_kwargs == []
        assert swanlab_mock.finished == []
        assert swanlab_mock.active_run is user_run
        assert swanlab_mock.logged == [
            {"train_loss": user_run.config.data["x"]},
            {"value": user_run.config.data["x"]},
        ]
        assert user_run.config.data["FRAMEWORK"] == "optuna"

    def test_caught_failed_trial_finishes_crashed_without_duplicate_run(self, swanlab_mock):
        cb = SwanLabCallback(tags=["baseline"])

        @cb.track_in_swanlab()
        def objective(trial):
            trial.suggest_float("x", -10, 10)
            raise ValueError("boom")

        run_study(cb, objective, n_trials=1, catch=(ValueError,))

        assert len(swanlab_mock.init_kwargs) == 1
        assert swanlab_mock.finished == ["crashed"]
        assert swanlab_mock.finished_errors == ["ValueError: boom"]
        assert swanlab_mock.logged == []
        assert swanlab_mock.active_run is None
        assert swanlab_mock.created_runs[0].config.data["trial_state"] == "FAIL"

    def test_uncaught_exception_finishes_crashed_and_reraises(self, swanlab_mock):
        cb = SwanLabCallback()

        @cb.track_in_swanlab()
        def objective(trial):
            trial.suggest_float("x", -10, 10)
            raise ValueError("boom")

        with pytest.raises(ValueError, match="boom"):
            run_study(cb, objective, n_trials=1)

        assert len(swanlab_mock.init_kwargs) == 1
        assert swanlab_mock.finished == ["crashed"]
        assert swanlab_mock.finished_errors == ["ValueError: boom"]
        assert swanlab_mock.active_run is None

    def test_keyboard_interrupt_finishes_aborted(self, swanlab_mock):
        cb = SwanLabCallback()

        @cb.track_in_swanlab()
        def objective(trial):
            raise KeyboardInterrupt()

        with pytest.raises(KeyboardInterrupt):
            run_study(cb, objective, n_trials=1)

        assert len(swanlab_mock.init_kwargs) == 1
        assert swanlab_mock.finished == ["aborted"]
        assert swanlab_mock.finished_errors == ["KeyboardInterrupt by user"]
        assert swanlab_mock.active_run is None

    def test_stale_aborted_state_does_not_skip_next_study(self, swanlab_mock):
        cb = SwanLabCallback()

        @cb.track_in_swanlab()
        def failing(trial):
            raise ValueError("boom")

        with pytest.raises(ValueError, match="boom"):
            run_study(cb, failing, n_trials=1)

        @cb.track_in_swanlab()
        def objective(trial):
            return 0.5

        run_study(cb, objective, n_trials=1)

        assert len(swanlab_mock.init_kwargs) == 2
        assert swanlab_mock.finished == ["crashed", "success"]
        assert swanlab_mock.logged == [{"value": 0.5}]

    def test_stale_aborted_state_does_not_skip_next_study_with_plain_objective(self, swanlab_mock):
        cb = SwanLabCallback()

        @cb.track_in_swanlab()
        def failing(trial):
            raise ValueError("boom")

        with pytest.raises(ValueError, match="boom"):
            run_study(cb, failing, n_trials=1)

        def objective(trial):
            return 0.5

        run_study(cb, objective, n_trials=1)

        assert len(swanlab_mock.init_kwargs) == 2
        assert swanlab_mock.finished == ["crashed", "success"]
        assert swanlab_mock.logged == [{"value": 0.5}]

    def test_stale_aborted_state_does_not_skip_active_run(self, swanlab_mock):
        cb = SwanLabCallback()

        @cb.track_in_swanlab()
        def failing(trial):
            raise ValueError("boom")

        with pytest.raises(ValueError, match="boom"):
            run_study(cb, failing, n_trials=1)

        user_run = swanlab_mock.start_user_run()

        def objective(trial):
            return trial.suggest_float("x", -10, 10)

        run_study(cb, objective, n_trials=1)

        assert len(swanlab_mock.init_kwargs) == 1
        assert user_run.config.data["trial_number"] == 0
        assert user_run.config.data["FRAMEWORK"] == "optuna"
        assert len(swanlab_mock.logged) == 1
        assert "value" in swanlab_mock.logged[0]

    def test_trial_duration_and_decorator(self, swanlab_mock):
        cb = SwanLabCallback(log_trial_duration=True)

        @cb.track_in_swanlab()
        def objective(trial):
            swanlab_mock.log({"train_loss": 0.5})
            return 0.75

        study = run_study(cb, objective, n_trials=1)

        duration = study.trials[0].duration
        assert duration is not None
        assert swanlab_mock.logged[-1] == {
            "value": 0.75,
            "optuna/duration_seconds": duration.total_seconds(),
        }
