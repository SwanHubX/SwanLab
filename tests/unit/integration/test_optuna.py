"""
@file: test_optuna.py
@description: 测试 swanlab.integration.optuna.SwanLabCallback 的行为

测试分组：
  - TestKwargsPassthrough   : 任意 swanlab.init 参数透传
  - TestDefaults            : group/name/config/tags 默认值与用户值优先级
  - TestMetrics             : 单目标 / 多目标指标记录
  - TestIntermediateValues  : 按 trial.report 的原始 step 补录中间值
  - TrialStates             : pruned / failed trial 不崩溃，状态标记正确
  - TestActiveRun           : 已有 active run 时记入且不误关
"""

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
        self.logged = []
        self.steps = []
        self.finished = []
        self.active_run = None

        monkeypatch.setattr(swanlab, "init", self._init)
        monkeypatch.setattr(swanlab, "log", self.log)
        monkeypatch.setattr(swanlab, "finish", self._finish)
        monkeypatch.setattr(swanlab, "has_run", lambda: self.active_run is not None)
        monkeypatch.setattr(swanlab, "get_run", lambda: self.active_run)

    def _init(self, **kwargs):
        self.init_kwargs.append(kwargs)
        self.active_run = FakeRun()
        return self.active_run

    def log(self, data, step=None):
        self.logged.append(dict(data))
        self.steps.append(step)

    def _finish(self, state="success", **kwargs):
        self.finished.append(state)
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

    def test_user_name_takes_precedence(self, swanlab_mock):
        cb = SwanLabCallback(name="fixed-name")

        def objective(trial):
            return trial.suggest_float("x", -10, 10)

        run_study(cb, objective, n_trials=2)

        assert all(kwargs["name"] == "fixed-name" for kwargs in swanlab_mock.init_kwargs)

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
# TestIntermediateValues
# ---------------------------------------------------------------------------


class TestIntermediateValues:
    def test_disabled_by_default(self, swanlab_mock):
        def objective(trial):
            trial.report(0.2, step=0)
            return 0.1

        run_study(SwanLabCallback(), objective, n_trials=1)

        assert swanlab_mock.logged == [{"value": 0.1}]
        assert swanlab_mock.steps == [None]

    @pytest.mark.parametrize(("name", "metric_names"), [(" ", None), ("value", None), ("loss", ["loss"])])
    def test_rejects_empty_or_conflicting_names(self, name, metric_names):
        with pytest.raises(ValueError, match="intermediate_metric_name"):
            SwanLabCallback(log_intermediate_values=True, intermediate_metric_name=name, metric_names=metric_names)

    def test_metric_names_overrides_default_name(self, swanlab_mock):
        cb = SwanLabCallback(log_intermediate_values=True, intermediate_metric_name="value", metric_names=["best"])

        def objective(trial):
            trial.report(0.5, step=1)
            return 0.5

        run_study(cb, objective, n_trials=1)

        assert swanlab_mock.logged == [{"value": 0.5}, {"best": 0.5}]

    def test_replays_reports_in_step_order_before_objective(self, swanlab_mock):
        cb = SwanLabCallback(log_intermediate_values=True, intermediate_metric_name="val/acc", metric_name="best")

        def objective(trial):
            trial.report(0.6, step=5)
            trial.report(0.8, step=0)
            return 0.8

        run_study(cb, objective, n_trials=1)

        assert swanlab_mock.logged == [{"val/acc": 0.8}, {"val/acc": 0.6}, {"best": 0.8}]
        assert swanlab_mock.steps == [0, 5, None]
        assert "log_intermediate_values" not in swanlab_mock.init_kwargs[0]
        assert "intermediate_metric_name" not in swanlab_mock.init_kwargs[0]

    def test_no_reports(self, swanlab_mock):
        cb = SwanLabCallback(log_intermediate_values=True)
        run_study(cb, lambda trial: (1.0, 2.0), directions=["minimize", "maximize"], n_trials=1)

        assert swanlab_mock.logged == [{"value_0": 1.0, "value_1": 2.0}]

    def test_pruned_and_failed_trials_keep_partial_history(self, swanlab_mock):
        def objective(trial):
            trial.report(0.5, step=1)
            if trial.number == 0:
                raise optuna.TrialPruned()
            raise ValueError("boom")

        run_study(SwanLabCallback(log_intermediate_values=True), objective, catch=(ValueError,))

        assert swanlab_mock.logged == [{"intermediate_value": 0.5}, {"value": 0.5}, {"intermediate_value": 0.5}]
        assert swanlab_mock.steps == [1, None, 1]
        assert [kwargs["tags"] for kwargs in swanlab_mock.init_kwargs] == [["PRUNED"], ["FAIL"]]
        assert swanlab_mock.finished == ["success", "crashed"]

    def test_active_run_keeps_each_trial_curve_separate(self, swanlab_mock):
        run = swanlab_mock.start_user_run()
        cb = SwanLabCallback(log_intermediate_values=True, intermediate_metric_name="loss")

        def objective(trial):
            trial.report(2.0 - trial.number, step=0)
            return 0.5

        run_study(cb, objective)

        assert swanlab_mock.logged == [{"trial-0/loss": 2.0}, {"value": 0.5}, {"trial-1/loss": 1.0}, {"value": 0.5}]
        assert swanlab_mock.steps == [0, None, 0, None]
        assert swanlab_mock.active_run is run
        assert swanlab_mock.finished == []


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
