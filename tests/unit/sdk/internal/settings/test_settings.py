"""
@author: cunyue
@file: test_settings.py
@time: 2026/3/5 15:56
@description: 测试 SwanLabSettings 基本方法
"""

import os
import subprocess
import sys
from pathlib import Path
from typing import Optional, cast

import pytest
from pydantic import ValidationError
from pydantic_settings import SettingsConfigDict

from swanlab.sdk.internal.settings import Settings, resolve_hosts
from swanlab.sdk.typings.run import ModeType


@pytest.fixture(autouse=True)
def isolate_global_env(tmp_path, monkeypatch):
    """
    全局环境隔离固件：
    将 SWANLAB_SAVE_DIR 强制指向 tmp_path，确保测试过程绝对不会读取开发者本机的 .netrc 文件。
    同时清理相关的环境变量，防止本机环境变量污染测试用例。
    """
    monkeypatch.setenv("SWANLAB_SAVE_DIR", str(tmp_path))
    monkeypatch.delenv("SWANLAB_API_KEY", raising=False)
    monkeypatch.delenv("SWANLAB_API_HOST", raising=False)
    monkeypatch.delenv("SWANLAB_WEB_HOST", raising=False)


def test_path_validation(tmp_path):
    """测试默认值加载，以及路径是否会自动创建"""
    settings = Settings(log_dir=Path(tmp_path) / "log")
    # log_dir 不会自动创建
    assert not settings.log_dir.exists()


def test_flush_setting(monkeypatch):
    monkeypatch.delenv("SWANLAB_FLUSH", raising=False)
    assert Settings().flush is True
    assert Settings(flush=False).flush is False
    monkeypatch.setenv("SWANLAB_FLUSH", "false")
    assert Settings().flush is False


def test_consumer_buffer_settings(monkeypatch):
    monkeypatch.delenv("SWANLAB_RUN_MAX_BUFFERED_RECORDS", raising=False)
    monkeypatch.delenv("SWANLAB_RUN_MAX_BUFFERED_BYTES", raising=False)
    settings = Settings()
    assert settings.run.max_buffered_records == 1_000_000
    assert settings.run.max_buffered_bytes == 512 * 1024 * 1024

    monkeypatch.setenv("SWANLAB_RUN_MAX_BUFFERED_RECORDS", "12345")
    monkeypatch.setenv("SWANLAB_RUN_MAX_BUFFERED_BYTES", "2048")
    settings = Settings()
    assert settings.run.max_buffered_records == 12_345
    assert settings.run.max_buffered_bytes == 2048

    with pytest.raises(ValidationError):
        Settings(run=Settings.Run(max_buffered_records=0))


def test_priority_yaml_over_env(tmp_path, monkeypatch):
    """测试优先级：本地 YAML > 环境变量"""

    # 设置低优先级的环境变量
    monkeypatch.setenv("SWANLAB_API_KEY", "env_key")
    monkeypatch.setenv("SWANLAB_PROBE_MONITOR", "false")

    s1 = Settings()
    assert s1.probe.monitor is False
    assert s1.api_key == "env_key"

    # 创建高优先级的 swanlab.yaml
    yaml_content = "api_key: yaml_key\nlog_dir: ./custom_log\nprobe:\n  monitor: true"
    (tmp_path / "swanlab.yaml").write_text(yaml_content)

    s2 = Settings()
    assert s2.api_key == "yaml_key"
    assert s2.log_dir.name == "custom_log"
    assert s2.probe.monitor is True


class TestConfigSourcePriority:
    """测试新增配置源的优先级：get_user_config_dir()/config.{yaml,yml} 和 pwd/.swanlab/config.{yaml,yml}"""

    def test_root_config_yaml_priority(self, tmp_path, monkeypatch):
        """测试 settings.get_user_config_dir()/config.yaml 优先级高于默认值但低于环境变量"""
        # 设置环境变量指向 tmp_path 作为 root
        monkeypatch.setenv("SWANLAB_SAVE_DIR", str(tmp_path))
        # 创建 root/config.yaml
        config_file = tmp_path / "config.yaml"
        config_file.write_text("api_key: root_config_key\nmode: offline")

        # 不设置环境变量时，root/config.yaml 生效
        settings = Settings()
        assert settings.api_key == "root_config_key"
        assert settings.mode == "offline"

        # 设置环境变量后，环境变量优先级更高
        monkeypatch.setenv("SWANLAB_API_KEY", "env_key")
        settings_env = Settings()
        assert settings_env.api_key == "env_key"
        assert settings_env.mode == "offline"  # mode 仍来自 root/config.yaml

    def test_pwd_swanlab_config_yaml_priority(self, tmp_path, monkeypatch):
        """测试 pwd/.swanlab/config.yaml 优先级高于环境变量但低于 .env"""
        monkeypatch.chdir(tmp_path)
        swanlab_dir = tmp_path / ".swanlab"
        swanlab_dir.mkdir()
        config_file = swanlab_dir / "config.yaml"
        config_file.write_text("api_key: pwd_config_key\nmode: local")

        # 不设置环境变量时，pwd/.swanlab/config.yaml 生效
        settings = Settings()
        assert settings.api_key == "pwd_config_key"
        assert settings.mode == "local"

        # 设置环境变量后，环境变量优先级更高
        monkeypatch.setenv("SWANLAB_API_KEY", "env_key")
        settings_env = Settings()
        assert settings_env.api_key == "env_key"
        assert settings_env.mode == "local"  # mode 仍来自 pwd/.swanlab/config.yaml

    def test_pwd_config_over_root_config(self, tmp_path, monkeypatch):
        """测试 pwd/.swanlab/config.yaml 优先级高于 root/config.yaml"""
        monkeypatch.setenv("SWANLAB_SAVE_DIR", str(tmp_path))
        monkeypatch.chdir(tmp_path)

        # 创建 root/config.yaml
        root_config = tmp_path / "config.yaml"
        root_config.write_text("api_key: root_key\nmode: offline")

        # 创建 pwd/.swanlab/config.yaml
        swanlab_dir = tmp_path / ".swanlab"
        swanlab_dir.mkdir()
        pwd_config = swanlab_dir / "config.yaml"
        pwd_config.write_text("api_key: pwd_key")

        settings = Settings()
        # pwd/.swanlab/config.yaml 优先级更高
        assert settings.api_key == "pwd_key"
        # mode 来自 root/config.yaml（pwd 配置未覆盖）
        assert settings.mode == "offline"

    def test_swanlab_yaml_over_pwd_config(self, tmp_path, monkeypatch):
        """测试当前目录 swanlab.yaml 优先级高于 pwd/.swanlab/config.yaml"""
        monkeypatch.chdir(tmp_path)

        # 创建 pwd/.swanlab/config.yaml
        swanlab_dir = tmp_path / ".swanlab"
        swanlab_dir.mkdir()
        pwd_config = swanlab_dir / "config.yaml"
        pwd_config.write_text("api_key: pwd_key\nmode: local")

        # 创建当前目录 swanlab.yaml
        local_yaml = tmp_path / "swanlab.yaml"
        local_yaml.write_text("api_key: local_yaml_key")

        settings = Settings()
        # swanlab.yaml 优先级更高
        assert settings.api_key == "local_yaml_key"
        # mode 来自 pwd/.swanlab/config.yaml（swanlab.yaml 未覆盖）
        assert settings.mode == "local"

    def test_root_config_yml_extension(self, tmp_path, monkeypatch):
        """测试 root/config.yml 也能被正确加载"""
        monkeypatch.setenv("SWANLAB_SAVE_DIR", str(tmp_path))
        config_file = tmp_path / "config.yml"
        config_file.write_text("api_key: yml_key")

        settings = Settings()
        assert settings.api_key == "yml_key"

    def test_pwd_config_yml_extension(self, tmp_path, monkeypatch):
        """测试 pwd/.swanlab/config.yml 也能被正确加载"""
        monkeypatch.chdir(tmp_path)
        swanlab_dir = tmp_path / ".swanlab"
        swanlab_dir.mkdir()
        config_file = swanlab_dir / "config.yml"
        config_file.write_text("api_key: yml_key")

        settings = Settings()
        assert settings.api_key == "yml_key"

    def test_root_config_not_exists(self, tmp_path, monkeypatch):
        """测试 root 目录下没有 config.yaml 时不影响正常加载"""
        monkeypatch.setenv("SWANLAB_SAVE_DIR", str(tmp_path))

        settings = Settings()
        # 应使用默认值
        assert settings.api_key is None
        assert settings.mode == "online"

    def test_pwd_config_not_exists(self, tmp_path, monkeypatch):
        """测试 pwd/.swanlab 目录不存在时不影响正常加载"""
        monkeypatch.chdir(tmp_path)

        settings = Settings()
        # 应使用默认值
        assert settings.api_key is None
        assert settings.mode == "online"


def test_merge_settings_dict_deep_update():
    """测试字典合并，确保深层嵌套不会被覆盖"""
    settings = Settings()

    # 仅修改 collect 下的 metadata，log_dir 应该保留
    settings.merge_settings({"probe": {"monitor": False}})

    assert settings.probe.monitor is False
    assert settings.probe.monitor_interval == 10
    assert settings.log_dir.name == "swanlog"


def test_merge_settings_object_exclude_unset(tmp_path, monkeypatch):
    """测试对象合并，确保未设置的默认值不会覆盖已有配置"""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("SWANLAB_API_KEY", "env_key")
    settings = Settings(api_key="current_key")
    assert settings.api_key == "current_key"

    # 用户只传入了 log_dir，没有设置 metadata 和 api_key
    monkeypatch.delenv("SWANLAB_API_KEY")
    new_settings = Settings(log_dir=Path("./new_log"))
    settings.merge_settings(new_settings)

    assert settings.log_dir.name == "new_log"  # 新配置生效
    assert settings.probe.monitor is True  # 原配置未被默认值 False 覆盖
    assert settings.api_key == "current_key"  # 原配置未被默认值 None 覆盖


def test_secrets_loading(tmp_path):
    """测试 K8s Secret 挂载文件读取"""
    secrets_dir = tmp_path / "secrets"
    secrets_dir.mkdir()
    (secrets_dir / "api_key").write_text("secret_from_k8s")

    # 通过继承临时覆写 secrets_dir 路径，避免修改全局环境变量
    class TestSettings(Settings):
        model_config = SettingsConfigDict(secrets_dir=str(secrets_dir))

    settings = TestSettings()
    assert settings.api_key == "secret_from_k8s"


def test_mode_validation():
    """测试 mode 字段的校验与转换"""
    s_default = Settings()
    assert s_default.mode == "online"

    s_online = Settings(mode="online")
    assert s_online.mode == "online"

    s_cloud_compat = Settings(mode="cloud")  # type: ignore
    assert s_cloud_compat.mode == "online"

    with pytest.raises(ValueError, match="Invalid mode: invalid, allowed values are"):
        Settings(mode="invalid")  # type: ignore


def test_url_resolution_logic(monkeypatch):
    """测试 api_host 和 web_host 的跨字段推导与路由/斜杠清理逻辑"""

    # 1. 默认情况：保持最新的默认值（无 /api 后缀）
    s_default = Settings()
    assert s_default.api_host == "https://api.swanlab.cn"
    assert s_default.web_host == "https://swanlab.cn"
    assert "web_host" not in s_default.__pydantic_fields_set__

    # 2. 仅自定义 api_host (带复杂路由)：自动清除路由，并顺便推导 web_host
    s_api = Settings(api_host="http://10.0.0.1:8080/api/v1/run/")
    assert s_api.api_host == "http://10.0.0.1:8080"
    assert s_api.web_host == "http://10.0.0.1:8080"
    assert "web_host" in s_api.__pydantic_fields_set__

    # 3. 仅自定义 api_host (未带协议头)：自动补全 https://，清除路由，并推导 web_host
    s_api_no_scheme = Settings(api_host="custom-api.com/api/")
    assert s_api_no_scheme.api_host == "https://custom-api.com"
    assert s_api_no_scheme.web_host == "https://custom-api.com"

    # 4. 两者都自定义：清理各自格式，互不覆盖
    # api_host 会被清除路由，web_host 会被清理末尾斜杠
    s_both = Settings(web_host="http://web.local/", api_host="http://api.local/v1/")
    assert s_both.api_host == "http://api.local"
    assert s_both.web_host == "http://web.local"

    # 5. 仅自定义 web_host：清理斜杠，api_host 依然保持全局默认
    s_web = Settings(web_host="http://192.168.1.10/")
    assert s_web.web_host == "http://192.168.1.10"
    assert s_web.api_host == "https://api.swanlab.cn"

    # 6. web_host 被设置为 api_host 的默认值：自动回退为 web_host 默认值，且不进入 fields_set
    s_invalid_web = Settings(web_host="api.swanlab.cn?test=1dsa")
    assert s_invalid_web.web_host == "https://swanlab.cn"
    assert "web_host" not in s_invalid_web.__pydantic_fields_set__

    # 7. 官方默认 host 的 http 形式统一转换为 https
    s_http_defaults = Settings(api_host="http://api.swanlab.cn/api", web_host="http://swanlab.cn/home")
    assert s_http_defaults.api_host == "https://api.swanlab.cn"
    assert s_http_defaults.web_host == "https://swanlab.cn"


def test_resolve_hosts():
    """测试 resolve_hosts 的推导与清理逻辑"""

    # 1. 两者都未提供 → (None, None, False)
    assert resolve_hosts() == (None, None, False)

    # 2. 仅 api_host：清理路由/补全协议，并推导 web_host
    api, web, web_is_set = resolve_hosts(api_host="http://10.0.0.1:8080/api/v1/run/")
    assert api == "http://10.0.0.1:8080"
    assert web == "http://10.0.0.1:8080"
    assert web_is_set is True

    # 3. 仅 api_host（无协议头）：补全 https
    api, web, web_is_set = resolve_hosts(api_host="custom-api.com/api/")
    assert api == "https://custom-api.com"
    assert web == "https://custom-api.com"
    assert web_is_set is True

    # 4. 两者都提供：各自清理，不推导
    api, web, web_is_set = resolve_hosts(api_host="http://api.local/v1/", web_host="http://web.local/")
    assert api == "http://api.local"
    assert web == "http://web.local"
    assert web_is_set is True

    # 5. 仅 web_host：清理并使用默认 api_host
    api, web, web_is_set = resolve_hosts(web_host="http://192.168.1.10/")
    assert api == "https://api.swanlab.cn"
    assert web == "http://192.168.1.10"
    assert web_is_set is True

    # 6. web_host 等于 api_host 默认值 → web_host 回退为官方默认值
    api, web, web_is_set = resolve_hosts(api_host="https://example.com", web_host="api.swanlab.cn?test=1dsa")
    assert api == "https://example.com"
    assert web == "https://swanlab.cn"
    assert web_is_set is False

    # 7. api_host 恰好为官方 api 默认值 → 推导官方 web_host
    api, web, web_is_set = resolve_hosts(api_host="api.swanlab.cn")
    assert api == "https://api.swanlab.cn"
    assert web == "https://swanlab.cn"
    assert web_is_set is False

    # 8. 官方默认 host 的 http 形式统一转换为 https
    api, web, web_is_set = resolve_hosts(api_host="http://api.swanlab.cn/api", web_host="http://swanlab.cn/home")
    assert api == "https://api.swanlab.cn"
    assert web == "https://swanlab.cn"
    assert web_is_set is True

    # 9. 空字符串报错
    with pytest.raises(ValueError, match="Host cannot be empty or whitespace"):
        resolve_hosts(api_host="   ", web_host="http://valid.com")
    with pytest.raises(ValueError, match="Host cannot be empty or whitespace"):
        resolve_hosts(api_host="http://valid.com", web_host="")


def test_url_env_resolution(monkeypatch):
    """测试环境变量注入时的 URL 路由清除与推导逻辑"""

    # 1. 仅通过环境变量注入 api_host (带复杂路由和斜杠)
    monkeypatch.delenv("SWANLAB_API_HOST", raising=False)
    monkeypatch.delenv("SWANLAB_WEB_HOST", raising=False)
    # 注意：如果你的 Settings 配置了 env_prefix="SWANLAB_"，这里应当是 SWANLAB_API_HOST
    monkeypatch.setenv("SWANLAB_API_HOST", "http://10.0.0.1:8080/api/v1/run/")

    s_env_api = Settings()
    # 验证：环境变量被正确读取，并且我们的 validate_urls 成功拦截并清洗了它
    assert s_env_api.api_host == "http://10.0.0.1:8080"
    assert s_env_api.web_host == "http://10.0.0.1:8080"

    # 清理环境变量，避免影响后续断言
    monkeypatch.delenv("SWANLAB_API_HOST", raising=False)

    # 2. 仅通过环境变量注入 web_host
    monkeypatch.setenv("SWANLAB_WEB_HOST", "http://env-web.local/")

    s_env_web = Settings()
    assert s_env_web.web_host == "http://env-web.local"
    assert s_env_web.api_host == "https://api.swanlab.cn"  # 保持默认不被推导

    monkeypatch.delenv("SWANLAB_WEB_HOST", raising=False)

    # 3. 测试优先级：代码显式传参 > 环境变量
    monkeypatch.setenv("SWANLAB_API_HOST", "http://env-api.local/api/")
    monkeypatch.setenv("SWANLAB_WEB_HOST", "http://env-web.local/")

    # 用户在代码里硬编码传入了 api_host
    s_mixed = Settings(api_host="http://code-api.local/api/v2/")

    # 验证：代码传参覆盖了 API_HOST 环境变量，且由于 API_HOST 的存在，
    # 我们配置的 WEB_HOST 环境变量被保留（清理了斜杠）
    assert s_mixed.api_host == "http://code-api.local"
    assert s_mixed.web_host == "http://env-web.local"


def test_core_section_rule_env(monkeypatch):
    """测试 core section rule 可通过新版 Settings 环境变量注入"""
    monkeypatch.setenv("SWANLAB_CORE_SECTION_RULE", "-1")

    settings = Settings()

    assert settings.core.section_rule == -1


def test_legacy_section_rule_idx_env(monkeypatch):
    """测试旧版 section rule idx 环境变量兼容读取"""
    monkeypatch.setenv("SWANLAB_SECTION_RULE_IDX", "1")

    settings = Settings()

    assert settings.core.section_rule == 1


def test_core_section_rule_env_overrides_legacy(monkeypatch):
    """测试新版 core section rule 环境变量优先于旧版环境变量"""
    monkeypatch.setenv("SWANLAB_CORE_SECTION_RULE", "-1")
    monkeypatch.setenv("SWANLAB_SECTION_RULE_IDX", "1")

    settings = Settings()

    assert settings.core.section_rule == -1


class TestSkipStore:
    """core.skip_store 校验矩阵：仅 online 模式合法"""

    def test_default_false(self):
        assert Settings().core.skip_store is False

    def test_online_true_passes(self):
        settings = Settings(mode="online", core=Settings.Core(skip_store=True))
        assert settings.core.skip_store is True

    def test_legacy_cloud_alias_with_true_passes(self):
        """历史 mode="cloud" 先归一化为 online，skip_store 校验必须兼容。"""
        settings = Settings(mode="cloud", core=Settings.Core(skip_store=True))  # type: ignore
        assert settings.mode == "online"
        assert settings.core.skip_store is True

    @pytest.mark.parametrize("mode", ["local", "offline", "disabled"])
    def test_non_online_true_raises(self, mode):
        with pytest.raises(ValidationError):
            Settings(mode=mode, core=Settings.Core(skip_store=True))

    def test_env_var_enables(self, monkeypatch):
        monkeypatch.setenv("SWANLAB_CORE_SKIP_STORE", "true")
        assert Settings().core.skip_store is True

    def test_global_env_with_offline_raises(self, monkeypatch):
        """全局设 True 后 init(mode="offline") 的最终组合仍被拦截。"""
        monkeypatch.setenv("SWANLAB_CORE_SKIP_STORE", "true")
        with pytest.raises(ValidationError):
            Settings(mode="offline")

    def test_merge_downgrade_raises(self):
        """merge_settings 重建实例会重跑校验，交互降级路径被拦截。"""
        settings = Settings(mode="online", core=Settings.Core(skip_store=True))
        with pytest.raises(ValidationError):
            settings.merge_settings({"mode": "offline"})

    def test_to_core_proto_passthrough(self, tmp_path):
        settings = Settings(
            mode="online",
            core=Settings.Core(skip_store=True),
            api_key="secret",
            api_host="https://api.example.com",
            web_host="https://example.com",
        )
        proto = settings.to_core_proto(run_id="r1", run_dir=tmp_path)
        assert proto.skip_store is True
        assert proto.api_key == "secret"
        assert proto.api_host == "https://api.example.com"
        assert proto.web_host == "https://example.com"

    def test_to_core_proto_maps_mode(self, tmp_path):
        from swanlab.proto.swanlab.settings.core.v1.core_pb2 import CoreMode

        cases = {
            "online": CoreMode.CORE_MODE_ONLINE,
            "local": CoreMode.CORE_MODE_LOCAL,
            "offline": CoreMode.CORE_MODE_OFFLINE,
            "disabled": CoreMode.CORE_MODE_DISABLED,
        }
        for mode, expected in cases.items():
            proto = Settings(mode=cast(ModeType, mode)).to_core_proto(run_id="r1", run_dir=tmp_path)
            assert proto.mode == expected

    def test_to_core_proto_core_tuning(self, tmp_path):
        settings = Settings(
            mode="online",
            core=Settings.Core(
                upload_budget_records=50,
                upload_budget_bytes=1024,
                health_probe_interval=1.5,
                health_probe_timeout=0.75,
                health_degrade_threshold=5,
                health_recover_threshold=4,
            ),
        )
        proto = settings.to_core_proto(run_id="r1", run_dir=tmp_path)
        assert proto.upload_budget_records == 50
        assert proto.upload_budget_bytes == 1024
        assert proto.health_probe_interval == 1.5
        assert proto.health_probe_timeout == 0.75
        assert proto.health_degrade_threshold == 5
        assert proto.health_recover_threshold == 4

    def test_to_core_proto_health_defaults(self, tmp_path):
        proto = Settings(mode="online").to_core_proto(run_id="r1", run_dir=tmp_path)
        assert proto.upload_budget_records == 50_000
        assert proto.upload_budget_bytes == 128 * 1024 * 1024
        assert proto.health_probe_interval == 5.0
        assert proto.health_probe_timeout == 2.0
        assert proto.health_degrade_threshold == 3
        assert proto.health_recover_threshold == 2

        unlimited = Settings(
            mode="online",
            core=Settings.Core(upload_budget_records=0, upload_budget_bytes=0),
        ).to_core_proto(run_id="r1", run_dir=tmp_path)
        assert unlimited.upload_budget_records == 0
        assert unlimited.upload_budget_bytes == 0

    def test_to_core_proto_recover_online(self, tmp_path):
        assert "recover_online" not in Settings.Core.model_fields

        default_proto = Settings(mode="online").to_core_proto(run_id="r1", run_dir=tmp_path)
        assert default_proto.recover_online is False

        online_recover = Settings(mode="online").to_core_proto(run_id="r1", run_dir=tmp_path, recover_online=True)
        assert online_recover.recover_online is True

        for non_online in ("offline", "local", "disabled"):
            proto = Settings(mode=cast(ModeType, non_online)).to_core_proto(
                run_id="r1", run_dir=tmp_path, recover_online=True
            )
            assert proto.recover_online is False

    def test_core_detach_and_idle_timeout_defaults_and_env(self, monkeypatch):
        default_settings = Settings(mode="online")
        # detach=None 表示未显式设置，交由 run.parallel 决定；idle_timeout 默认 30.0s
        assert default_settings.core.detach is None
        assert default_settings.core.idle_timeout == 30.0

        monkeypatch.setenv("SWANLAB_CORE_DETACH", "true")
        monkeypatch.setenv("SWANLAB_CORE_IDLE_TIMEOUT", "2.5")
        env_settings = Settings(mode="online")
        assert env_settings.core.detach is True
        assert env_settings.core.idle_timeout == 2.5

        monkeypatch.setenv("SWANLAB_CORE_IDLE_TIMEOUT", "0")
        assert Settings(mode="online").core.idle_timeout == 0.0

        monkeypatch.setenv("SWANLAB_CORE_DETACH", "false")
        assert Settings(mode="online").core.detach is False

        with pytest.raises(ValidationError):
            Settings(mode="online", core=Settings.Core(idle_timeout=-1.0))

    def test_parallel_shared_does_not_force_detach_setting(self):
        """parallel 只提供 detach 的默认选择，不写回 settings，便于显式覆盖。"""
        settings = Settings(mode="online")
        settings.merge_settings({"run": {"parallel": "shared"}})
        assert settings.core.detach is None
        assert settings.core.idle_timeout == 30.0


class TestMediaMaxSize:
    """core.media_max_size 默认 50 MiB，可配 10–500 MiB"""

    MIB = 1024**2

    def test_default(self):
        assert Settings().core.media_max_size == 50 * self.MIB

    @pytest.mark.parametrize("size", [10 * 1024**2, 500 * 1024**2])
    def test_bounds_inclusive(self, size):
        assert Settings(core=Settings.Core(media_max_size=size)).core.media_max_size == size

    @pytest.mark.parametrize("size", [10 * 1024**2 - 1, 500 * 1024**2 + 1])
    def test_out_of_range_raises(self, size):
        with pytest.raises(ValidationError):
            Settings(core=Settings.Core(media_max_size=size))

    def test_env_var_override(self, monkeypatch):
        monkeypatch.setenv("SWANLAB_CORE_MEDIA_MAX_SIZE", str(20 * 1024**2))
        assert Settings().core.media_max_size == 20 * 1024**2


@pytest.fixture
def netrc_file(tmp_path, monkeypatch):
    """
    预先准备 .netrc 文件的测试固件。
    将 SWANLAB_SAVE_DIR 环境变量指向 tmp_path，使得 Settings.root 解析到这里。
    返回 .netrc 的 Path 对象以便测试用例写入内容。
    """
    monkeypatch.setenv("SWANLAB_SAVE_DIR", str(tmp_path))
    nrc_path = tmp_path / ".netrc"
    return nrc_path


class TestNetrcFallback:
    """测试 Settings 基于 .netrc 的兜底加载逻辑"""

    def test_netrc_fallback_basic(self, netrc_file):
        """测试正常情况下的兜底读取和格式推导"""
        # machine -> api_host, login -> web_host, password -> api_key
        netrc_file.write_text("machine api.custom.com login web.custom.com password secret_token\n")

        settings = Settings()

        # 验证读取与自动补全 scheme
        assert settings.api_host == "https://api.custom.com"
        assert settings.web_host == "https://web.custom.com"
        assert settings.api_key == "secret_token"

    def test_netrc_fallback_priority(self, netrc_file, monkeypatch):
        """测试优先级：显式传参 > 环境变量 > .netrc 兜底"""
        netrc_file.write_text("machine api.custom.com login web.custom.com password secret_token\n")

        # 1. api_key 被显式传入时，整个 netrc 回填被跳过
        settings_explicit_key = Settings(api_key="explicit_token")
        assert settings_explicit_key.api_key == "explicit_token"
        assert settings_explicit_key.api_host == "https://api.swanlab.cn"  # 默认值，netrc 未回填
        assert settings_explicit_key.web_host == "https://swanlab.cn"  # 默认值，netrc 未回填

        # 2. 环境变量设置 web_host，api_key 未设置，netrc 仍可回填 api_key 和 api_host
        monkeypatch.setenv("SWANLAB_WEB_HOST", "http://env-web.local")
        settings_env_web = Settings()
        assert settings_env_web.api_key == "secret_token"  # netrc 兜底
        assert settings_env_web.api_host == "https://api.custom.com"  # netrc 兜底
        assert settings_env_web.web_host == "http://env-web.local"  # 环境变量优先

    def test_netrc_api_host_mismatch_skips(self, netrc_file, monkeypatch):
        """测试显式设置的 api_host 与 netrc 中不一致时，跳过整个 netrc 回填"""
        netrc_file.write_text("machine api.custom.com login web.custom.com password secret_token\n")

        # 用户显式指定了不同的 api_host，不应使用 netrc 中的凭证
        settings = Settings(api_host="https://api.other.com")

        assert settings.api_key is None  # netrc 凭证被跳过
        assert settings.api_host == "https://api.other.com"  # 用户显式值
        assert settings.web_host == "https://api.other.com"  # 由 validate_hosts 推导，非 netrc

    def test_netrc_empty_or_corrupted(self, netrc_file):
        """测试 netrc 文件为空或格式损坏时，不阻断流程且使用默认值"""
        # 1. 损坏的文件格式
        netrc_file.write_text("invalid garbage data...")
        settings_corrupted = Settings()
        assert settings_corrupted.api_host == "https://api.swanlab.cn"  # 保持默认
        assert settings_corrupted.api_key is None

        # 2. 文件存在但没有任何 host
        netrc_file.write_text("")
        settings_empty = Settings()
        assert settings_empty.api_host == "https://api.swanlab.cn"
        assert settings_empty.api_key is None

    def test_netrc_merge_settings_sync(self, netrc_file):
        """测试 netrc 兜底的字段是否被正确加入 fields_set，防止 merge_settings 时丢失"""
        netrc_file.write_text("machine api.sync.com login web.sync.com password sync_token\n")

        settings = Settings()
        assert settings.api_key == "sync_token"
        assert "api_key" in settings.__pydantic_fields_set__

        # 执行 merge_settings 更新毫不相干的字段
        settings.merge_settings({"debug": True})

        # 验证 netrc 读取进来的属性没有因为 merge (exclude_unset=True) 而丢失
        assert settings.api_key == "sync_token"
        assert settings.api_host == "https://api.sync.com"
        assert settings.mode == "online"

    def test_netrc_credentials_log_redacts_api_key(self, netrc_file, monkeypatch):
        """API key must never appear in debug logs when credentials are loaded from .netrc."""
        secret = "super_secret_api_key_should_not_leak"
        netrc_file.write_text(
            f"machine api.redact.com login web.redact.com password {secret}\n"
        )
        monkeypatch.setenv("SWANLAB_DEBUG", "true")

        # Reload helper.DEBUG which is read at import time for some paths;
        # console.debug also checks helper.DEBUG at call time.
        from swanlab.sdk.internal.pkg import helper, console

        monkeypatch.setattr(helper, "DEBUG", True)

        messages = []

        def capture_debug(*args, **kwargs):
            messages.append(" ".join(str(a) for a in args))

        monkeypatch.setattr(console, "debug", capture_debug)

        settings = Settings()
        assert settings.api_key == secret

        joined = "\n".join(messages)
        assert secret not in joined
        assert "REDACTED" in joined or "***" in joined
        assert "api.redact.com" in joined or "None" not in joined


def test_directory_validators(tmp_path, monkeypatch):
    """测试 root 和 log_dir 的路径校验逻辑：如果存在，必须是文件夹"""

    # 1. 正常情况：路径存在且是文件夹
    valid_log = tmp_path / "valid_log"
    valid_log.mkdir()

    # 正常初始化，不抛异常
    s_valid = Settings(log_dir=valid_log)
    assert s_valid.log_dir == valid_log

    # 2. 异常情况：root 存在但是个文件
    invalid_root = tmp_path / "invalid_root.txt"
    monkeypatch.setenv("SWANLAB_ROOT", str(invalid_root))
    invalid_root.write_text("dummy file content")

    with pytest.raises(ValueError, match="exists but is not a directory"):
        Settings()

    # 3. 异常情况：log_dir 存在但是个文件
    invalid_log = tmp_path / "invalid_log.txt"
    invalid_log.write_text("dummy file content")

    with pytest.raises(ValueError, match="exists but is not a directory"):
        Settings(log_dir=invalid_log)


def test_directory_validators_with_merge(tmp_path):
    """测试通过 merge_settings 传入异常路径时的表现"""
    settings = Settings()

    invalid_path = tmp_path / "invalid_merge.txt"
    invalid_path.write_text("dummy")

    # merge_settings 内部也应该触发一样的校验逻辑
    with pytest.raises(ValueError, match="exists but is not a directory"):
        settings.merge_settings({"log_dir": invalid_path})


class TestToYaml:
    """测试 Settings.to_yaml 方法"""

    def test_to_yaml_all_fields(self):
        """测试不传入参数时输出所有字段"""
        settings = Settings()
        yaml_str = settings.to_yaml()

        assert "mode:" in yaml_str
        assert "api_key:" in yaml_str
        assert "probe:" in yaml_str
        assert "core:" in yaml_str

    def test_to_yaml_single_field(self):
        """测试传入单个字段名"""
        settings = Settings()
        yaml_str = settings.to_yaml("mode")

        assert yaml_str.strip() == "mode: online"

    def test_to_yaml_multiple_fields(self):
        """测试传入多个字段名"""
        settings = Settings()
        yaml_str = settings.to_yaml("mode", "api_key")

        assert "mode: online" in yaml_str
        assert "api_key:" in yaml_str
        assert "root:" not in yaml_str

    def test_to_yaml_nested_field(self):
        """测试传入嵌套字段名"""
        settings = Settings()
        yaml_str = settings.to_yaml("core.record_batch")

        assert "core:" in yaml_str
        assert "record_batch:" in yaml_str
        assert "mode:" not in yaml_str

    def test_to_yaml_multiple_nested_fields(self):
        """测试传入多个嵌套字段名，同一父节点应合并"""
        settings = Settings()
        yaml_str = settings.to_yaml("core.record_batch", "core.record_interval")

        assert "core:" in yaml_str
        assert "record_batch:" in yaml_str
        assert "record_interval:" in yaml_str
        assert "mode:" not in yaml_str

    def test_to_yaml_nonexistent_field(self):
        """测试传入不存在的字段名应被忽略"""
        settings = Settings()
        yaml_str = settings.to_yaml("nonexistent_field")

        assert yaml_str.strip() == "{}"

    def test_to_yaml_mixed_existence(self):
        """测试同时传入存在和不存在的字段"""
        settings = Settings()
        yaml_str = settings.to_yaml("mode", "nonexistent_field")

        assert "mode: online" in yaml_str
        assert "nonexistent_field" not in yaml_str

    def test_to_yaml_nested_parent_and_child(self):
        """测试同时传入父节点和子节点"""
        settings = Settings()
        yaml_str = settings.to_yaml("core", "probe.monitor")

        assert "core:" in yaml_str
        assert "probe:" in yaml_str
        assert "monitor:" in yaml_str


class TestSaveToYaml:
    """测试 Settings.save_to_yaml 方法"""

    def test_save_to_yaml_new_file(self, tmp_path):
        """测试保存到新文件"""
        settings = Settings(mode="offline", api_key="test_key")
        target_dir = tmp_path / "config_dir"

        file_path = settings.save_to_yaml(target_dir, "mode", "api_key")

        assert file_path.exists()
        assert file_path.name == "config.yaml"
        content = file_path.read_text()
        assert "mode: offline" in content
        assert "api_key: test_key" in content

    def test_save_to_yaml_merge_existing(self, tmp_path):
        """测试合并到已存在的 config.yaml"""
        target_dir = tmp_path / "config_dir"
        target_dir.mkdir()
        existing_file = target_dir / "config.yaml"
        existing_file.write_text("existing_field: old_value\nmode: online")

        settings = Settings(api_key="new_key")
        file_path = settings.save_to_yaml(target_dir, "api_key", "mode")

        content = file_path.read_text()
        assert "existing_field: old_value" in content
        assert "api_key: new_key" in content
        assert "mode: online" in content

    def test_save_to_yaml_overwrite_existing(self, tmp_path):
        """测试 merge=False 时覆盖已存在文件"""
        target_dir = tmp_path / "config_dir"
        target_dir.mkdir()
        existing_file = target_dir / "config.yaml"
        existing_file.write_text("existing_field: old_value\nmode: online")

        settings = Settings(api_key="new_key")
        file_path = settings.save_to_yaml(target_dir, "api_key", merge=False)

        content = file_path.read_text()
        assert "existing_field" not in content
        assert "api_key: new_key" in content

    def test_save_to_yaml_nested_fields(self, tmp_path):
        """测试保存嵌套字段"""
        settings = Settings()
        target_dir = tmp_path / "config_dir"

        file_path = settings.save_to_yaml(target_dir, "core.record_batch")

        content = file_path.read_text()
        assert "core:" in content
        assert "record_batch:" in content
        assert "mode:" not in content

    def test_save_to_yaml_creates_directory(self, tmp_path):
        """测试自动创建不存在的目录"""
        settings = Settings()
        target_dir = tmp_path / "nested" / "config_dir"

        assert not target_dir.exists()
        file_path = settings.save_to_yaml(target_dir, "mode")

        assert target_dir.exists()
        assert file_path.exists()


def test_settings_raises_on_bad_env(monkeypatch):
    """正常构造 Settings() 在环境变量非法时照常抛 ValidationError

    这是 swanlab.init() 新建 Settings() 的行为：错误不在 import 期间抛，而在使用时抛。
    """
    monkeypatch.setenv("SWANLAB_MODE", "bogus")

    with pytest.raises(ValidationError):
        Settings()


class TestEnvQuoteStripping:
    """测试环境变量值首尾成对引号的智能剥离。"""

    def test_double_quotes_stripped(self, monkeypatch):
        """双引号包裹的值应被剥离"""
        monkeypatch.setenv("SWANLAB_API_KEY", '"env_key"')
        settings = Settings()
        assert settings.api_key == "env_key"

    def test_single_quotes_stripped(self, monkeypatch):
        """单引号包裹的值应被剥离"""
        monkeypatch.setenv("SWANLAB_API_KEY", "'env_key'")
        settings = Settings()
        assert settings.api_key == "env_key"

    def test_no_quotes_unchanged(self, monkeypatch):
        """无引号的值不受影响"""
        monkeypatch.setenv("SWANLAB_API_KEY", "env_key")
        settings = Settings()
        assert settings.api_key == "env_key"

    def test_mismatched_quotes_unchanged(self, monkeypatch):
        """首尾引号不匹配时不应剥离"""
        monkeypatch.setenv("SWANLAB_API_KEY", "\"env_key'")
        settings = Settings()
        assert settings.api_key == "\"env_key'"

    def test_single_sided_quote_unchanged(self, monkeypatch):
        """仅单侧带引号时不应剥离"""
        monkeypatch.setenv("SWANLAB_API_KEY", '"env_key')
        settings = Settings()
        assert settings.api_key == '"env_key'

    def test_nested_field_with_quotes(self, monkeypatch):
        """嵌套字段环境变量带引号时应正确剥离并解析"""
        monkeypatch.setenv("SWANLAB_CORE_SECTION_RULE", '"-1"')
        settings = Settings()
        assert settings.core.section_rule == -1

    def test_bool_field_with_quotes(self, monkeypatch):
        """布尔类型字段带引号时应正确剥离并解析"""
        monkeypatch.setenv("SWANLAB_PROBE_MONITOR", '"false"')
        settings = Settings()
        assert settings.probe.monitor is False

    def test_url_field_with_quotes(self, monkeypatch):
        """URL 字段带引号时应正确剥离并解析"""
        monkeypatch.setenv("SWANLAB_API_HOST", '"http://10.0.0.1:8080"')
        settings = Settings()
        assert settings.api_host == "http://10.0.0.1:8080"

    def test_empty_quoted_string(self, monkeypatch):
        """空引号剥离后为空字符串"""
        monkeypatch.setenv("SWANLAB_API_KEY", '""')
        settings = Settings()
        assert settings.api_key == ""

    def test_mode_with_quotes(self, monkeypatch):
        """mode 字段带引号时应正确剥离"""
        monkeypatch.setenv("SWANLAB_MODE", '"offline"')
        settings = Settings()
        assert settings.mode == "offline"


class TestLegacyEnvQuoteStripping:
    """测试遗留命名环境变量（default_factory 直接读取 os.environ）的成对引号剥离。"""

    def test_workspace_with_quotes(self, monkeypatch):
        """带引号的 SWANLAB_WORKSPACE 不再导致 ValidationError"""
        monkeypatch.setenv("SWANLAB_WORKSPACE", '"myws"')
        settings = Settings()
        assert settings.project.workspace == "myws"

    def test_exp_color_with_quotes(self, monkeypatch):
        """带引号的 SWANLAB_EXP_COLOR 不再导致 ValidationError"""
        monkeypatch.setenv("SWANLAB_EXP_COLOR", '"#ff0000"')
        settings = Settings()
        assert settings.experiment.color == "#ff0000"

    def test_run_id_with_quotes(self, monkeypatch):
        """带引号的 SWANLAB_RUN_ID 不再导致 ValidationError"""
        monkeypatch.setenv("SWANLAB_RUN_ID", '"run123"')
        settings = Settings()
        assert settings.run.id == "run123"

    def test_section_rule_idx_with_quotes(self, monkeypatch):
        """带引号的 SWANLAB_SECTION_RULE_IDX 不再导致 ValidationError"""
        monkeypatch.setenv("SWANLAB_SECTION_RULE_IDX", '"-1"')
        settings = Settings()
        assert settings.core.section_rule == -1

    def test_int_integration_fields_with_quotes(self, monkeypatch):
        """带引号的数值型集成环境变量不再导致 ValidationError"""
        monkeypatch.setenv("SWANLAB_WEBHOOK_TIMEOUT", '"10"')
        monkeypatch.setenv("SWANLAB_DASHBOARD_PORT", '"8080"')
        settings = Settings()
        assert settings.integration.webhook.timeout == 10
        assert settings.integration.dashboard.port == 8080

    @pytest.mark.parametrize(
        "env_key, field_getter, expected",
        [
            ("SWANLAB_EXP_NAME", lambda s: s.experiment.name, "myexp"),
            ("SWANLAB_DESCRIPTION", lambda s: s.experiment.description, "desc"),
            ("SWANLAB_GROUP", lambda s: s.experiment.group, "g1"),
            ("SWANLAB_JOB_TYPE", lambda s: s.experiment.job_type, "jt"),
            ("SWANLAB_TAGS", lambda s: s.experiment.tags, ["t1"]),
            ("SWANLAB_WEBHOOK", lambda s: s.integration.webhook.url, "https://example.com/hook"),
            ("SWANLAB_DASHBOARD_HOST", lambda s: s.integration.dashboard.host, "0.0.0.0"),
        ],
    )
    def test_string_fields_no_quote_leak(self, monkeypatch, env_key, field_getter, expected):
        """字符串型遗留环境变量剥离后不携带字面引号"""
        monkeypatch.setenv(env_key, f'"{expected}"' if env_key != "SWANLAB_TAGS" else '"t1"')
        settings = Settings()
        assert field_getter(settings) == expected

    def test_public_with_quotes(self, monkeypatch):
        """带引号的布尔型 SWANLAB_PUBLIC 正确解析为 True"""
        monkeypatch.setenv("SWANLAB_PUBLIC", '"true"')
        settings = Settings()
        assert settings.project.public is True

    def test_resume_with_quotes(self, monkeypatch):
        """带引号的 SWANLAB_RESUME 正确解析而非静默回退 never"""
        monkeypatch.setenv("SWANLAB_RESUME", '"must"')
        settings = Settings()
        assert settings.run.resume == "must"

    def test_proj_name_stripped_before_validation(self, monkeypatch):
        """带引号的合法 SWANLAB_PROJ_NAME 剥离后恢复，而非静默回退默认项目名"""
        monkeypatch.setenv("SWANLAB_PROJ_NAME", '"valid-project"')
        settings = Settings()
        assert settings.project.name == "valid-project"

    def test_proj_name_invalid_after_strip(self, monkeypatch):
        """剥离后仍非法的 SWANLAB_PROJ_NAME 保持警告并回退 None"""
        monkeypatch.setenv("SWANLAB_PROJ_NAME", '"bad name"')
        settings = Settings()
        assert settings.project.name is None

    def test_mismatched_quotes_unchanged_legacy(self, monkeypatch):
        """不匹配引号的遗留环境变量值原样保留"""
        monkeypatch.setenv("SWANLAB_EXP_NAME", "\"myexp'")
        settings = Settings()
        assert settings.experiment.name == "\"myexp'"


def _run_import_subprocess(
    env_overrides: Optional[dict] = None, cwd: Optional[Path] = None, script: str = "import swanlab; print('IMPORT_OK')"
) -> subprocess.CompletedProcess:
    """以子进程运行真实 import 路径，返回完成结果。

    构造干净基线环境（剔除继承到的所有 SWANLAB_ 变量），再叠加本次用例所需变量，
    确保端到端行为仅受 env_overrides 控制，不受宿主测试进程污染。
    """
    clean_env = {k: v for k, v in os.environ.items() if not k.startswith("SWANLAB_")}
    if env_overrides:
        clean_env.update({str(k): str(v) for k, v in env_overrides.items()})
    return subprocess.run(
        [sys.executable, "-c", script],
        env=clean_env,
        cwd=str(cwd) if cwd else None,
        capture_output=True,
        text=True,
        timeout=30,
    )


class TestDeferredSettingsLoading:
    """端到端验证 import 不加载配置，首次消费配置时才进行校验。"""

    def test_import_survives_bad_mode(self):
        """坏的 SWANLAB_MODE 不应阻断 import。"""
        result = _run_import_subprocess({"SWANLAB_MODE": "bogus"})
        assert result.returncode == 0, result.stdout + result.stderr
        assert "IMPORT_OK" in result.stdout

    def test_import_survives_malformed_yaml(self, tmp_path):
        """YAML 语法错误应延迟到配置被消费时抛出。"""
        (tmp_path / "swanlab.yaml").write_text("mode: [unclosed")
        result = _run_import_subprocess(
            cwd=tmp_path,
            script=(
                "import swanlab\n"
                "print('IMPORT_OK')\n"
                "from swanlab.sdk.internal.settings import create_settings\n"
                "try:\n"
                "    create_settings()\n"
                "except Exception as e:\n"
                "    print('SETTINGS_ERROR=' + type(e).__name__)"
            ),
        )
        assert result.returncode == 0, result.stdout + result.stderr
        assert "IMPORT_OK" in result.stdout
        assert "SETTINGS_ERROR=ParserError" in result.stdout

    def test_import_survives_bad_logdir(self, tmp_path):
        """坏的 SWANLAB_LOGDIR（指向已存在的非目录文件）不应阻断 import"""
        bad_file = tmp_path / "not-a-dir"
        bad_file.write_text("x")
        result = _run_import_subprocess({"SWANLAB_LOGDIR": str(bad_file)})
        assert result.returncode == 0, result.stdout + result.stderr
        assert "IMPORT_OK" in result.stdout

    def test_import_survives_bad_root(self, tmp_path):
        """坏的 SWANLAB_ROOT（指向已存在的非目录文件）不应阻断 import"""
        bad_file = tmp_path / "not-a-dir"
        bad_file.write_text("x")
        result = _run_import_subprocess({"SWANLAB_ROOT": str(bad_file)})
        assert result.returncode == 0, result.stdout + result.stderr
        assert "IMPORT_OK" in result.stdout

    @pytest.mark.parametrize("env_name", ["SWANLAB_SECTION_RULE_IDX", "SWANLAB_WEBHOOK_TIMEOUT"])
    def test_import_survives_bad_legacy_nested_env(self, env_name):
        """子模块中的非法旧版环境变量也不应在 import 时求值。"""
        result = _run_import_subprocess({env_name: "not-an-integer"})
        assert result.returncode == 0, result.stdout + result.stderr
        assert "IMPORT_OK" in result.stdout

    def test_create_settings_raises_after_import(self):
        """配置错误应在 create_settings() 时抛出。"""
        result = _run_import_subprocess(
            {"SWANLAB_MODE": "bogus"},
            script=(
                "import swanlab\n"
                "from swanlab.sdk.internal.settings import create_settings\n"
                "try:\n"
                "    create_settings()\n"
                "    print('NO_RAISE')\n"
                "except Exception as e:\n"
                "    print('RAISED=' + type(e).__name__)"
            ),
        )
        assert result.returncode == 0, result.stdout + result.stderr
        assert "RAISED=ValidationError" in result.stdout
        assert "NO_RAISE" not in result.stdout

    def test_fixed_config_works_without_restart(self):
        """import 后修复配置即可继续使用，无需重启进程。"""
        result = _run_import_subprocess(
            {"SWANLAB_MODE": "bogus"},
            script=(
                "import os\n"
                "import swanlab\n"
                "os.environ.pop('SWANLAB_MODE')\n"
                "try:\n"
                "    run = swanlab.init(mode='disabled')\n"
                "    run.finish()\n"
                "    print('INIT_OK')\n"
                "except Exception as e:\n"
                "    print('RAISED=' + type(e).__name__ + ':' + str(e))"
            ),
        )
        assert result.returncode == 0, result.stdout + result.stderr
        assert "INIT_OK" in result.stdout
        assert "RAISED=" not in result.stdout


def test_on_online_error_defaults_to_offline(monkeypatch):
    monkeypatch.delenv("SWANLAB_ON_ONLINE_ERROR", raising=False)
    assert Settings().on_online_error == "offline"


def test_on_online_error_reads_env(monkeypatch):
    monkeypatch.setenv("SWANLAB_ON_ONLINE_ERROR", "raise")
    assert Settings().on_online_error == "raise"


def test_on_online_error_accepts_disabled(monkeypatch):
    monkeypatch.setenv("SWANLAB_ON_ONLINE_ERROR", "disabled")
    assert Settings().on_online_error == "disabled"


def test_on_online_error_rejects_invalid_value(monkeypatch):
    monkeypatch.setenv("SWANLAB_ON_ONLINE_ERROR", "invalid")
    with pytest.raises(ValidationError):
        Settings()
