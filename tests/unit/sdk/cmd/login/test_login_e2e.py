"""
@author: cunyue
@file: test_login_e2e.py
@time: 2026/3/14
@description: 测试 SwanLab 登录流程 (E2E)
"""

import pytest
import requests
import responses

import swanlab
from swanlab.exceptions import AuthenticationError
from swanlab.sdk.cmd.login import login, login_cli, login_raw
from swanlab.sdk.internal.core_python import client
from swanlab.sdk.internal.pkg import console, nrc
from swanlab.sdk.internal.settings import Settings, create_settings, set_global_settings


def make_login_resp(**overrides) -> dict:
    return {
        "sid": "mock_sid",
        "expiredAt": "2099-12-31T23:59:59.000Z",
        "userInfo": {"username": "mock_user", "name": "Mock User"},
        **overrides,
    }


class TestLoginE2E:
    @staticmethod
    def _reinit_settings():
        """重新从环境变量、.netrc 等来源初始化全局配置，模拟新会话启动。"""
        set_global_settings(Settings())

    @staticmethod
    def _save_netrc(host: str, key: str):
        """将凭证写入 .netrc 并重新初始化 settings，模拟上次会话保存、新会话加载的完整流程。"""
        nrc_path = Settings.get_user_config_dir() / ".netrc"
        nrc_path.parent.mkdir(parents=True, exist_ok=True)
        nrc.write(nrc_path, api_host=host, web_host=host, api_key=key)
        TestLoginE2E._reinit_settings()

    @responses.activate
    def test_login_host_cleaning(self):
        """测试：传入不规范的 host 时，SDK 应自动清洗（补全协议、去除路径和 query）"""
        messy_host = "  10.0.0.1:8080/api/v1/?token=123  "
        expected_clean_host = "https://10.0.0.1:8080"
        api_key = "test-key"

        responses.add(
            responses.POST,
            f"{expected_clean_host}/api/login/api_key",
            json=make_login_resp(),
            status=200,
        )

        result = login(api_key=api_key, host=messy_host)

        assert result is True
        assert create_settings().api_host == expected_clean_host
        assert create_settings().web_host == expected_clean_host

    @responses.activate
    def test_login_official_host_protection(self):
        """测试：传入官方 api_host 时，不应错误覆盖 web_host"""
        official_host = "api.swanlab.cn"
        expected_api_host = "https://api.swanlab.cn"
        api_key = "test-key"

        responses.add(
            responses.POST,
            f"{expected_api_host}/api/login/api_key",
            json=make_login_resp(),
            status=200,
        )

        assert create_settings().web_host == "https://swanlab.cn"

        result = login(api_key=api_key, host=official_host, relogin=True)

        assert result is True
        assert create_settings().api_host == expected_api_host
        # 官方 web_host 不得被 api 子域名覆盖
        assert create_settings().web_host == "https://swanlab.cn"

    @responses.activate
    def test_login_skip_if_already_logged_in(self):
        """测试：如果已经登录且没有强制 relogin，无论是否传入入参，应直接跳过并返回 True"""
        responses.add(
            responses.POST,
            "https://api.swanlab.cn/api/login/api_key",
            json=make_login_resp(),
            status=200,
        )
        login(api_key="first-key")
        assert client.exists()

        # 第二次调用不带 relogin=True，应直接跳过，不再发起网络请求
        result = login(relogin=False)
        assert result is True
        assert len(responses.calls) == 1

    def test_login_block_if_run_active(self):
        """测试：如果 SwanLab Run 正在运行，不允许登录"""
        from swanlab.sdk.cmd.init import init
        from swanlab.sdk.internal.run import has_run

        # 先创建一个真实的 run
        init(mode="disabled")
        assert has_run()

        # 尝试登录应该抛出异常
        with pytest.raises(RuntimeError, match="`swanlab.login` requires no active Run"):
            login(api_key="some_key")

    @responses.activate
    def test_login_success_with_explicit_key(self):
        """测试：显式传入 API Key 并成功完成网络请求登录"""
        api_key = "test-explicit-key"

        responses.add(
            responses.POST,
            "https://api.swanlab.cn/api/login/api_key",
            json=make_login_resp(user="mock_user"),
            status=200,
        )

        result = login(api_key=api_key, save=False)

        assert result is True
        assert create_settings().api_key == api_key
        assert len(responses.calls) == 1
        assert responses.calls[0].request.headers["authorization"] == api_key
        assert client.exists()

    @responses.activate
    def test_login_with_save(self):
        """测试：显式传入 API Key 并测试凭证保存 (save=True)"""
        api_key = "test-save-key"

        responses.add(
            responses.POST,
            "https://fake.swanlab.cn/api/login/api_key",
            json=make_login_resp(user="mock_user"),
            status=200,
        )

        result = login(api_key=api_key, host="fake.swanlab.cn", save=True)

        assert create_settings().web_host == "https://fake.swanlab.cn"
        assert create_settings().api_host == "https://fake.swanlab.cn"
        assert create_settings().api_key == api_key
        assert result is True

        nrc_path = Settings.get_user_config_dir() / ".netrc"
        assert nrc_path.exists()
        content = nrc_path.read_text()
        assert api_key in content

    @responses.activate
    def test_login_custom_host_and_relogin(self):
        """测试：已登录状态下，传入自定义 host 并强制重新登录"""
        initial_key = "initial-key"
        custom_host = "http://private-swanlab.local"
        custom_key = "private-key"

        responses.add(
            responses.POST,
            "https://api.swanlab.cn/api/login/api_key",
            json=make_login_resp(sid="initial_sid"),
            status=200,
        )
        responses.add(
            responses.POST,
            f"{custom_host}/api/login/api_key",
            json=make_login_resp(sid="mock_private_sid"),
            status=200,
        )

        # 先做一次真实登录，使 client 进入已登录状态
        login(api_key=initial_key)
        assert client.exists()

        result = login(api_key=custom_key, host=custom_host, relogin=True)

        assert result is True
        assert len(responses.calls) == 2
        assert responses.calls[1].request.url == f"{custom_host}/api/login/api_key"
        assert create_settings().api_host == custom_host
        assert create_settings().api_key == custom_key

    @responses.activate
    def test_login_unauthorized_defers_without_blocking(self, monkeypatch):
        """公开 swanlab.login() 遇 401 时不阻塞主线程：保留会话配置、不写入 .netrc，打印 HTTP 错误与 🚨 ERROR 提示，并返回 False。"""
        warnings: list[str] = []
        errors: list[str] = []
        monkeypatch.setattr(console, "warning", lambda *args, **kwargs: warnings.append(" ".join(map(str, args))))
        monkeypatch.setattr(console, "error", lambda *args, **kwargs: errors.append(" ".join(map(str, args))))

        custom_host = "https://private.swanlab.com"
        responses.add(
            responses.POST,
            f"{custom_host}/api/login/api_key",
            json={"code": 401, "message": "Invalid API Key"},
            status=401,
        )

        result = login(api_key="wrong-key", host=custom_host, relogin=True, save=True)

        assert result is False
        assert not client.exists()
        assert create_settings().api_key == "wrong-key"
        assert create_settings().api_host == custom_host
        assert not (Settings.get_user_config_dir() / ".netrc").exists()
        assert any("401" in msg for msg in errors)
        # 401 属认证失败，🚨 提示以 ERROR 级别打印，不再占用 WARNING
        assert any(msg.startswith("🚨") for msg in errors)
        assert warnings == []

    @responses.activate
    def test_login_connection_error_defers_and_preserves_session_config(self, monkeypatch):
        """公开 swanlab.login() 遇连接失败时不刷 ERROR/retry 日志，只发一条 🚨 告警并保留 key/host 返回 False。"""
        swanlab.require("core_python")
        warnings: list[str] = []
        errors: list[str] = []
        monkeypatch.setattr(console, "warning", lambda *args, **kwargs: warnings.append(" ".join(map(str, args))))
        monkeypatch.setattr(console, "error", lambda *args, **kwargs: errors.append(" ".join(map(str, args))))

        custom_host = "http://localhost:8081"
        responses.add(
            responses.POST,
            f"{custom_host}/api/login/api_key",
            body=requests.ConnectionError("boom"),
        )

        result = login(api_key="some-key", host=custom_host, relogin=True, save=True)

        assert result is False
        assert not client.exists()
        assert create_settings().api_key == "some-key"
        assert create_settings().api_host == custom_host
        assert not (Settings.get_user_config_dir() / ".netrc").exists()
        assert errors == []
        assert not any("[HTTP] retry" in msg for msg in warnings)
        alert_warnings = [msg for msg in warnings if msg.startswith("🚨")]
        assert len(alert_warnings) == 1
        assert "records will be saved locally" in alert_warnings[0]
        assert "retried in background" not in alert_warnings[0]

    @responses.activate
    def test_login_connection_error_mentions_background_retry_with_go_core(self, monkeypatch):
        """启用 Go core 时，swanlab.login() 遇连接失败应提示将在后台重试。"""
        warnings: list[str] = []
        errors: list[str] = []
        monkeypatch.setattr(console, "warning", lambda *args, **kwargs: warnings.append(" ".join(map(str, args))))
        monkeypatch.setattr(console, "error", lambda *args, **kwargs: errors.append(" ".join(map(str, args))))

        swanlab.require("core")
        custom_host = "http://localhost:8081"
        responses.add(
            responses.POST,
            f"{custom_host}/api/login/api_key",
            body=requests.ConnectionError("boom"),
        )

        result = login(api_key="some-key", host=custom_host, relogin=True, save=True)

        assert result is False
        assert errors == []
        alert_warnings = [msg for msg in warnings if msg.startswith("🚨")]
        assert len(alert_warnings) == 1
        assert "connection will be retried in background" in alert_warnings[0]

    @responses.activate
    def test_login_raw_strict_raises_on_failure(self):
        """内部严格入口 login_raw(..., raise_on_failure=True) 在连接或认证失败时仍抛 AuthenticationError（供 sync 等使用）。"""
        responses.add(
            responses.POST,
            "https://api.swanlab.cn/api/login/api_key",
            body=requests.ConnectionError("boom"),
        )

        with pytest.raises(AuthenticationError) as exc:
            login_raw(api_key="some-key", relogin=True, animation=False, print_welcome=False)

        assert isinstance(exc.value.__cause__, requests.ConnectionError)

    @responses.activate
    def test_login_host_changed_raises_without_key(self):
        """测试：已登录旧 host，切换新 host 且不提供 api_key 时应抛出 AuthenticationError"""
        old_host = "https://old.swanlab.cn"
        old_key = "old-key"
        new_host = "https://private.swanlab.com"

        responses.add(
            responses.POST,
            f"{old_host}/api/login/api_key",
            json=make_login_resp(sid="mock_old_sid"),
            status=200,
        )

        login(api_key=old_key, host=old_host)
        assert len(responses.calls) == 1

        # 切换到新 host 但不提供 api_key，应抛出 AuthenticationError
        with pytest.raises(AuthenticationError, match="Stored API key is for"):
            login(api_key=None, host=new_host, relogin=True)

    @responses.activate
    def test_repeated_login_with_different_credentials(self):
        """测试：同一会话中先后调用 login，每次传入不同的 api_key 和 host，应以最新入参为准重新登录"""
        host_a = "https://server-a.swanlab.com"
        host_b = "https://server-b.swanlab.com"
        key_a = "key-for-server-a"
        key_b = "key-for-server-b"

        responses.add(
            responses.POST,
            f"{host_a}/api/login/api_key",
            json=make_login_resp(sid="sid_a"),
            status=200,
        )
        responses.add(
            responses.POST,
            f"{host_b}/api/login/api_key",
            json=make_login_resp(sid="sid_b"),
            status=200,
        )

        # 第一次登录
        result = login(api_key=key_a, host=host_a)
        assert result is True
        assert create_settings().api_host == host_a
        assert create_settings().api_key == key_a

        # 第二次登录，传入不同凭证
        result = login(api_key=key_b, host=host_b, relogin=True)
        assert result is True
        assert len(responses.calls) == 2
        assert responses.calls[1].request.headers["authorization"] == key_b
        assert create_settings().api_host == host_b
        assert create_settings().api_key == key_b

    @responses.activate
    def test_login_explicit_params_override_netrc(self):
        """测试：本地 .netrc 中已保存旧凭证（模拟上次会话），新会话首次登录时显式传入不同的
        api_key 和 host，应优先使用入参，而非 .netrc 中的旧凭证"""
        old_host = "https://old.swanlab.com"
        old_key = "old-key-from-netrc"
        new_host = "https://new.swanlab.com"
        new_key = "new-key"

        # 写入旧凭证到 .netrc（settings.get_user_config_dir() 由 conftest 指向 tmp_path/.swanlab）
        self._save_netrc(old_host, old_key)

        # 前提：settings 已从 .netrc 加载旧凭证
        assert create_settings().api_key == old_key
        assert create_settings().api_host == old_host

        responses.add(
            responses.POST,
            f"{new_host}/api/login/api_key",
            json=make_login_resp(),
            status=200,
        )

        # 传入新凭证登录 —— 入参应覆盖 .netrc 中加载的旧凭证
        result = login(api_key=new_key, host=new_host)

        assert result is True
        assert len(responses.calls) == 1
        assert responses.calls[0].request.headers["authorization"] == new_key
        assert create_settings().api_host == new_host
        assert create_settings().api_key == new_key

    @responses.activate
    def test_login_autouse_netrc_credentials(self):
        """测试：本地 .netrc 中已保存凭证，login() 不传任何入参时，应自动使用存储的 key 完成登录，
        不弹 prompt"""
        stored_host = "https://stored.swanlab.com"
        stored_key = "stored-key-from-netrc"

        # 写入凭证到 .netrc 并重新初始化 settings，模拟新会话从 .netrc 自动加载
        self._save_netrc(stored_host, stored_key)

        assert create_settings().api_key == stored_key
        assert create_settings().api_host == stored_host

        responses.add(
            responses.POST,
            f"{stored_host}/api/login/api_key",
            json=make_login_resp(),
            status=200,
        )

        # 不传任何入参，应自动使用 .netrc 中的凭证
        result = login()

        assert result is True
        assert len(responses.calls) == 1
        assert responses.calls[0].request.headers["authorization"] == stored_key
        assert create_settings().api_host == stored_host
        assert create_settings().api_key == stored_key

    @responses.activate
    def test_login_host_change_without_key_raises(self, monkeypatch):
        """测试：环境变量中有 api_key，login 只传新 host 不传 api_key，且本地无 .netrc 时，
        应抛出 AuthenticationError（旧 key 与新 host 不匹配）"""
        env_key = "key-from-env"
        env_host = "https://env.swanlab.com"
        new_host = "https://new.swanlab.com"

        # 设置环境变量，再重建 Settings 实例模拟程序启动时的自动解析
        monkeypatch.setenv("SWANLAB_API_KEY", env_key)
        monkeypatch.setenv("SWANLAB_API_HOST", env_host)
        self._reinit_settings()

        # 前提：env var 已加载，本地无 .netrc 文件
        assert create_settings().api_key == env_key
        assert create_settings().api_host == env_host
        assert not (Settings.get_user_config_dir() / ".netrc").exists()

        # 只传新 host，不传 api_key —— 旧 key 与新 host 不匹配，应抛出 AuthenticationError
        with pytest.raises(AuthenticationError, match="Stored API key is for"):
            login(host=new_host)

    @responses.activate
    def test_login_explicit_params_override_env_vars(self, monkeypatch):
        """测试：环境变量中已配置 SWANLAB_API_KEY / SWANLAB_API_HOST（settings 自动解析），
        调用 login 时传入不同的 api_key 和 host，应优先使用入参，而非环境变量中的值"""
        env_key = "key-from-env"
        env_host = "https://env.swanlab.com"
        new_host = "https://custom.swanlab.com"
        new_key = "custom-key"

        monkeypatch.setenv("SWANLAB_API_KEY", env_key)
        monkeypatch.setenv("SWANLAB_API_HOST", env_host)
        self._reinit_settings()

        assert create_settings().api_key == env_key
        assert create_settings().api_host == env_host

        responses.add(
            responses.POST,
            f"{new_host}/api/login/api_key",
            json=make_login_resp(),
            status=200,
        )

        result = login(api_key=new_key, host=new_host)

        assert result is True
        assert len(responses.calls) == 1
        assert responses.calls[0].request.headers["authorization"] == new_key
        assert create_settings().api_host == new_host
        assert create_settings().api_key == new_key

    # ========== 新增测试 ==========

    @responses.activate
    def test_login_no_key_raises(self):
        """测试：没有 api_key 且全局也无存储凭证时，login 应抛出 AuthenticationError"""
        with pytest.raises(AuthenticationError, match="No API key provided"):
            login()

    @responses.activate
    def test_login_save_local(self, tmp_path, monkeypatch):
        """测试：save='local' 时凭证保存到项目级目录"""
        api_key = "local-save-key"
        monkeypatch.chdir(tmp_path)

        responses.add(
            responses.POST,
            "https://api.swanlab.cn/api/login/api_key",
            json=make_login_resp(),
            status=200,
        )

        result = login(api_key=api_key, save="local")
        assert result is True

        # save="local" 保存到 cwd/.netrc
        local_nrc = tmp_path / ".swanlab" / ".netrc"
        assert local_nrc.exists()

    @responses.activate
    def test_login_save_global(self):
        """测试：save=True 时凭证保存到全局目录"""
        api_key = "global-save-key"

        responses.add(
            responses.POST,
            "https://api.swanlab.cn/api/login/api_key",
            json=make_login_resp(),
            status=200,
        )

        result = login(api_key=api_key, save=True)
        assert result is True

        nrc_path = Settings.get_user_config_dir() / ".netrc"
        assert nrc_path.exists()
        content = nrc_path.read_text()
        assert api_key in content

    @responses.activate
    def test_login_reuses_settings_key_same_host(self):
        """测试：不传 api_key 但 settings 中有相同 host 的 key 时，静默复用"""
        stored_key = "stored-key"

        responses.add(
            responses.POST,
            "https://api.swanlab.cn/api/login/api_key",
            json=make_login_resp(),
            status=200,
        )

        login(api_key=stored_key)
        assert create_settings().api_key == stored_key

        # 再次登录不传 api_key，同 host 应复用 settings 中的 key
        login(relogin=True)
        assert create_settings().api_key == stored_key


class TestLoginCliErrors:
    @responses.activate
    def test_network_error_raises_for_library_callers(self):
        """库调用（login_cli）不应终止进程，而是抛 AuthenticationError 交给上层按策略降级。"""
        responses.add(
            responses.POST,
            "https://api.error.test/api/login/api_key",
            body=requests.ConnectionError("boom"),
        )

        with pytest.raises(AuthenticationError) as exc:
            login_cli(api_key="test-key", host="https://api.error.test")

        assert isinstance(exc.value.__cause__, requests.ConnectionError)
