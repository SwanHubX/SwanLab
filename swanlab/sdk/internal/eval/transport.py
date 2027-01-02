"""Short, synchronous requests. Never mutate the global training client or its login scope."""

from __future__ import annotations

import re
import time
from typing import Any
from urllib.parse import urlsplit

import requests

from swanlab.exceptions import ApiError, AuthenticationError
from swanlab.sdk.internal import runtime_client
from swanlab.sdk.internal.pkg.client import ApiResponse, session
from swanlab.sdk.internal.settings import Settings, create_settings
from swanlab.sdk.internal.settings.compat import getenv

from .validation import Invalid, check

_DEFAULT = str(Settings.model_fields["api_host"].default)
_TIMEOUT = 2.5


class _Authenticated:
    """Private cookie jar. The SDK's interactive login also updates global state, so bypass it."""

    def __init__(self, host: str, key: str):
        self.base_url = host + "/api"
        self.session = session.create(default_retry=0)
        self.session.trust_env = False
        try:
            response = self.session.post(
                self.base_url + "/login/api_key",
                headers={"authorization": key},
                allow_redirects=False,
                timeout=_TIMEOUT,
                log_error=False,
            )
            sid = response.json().get("sid") if response.status_code == 200 else None
            if not isinstance(sid, str) or not sid:
                raise AuthenticationError()
            self.session.cookies.clear()
            self.session.cookies.set("sid", sid)
        except Exception as exc:
            self.session.close()
            # Never pass a login response or the original exception text to callers.
            if isinstance(exc, (requests.Timeout, TimeoutError)):
                raise requests.Timeout("SwanLab login timed out.") from None
            if isinstance(exc, requests.ConnectionError):
                raise requests.ConnectionError("Unable to connect to SwanLab.") from None
            if isinstance(exc, ApiError) and getattr(exc.response, "status_code", None) in (401, 403):
                raise AuthenticationError("SwanLab authentication failed.") from None
            raise Invalid("The login service did not provide a valid session.") from None

    def request(self, method, path, **kwargs):
        response = self.session.request(method, self.base_url + "/" + path.lstrip("/"), **kwargs)
        if not 200 <= response.status_code < 300:
            raise ApiError(response, method=method, message="Unexpected HTTP response.")
        return ApiResponse(response.json(), response)


def _host(client) -> str:
    return origin(getattr(client, "base_url", None) or getattr(client, "_base_url", ""))


def training_host() -> str | None:
    return _host(runtime_client._get_client()) if runtime_client.exists() else None


def resolve_settings(settings: Settings | dict | None, *, host_hint=None, web_hint=None) -> tuple[Settings, dict]:
    """Merge into a private copy without moving inherited keys to a different origin."""
    config = create_settings()
    previous_host, previous_key = origin(config.api_host), config.api_key
    if isinstance(settings, dict):
        # A missing environment variable passed via os.getenv() is not an
        # explicit instruction to send an independent key to the public host.
        settings = {k: v for k, v in settings.items() if k not in ("api_host", "web_host") or v is not None}
    fields = settings.model_fields_set if isinstance(settings, Settings) else settings or {}
    host_selected = "api_host" in config.model_fields_set or "api_host" in fields
    if settings is not None:
        config.merge_settings(settings)
    host, key = origin(config.api_host), config.api_key
    configured = getenv("SWANLAB_API_HOST")
    if key and not (isinstance(settings, dict) and settings.get("api_key")):
        if key == previous_key:
            check(host == previous_host, "Use credentials for the selected service.")
        if key == getenv("SWANLAB_API_KEY"):
            check(host == origin(configured or _DEFAULT), "The environment key belongs to another service.")
    options = dict(api_key=key, host=host, web_host=config.web_host)
    if host == _DEFAULT and not host_selected and runtime_client.exists():
        # The public default in Settings must not override an active private client.
        options.update(host=None, web_host=web_hint)
    elif not host_selected and not key and host_hint:
        options.update(host=host_hint, web_host=web_hint)
    return config, options


class Connection:
    def __init__(self, *, client=None, api_key=None, host=None, web_host=None, expected_host=None):
        check(client is None or api_key is None, "Choose either client or api_key.")
        active = runtime_client._get_client() if runtime_client.exists() else None
        configured = getenv("SWANLAB_API_HOST")
        if client is None and api_key is None:
            client = active
        if isinstance(client, Connection):
            check(not client.closed, "The supplied evaluation client is closed.")
            api_key, host_from_client = client._key, client.host
            web_host = web_host or client.web_host
            client = client.client
        elif client is not None:
            host_from_client = _host(client)
            key = getattr(client, "api_key", None)
            api_key = key if isinstance(key, str) else None
        else:
            host_from_client = None
        # Resolve and validate every origin before sending anything. In particular, a
        # checkpoint must never redirect credentials intended for a different service.
        if host_from_client is not None:
            target = host_from_client
            if host is None and client is active and configured:
                check(target == origin(configured), "The training and environment hosts differ.")
        else:
            if api_key is None:
                api_key = getenv("SWANLAB_API_KEY")
                if api_key and host is not None:
                    check(
                        origin(configured or _DEFAULT) == origin(host),
                        "The environment key belongs to another service. Specify api_key for this host.",
                    )
            if host is None and not configured and active is not None:
                check(_host(active) == _DEFAULT, "Specify the host for independent credentials.")
            target = origin(host if host is not None else configured or _DEFAULT)
        for selected in (host, expected_host):
            if selected is not None:
                check(target == origin(selected), "The run, client and selected API host must agree.")
        self.host = target
        configured_web = getenv("SWANLAB_WEB_HOST") if not configured or origin(configured) == target else None
        self.web_host = origin(web_host or configured_web or ("https://swanlab.cn" if target == _DEFAULT else target))
        self._key = api_key
        self.closed = False
        self.client: Any
        self._owned = api_key is not None
        if api_key is not None:
            if not isinstance(api_key, str) or not api_key.strip():
                raise Invalid("Provide a nonempty API key.")
            self.client = _Authenticated(target, api_key)
        else:
            check(callable(getattr(client, "request", None)), "Provide a client or API key.")
            self.client = client

    def close(self):
        if not self.closed:
            self.closed = True
            self._key = None
            if self._owned:
                self.client.session.cookies.clear()
                self.client.session.close()

    def request(self, method, path, *, payload=None, params=None, retry=True) -> Any:
        check(not self.closed, "The evaluation client is closed.")
        options: dict[str, Any] = dict(timeout=_TIMEOUT, retries=0, log_error=False, allow_redirects=False)
        if method == "GET":
            options["params"] = params
        else:
            options["json"] = payload
        # Construct the body outside this loop. Retrying a write must preserve identity,
        # order, media references and exactly the same metric values.
        for attempt in range(2):
            try:
                result = self.client.request(method, path, **options)
                if not 200 <= result.raw.status_code < 300:
                    raise ApiError(result.raw, method=method, message="Unexpected HTTP response.")
                return result.data
            except requests.RequestException as exc:
                status = getattr(exc.response, "status_code", None)
                if attempt or not retry or (status is not None and status not in (408, 429) and status < 500):
                    raise
                after = getattr(exc.response, "headers", {}).get("Retry-After", "")
                if after and (not after.isdigit() or int(after) > 2):
                    raise
                time.sleep(int(after) if after else 0.2)


def origin(value: str) -> str:
    message = "Expected an HTTP(S) service address, optionally ending in /api."
    check(isinstance(value, str) and not re.search(r"[\s\\@?#%]", value), message)
    # Settings accepts scheme-less service names and defaults them to HTTPS.
    parts = urlsplit(value if "://" in value else f"https://{value}")
    check(parts.scheme in ("https", "http") and parts.hostname and parts.path in ("", "/", "/api", "/api/"), message)
    port = parts.port
    host = parts.hostname or ""
    authority = f"[{host}]" if ":" in host else host
    if port is not None and port != (443 if parts.scheme == "https" else 80):
        authority += f":{port}"
    return f"{parts.scheme}://{authority}"
