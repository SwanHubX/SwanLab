"""
@author: Zirui Cai
@file: checkpoint.py
@time: 2026/11/25
@description: swanlab.checkpoint 顶层函数：登记一个 checkpoint 到平台
"""

from typing import Dict, List, Literal, Optional

import requests

from swanlab.sdk.internal.core_python import client
from swanlab.sdk.internal.pkg import console, helper, safe
from swanlab.sdk.internal.run import get_run, has_run
from swanlab.sdk.internal.settings import create_settings

__all__ = ["checkpoint"]


def _post_checkpoint(api_host: str, api_key: str, username: str, project: str, body: Dict) -> Optional[str]:
    """发送 checkpoint 登记请求。

    checkpoint 不允许抛异常：任何失败都只告警并返回 None。
    """
    with safe.block(message="swanlab.checkpoint() failed to register checkpoint"):
        resp = requests.post(
            f"{api_host.rstrip('/')}/api/checkpoint/{username}/{project}/create",
            json=body,
            headers={"Authorization": f"ApiKey {api_key}"},
            timeout=10,
        )
        resp.raise_for_status()
        return resp.json()["cuid"]
    return None


def checkpoint(
    uri: str,
    *,
    mode: Literal["async", "sync"] = "async",
    api_key: Optional[str] = None,
    api_host: Optional[str] = None,
    username: Optional[str] = None,
    project: Optional[str] = None,
    name: Optional[str] = None,
    description: Optional[str] = None,
    metadata: Optional[Dict] = None,
    tags: Optional[List[str]] = None,
    run_id: Optional[str] = None,
    step: Optional[int] = None,
) -> Optional[str]:
    """Register a checkpoint with the SwanLab platform.

    Records the URI of a checkpoint (local path, S3, Hugging Face Hub URL, etc.)
    along with metadata about the training state at that point.

    Works both inside a training run and standalone: with an active online run the
    run's ID, step, workspace/project and API key are filled in automatically;
    without one, pass ``run_id``, ``username``, ``project`` and ``api_key``
    explicitly.

    This function never raises: failures are reported with a warning and ``None``.

    :param uri: Path or URI pointing to the checkpoint. Any scheme is accepted
        (local path, ``s3://``, ``hf://``, etc.). The platform stores this value
        as-is without accessing or validating the target.
    :param mode: How to send the request when a run is active:

        - ``"async"`` (default) — submit to the run's background pool and return
          immediately. ``run.finish()`` waits for pending registrations.
        - ``"sync"`` — block until the platform responds.

        Standalone calls without an active run are always synchronous.
    :param api_key: API key used to authenticate the request. Defaults to the
        active client's API key, then the stored API key (e.g. from
        ``swanlab.login``). Required if neither is available.
    :param api_host: API host to send the request to. Defaults to the active
        client's host, then the configured API host.
    :param username: Workspace (owner) name of the project. Defaults to the active
        run's workspace. Required if no run is active.
    :param project: Project name. Defaults to the active run's project. Required
        if no run is active.
    :param name: Human-readable name for the checkpoint. If omitted, the platform
        derives one from the last segment of ``uri``.
    :param description: Optional free-text note.
    :param metadata: Optional dict of arbitrary key/value pairs (e.g. optimizer
        settings, learning rate) stored alongside the checkpoint record.
    :param tags: Optional list of tag names, e.g. ``["best", "ready-for-eval"]``.
    :param run_id: Run ID of the source run. Either a run ID or an experiment ID
        is accepted. Defaults to the active online run's ID. Required if no run
        is active.
    :param step: Training step at which the checkpoint was saved. Defaults to the
        active run's current global step, and is left unset when no run is active
        or the run has not logged a step.
    :return: The platform-assigned checkpoint ``cuid`` in synchronous mode, an
        empty string when the request was submitted asynchronously, or ``None``
        when registration is skipped or fails.

    Examples:

        Register inside a training loop (run_id, step and api_key resolved automatically):

        >>> import swanlab
        >>> run = swanlab.init(project="my_project")
        >>> for step in range(1000):
        ...     run.log({"loss": loss})
        ...     if step % 100 == 0:
        ...         torch.save(model.state_dict(), f"ckpt-{step}.pt")
        ...         swanlab.checkpoint(f"./ckpt-{step}.pt")

        Register standalone with explicit credentials:

        >>> cuid = swanlab.checkpoint(
        ...     uri="s3://my-bucket/run-a/checkpoint-500",
        ...     api_key="your-api-key",
        ...     username="my-workspace",
        ...     project="my-project",
        ...     run_id="clxi2v9abc0001...",
        ...     step=500,
        ...     name="val-best",
        ...     tags=["best"],
        ... )
    """
    active_run = get_run() if has_run() else None

    # ── 有活跃 run：自动补全实验/项目/步数；没有：完全依赖显式参数 ──────────────
    resolved_username = username
    resolved_project = project
    if active_run is not None:
        if active_run.mode != "online":
            console.warning(
                f"swanlab.checkpoint() is only available in online mode (current mode: {active_run.mode}). "
                "This checkpoint will not be registered."
            )
            return None
        resolved_run_id = run_id or active_run.id
        step = step if step is not None else active_run.step
        if resolved_username is None or resolved_project is None:
            # run.path 格式：/:username/:project_name/:run_id
            parts = active_run.path.strip("/").split("/", 2)
            if len(parts) >= 2:
                resolved_username = resolved_username or parts[0]
                resolved_project = resolved_project or parts[1]
    else:
        resolved_run_id = run_id

    if resolved_run_id is None:
        console.warning(
            "swanlab.checkpoint() requires run_id= when no run is active. This checkpoint will not be registered."
        )
        return None

    if not resolved_username or not resolved_project:
        console.warning(
            "swanlab.checkpoint() requires username= and project= when no run is active. "
            "This checkpoint will not be registered."
        )
        return None

    # ── 凭据：有运行时 client 就直接复用它的 key 与 host，否则走本地配置 ────────
    if client.exists():
        resolved_api_key = api_key or client.current_api_key()
        resolved_api_host = api_host or client.api_host()
    else:
        settings = create_settings()
        resolved_api_key = api_key or settings.api_key
        resolved_api_host = api_host or settings.api_host

    if not resolved_api_key:
        console.warning(
            "swanlab.checkpoint() requires api_key= (or a stored API key). This checkpoint will not be registered."
        )
        return None

    # ── 上报：checkpoint 是独立接口，直接携带 API Key 请求，不经过 core ──────────
    body = helper.strip_none(
        {
            "experimentId": resolved_run_id,
            "uri": uri,
            "step": step,
            "name": name,
            "description": description,
            "metadata": metadata,
            "tags": tags,
        }
    )

    # run 活跃且选择异步：交给 run 的后台线程池，finish() 会等待其完成。
    # 提交失败（run 正在结束 / fork 子进程）时退化为同步，避免丢失登记。
    if active_run is not None and mode == "async":
        future = None
        with safe.block(message="swanlab.checkpoint() failed to submit background task", level="debug"):
            future = active_run.submit_background(
                _post_checkpoint, resolved_api_host, resolved_api_key, resolved_username, resolved_project, body
            )
        if future is not None:
            return ""

    return _post_checkpoint(resolved_api_host, resolved_api_key, resolved_username, resolved_project, body)
