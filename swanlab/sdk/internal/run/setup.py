"""初始化 Run 所需的配置加载和 webhook 通知。"""

import json
import os
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import requests
import yaml

from swanlab.sdk.internal.context import RunContext
from swanlab.sdk.internal.pkg import console, helper, safe
from swanlab.sdk.internal.settings import Settings
from swanlab.sdk.typings.cmd import ConfigLike


def load_config(run_settings: Settings, config: Optional[ConfigLike]) -> Dict[str, Any]:
    """
    优雅地加载配置：支持字典直接返回，或从 JSON/YAML 文件加载。
    """
    config = config or run_settings.run.config
    # 1. 如果 config 为 None，则返回空字典
    if config is None:
        return {}

    # 2. 如果 config 是字典，则直接返回
    if isinstance(config, dict):
        return config

    # 3. 处理路径类型（包括字符串字面量）
    if isinstance(config, (str, os.PathLike)):
        path = Path(config)

        if not path.exists():
            raise FileNotFoundError(f"Config file not found: {path}")

        # 根据后缀名选择加载器
        suffix = path.suffix.lower()
        try:
            with open(path, "r", encoding="utf-8") as f:
                if suffix == ".json":
                    return json.load(f)
                elif suffix in (".yaml", ".yml"):
                    # 使用 safe_load 保证安全
                    return yaml.safe_load(f)
                else:
                    # 如果没有后缀或者后缀未知，尝试先按 JSON 读，失败再按 YAML 读
                    content = f.read()
                    try:
                        return json.loads(content)
                    except json.JSONDecodeError:
                        return yaml.safe_load(content)
        except Exception as e:
            raise ValueError(f"Error parsing config file {path}: {e}")

    # 4. 如果 config 不是上述类型，直接报错
    raise ValueError(f"Invalid config type: {type(config).__name__}. Expected dict, str, or PathLike.")


@safe.decorator(message="Failed to send webhook")
def send_webhook(ctx: RunContext, path: Optional[str]) -> Tuple[bool, bool]:
    """
    发送 webhook 回调，仅在非 disabled 模式下触发。

    请求体结构 (JSON):
    {
      "value": "string",  // 即 SWANLAB_WEBHOOK_VALUE 的值
      "swanlab": {
        "version": "string",     // swanlab 版本号
        "mode": "online" | "local", // swanlab 运行模式
        "run_dir": "string",  // 日志存储路径
        "exp_url": "string"       // 云端实验路径
      }
    }

    :param ctx: 运行上下文
    :param path: 已绑定的云端实验路径；为空表示尚未接入，不输出未生效的云端链接
    :return: (是否发送，是否成功)
    """
    if ctx.config.settings.mode == "disabled":
        console.debug("Skipping webhook because mode is disabled.")
        return False, False
    settings = ctx.config.settings
    webhook = settings.integration.webhook
    webhook_url = webhook.url
    if not webhook_url:
        console.debug("Skipping webhook because SWANLAB_WEBHOOK is not set.")
        return False, False
    webhook_value = webhook.value
    webhook_timeout = webhook.timeout
    # path 为空说明仍在等待后台恢复，不输出未生效的云端链接
    exp_url = f"{settings.web_host}{helper.fmt_run_path(path)}" if path else None
    # 发送请求
    requests.post(
        webhook_url,
        timeout=webhook_timeout,
        json={
            "value": webhook_value,
            "swanlab": {
                "version": helper.get_swanlab_version(),
                "mode": ctx.config.settings.mode,
                "run_dir": str(ctx.run_dir),
                "exp_url": exp_url,
            },
        },
    )
    return True, True
