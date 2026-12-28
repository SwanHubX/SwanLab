"""
@author: cunyue
@file: __init__.py
@time: 2026/3/5 14:35
@description: SwanLab SDK，负责SwanLab库的核心指标上传功能
"""

from swanlab.sdk.internal.run.components.config import config

from . import eval
from .checkpoint import Checkpoint
from .cmd import utils as cmd_utils
from .cmd.init import init
from .cmd.login import login, login_cli
from .cmd.merge_callbacks import merge_callbacks
from .cmd.merge_settings import merge_settings
from .cmd.require import require
from .cmd.run import (
    async_log,
    define_metric,
    finish,
    log,
    log_audio,
    log_echarts,
    log_histogram,
    log_html,
    log_image,
    log_molecule,
    log_object3d,
    log_text,
    log_video,
    save,
)
from .cmd.sync import build_sync_range, sync
from .dataset import Dataset
from .internal import impl, pkg
from .internal.run import Run, clear_run, get_run, has_run, set_run
from .internal.run.transforms import (
    Audio,
    ECharts,
    Histogram,
    Html,
    Image,
    Molecule,
    Object3D,
    Text,
    Video,
    echarts,
    plot,
)
from .internal.settings import Settings
from .lineage import link
from .protocol import Callback

__all__ = [
    # evaluation and resources
    "eval",
    "Dataset",
    "Checkpoint",
    "link",
    # cmd
    "init",
    "finish",
    "login",
    "login_cli",
    "log",
    "log_text",
    "log_image",
    "log_audio",
    "log_video",
    "log_echarts",
    "log_html",
    "log_histogram",
    "log_object3d",
    "log_molecule",
    "async_log",
    "define_metric",
    "save",
    "sync",
    "build_sync_range",
    "merge_settings",
    "merge_callbacks",
    "require",
    "cmd_utils",
    # run
    "has_run",
    "get_run",
    "set_run",
    "clear_run",
    "config",
    # utils
    "pkg",
    "impl",
    # data
    "Audio",
    "ECharts",
    "Histogram",
    "Html",
    "Image",
    "Molecule",
    "Object3D",
    "Text",
    "Video",
    "echarts",
    "plot",
    # protocol
    "Callback",
    "Settings",
    "Run",
]
