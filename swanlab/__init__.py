from swanlab.converter.mlf.sync import sync_mlflow
from swanlab.converter.tfb.sync import sync_tensorboard_torch, sync_tensorboardX
from swanlab.converter.wb.sync import sync_wandb
from swanlab.sdk import (
    Audio,
    Callback,
    ECharts,
    Histogram,
    Html,
    Image,
    Molecule,
    Object3D,
    Run,
    Settings,
    Text,
    Video,
    async_log,
    config,
    define_metric,
    echarts,
    finish,
    get_run,
    has_run,
    init,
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
    login,
    merge_callbacks,
    merge_settings,
    pkg,
    plot,
    require,
    save,
    sync,
)

from . import utils
from .api import Api
from .deprecated.callbacks import register_callbacks
from .deprecated.echarts import confusion_matrix, pr_curve, roc_curve
from .sdk import eval
from .sdk.checkpoint import Checkpoint
from .sdk.dataset import Dataset
from .sdk.lineage import link

__version__ = pkg.helper.get_swanlab_version()

__all__ = [
    "eval",
    "Dataset",
    "Checkpoint",
    "link",
    # cmd
    "merge_callbacks",
    "merge_settings",
    "require",
    "init",
    "finish",
    "login",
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
    "define_metric",
    "save",
    "async_log",
    "sync",
    # run
    "run",  # type: ignore [no-redef]
    "Run",
    "has_run",
    "get_run",
    # config
    "config",
    # data
    "Text",
    "Audio",
    "ECharts",
    "Histogram",
    "Html",
    "Image",
    "Molecule",
    "Object3D",
    "Video",
    "plot",
    "echarts",
    # utils
    "utils",
    "Settings",
    "Callback",
    # Api
    "Api",
    # deprecated
    "roc_curve",
    "pr_curve",
    "confusion_matrix",
    "register_callbacks",
    # sync patches
    "sync_wandb",
    "sync_tensorboardX",
    "sync_tensorboard_torch",
    "sync_mlflow",
]


def __getattr__(name: str):
    if name == "run":
        try:
            return get_run()
        except RuntimeError:
            return None
    raise AttributeError(f"module 'swanlab' has no attribute {name!r}")
