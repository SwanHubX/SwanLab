"""向媒体转换器提供当前进程可写的媒体目录，不暴露 Run 或后端对象。"""

from pathlib import Path
from typing import Optional

from swanlab.sdk.internal.pkg import fork

_directory: Optional[Path] = None


def bind(directory: Optional[Path]) -> None:
    global _directory
    _directory = directory


def current_dir() -> Optional[Path]:
    return _directory


# 子进程不能继续写入父进程的实验目录。
fork.register(lambda: bind(None))
