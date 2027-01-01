"""SDK 终端输出应兼容严格编码的 Windows 管道，保留文件日志中的原始字符。"""

import sys
from contextlib import redirect_stdout
from io import BytesIO, TextIOWrapper

import pytest
from rich.text import Text

from swanlab.sdk.internal.pkg import console


@pytest.mark.parametrize(
    ("encoding", "expected"),
    [("cp1252", "? Run data saved at café/??"), ("utf-8", "💾 Run data saved at café/数据")],
)
def test_console_encoding(encoding, expected, monkeypatch, tmp_path):
    monkeypatch.setattr(console.helper, "DEBUG", True)
    path = Text("café/数据", style="bold")
    buffer = BytesIO()
    console.reset()
    console.init(tmp_path)
    try:
        with TextIOWrapper(buffer, encoding=encoding, errors="strict", write_through=True) as stream:
            with redirect_stdout(stream):
                console.info("💾 Run data saved at", path)
                assert sys.stdout is stream
                if encoding == "cp1252":
                    with pytest.raises(UnicodeEncodeError):
                        sys.stdout.write("💾")
            assert expected in buffer.getvalue().decode(encoding)
    finally:
        console.reset()
    assert path.plain == "café/数据"
    assert "💾 Run data saved at café/数据" in (tmp_path / "debug.log").read_text(encoding="utf-8")
