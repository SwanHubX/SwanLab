"""
@author: cunyue
@file: __init__.py
@time: 2026/3/10 20:47
@description: SwanLab SDK 辅助函数
"""

import os
import subprocess
import sys

import pytest

from swanlab.sdk.internal.pkg.helper import fmt_run_path, strip_none


@pytest.mark.parametrize(("flag", "enabled"), [("On", True), ("0", False)])
def test_debug_flag_at_import(flag, enabled):
    """调试开关在导入时读取，旧路径和控制台应看到同一个值。"""
    script = """
from swanlab.sdk.internal.pkg import console, env, helper
assert helper.DEBUG is helper.env.DEBUG is env.DEBUG
print(helper.DEBUG)
console.debug("debug-marker")
"""
    output = subprocess.check_output(
        [sys.executable, "-c", script], env={**os.environ, "SWANLAB_DEBUG": flag}, text=True
    )
    assert str(enabled) in output.splitlines()
    assert ("debug-marker" in output) == enabled


class TestStripNone:
    """测试 strip_none 函数"""

    def test_empty_dict(self):
        """测试空字典"""
        assert strip_none({}) == {}

    def test_simple_none_values(self):
        """测试简单的 None 值会被移除"""
        data = {"a": 1, "b": None, "c": "test"}
        assert strip_none(data) == {"a": 1, "c": "test"}

    def test_nested_dict_with_none(self):
        """测试嵌套字典中的 None 值和空字典会被移除"""
        data = {"a": 1, "b": {"x": None, "y": 2}, "c": {"z": None}, "d": None}
        assert strip_none(data) == {"a": 1, "b": {"y": 2}}

    def test_deeply_nested_dict(self):
        """测试深层嵌套的字典"""
        data = {"level1": {"level2": {"level3": {"a": None, "b": 1}, "c": None}, "d": 2}}
        expected = {"level1": {"level2": {"level3": {"b": 1}}, "d": 2}}
        assert strip_none(data) == expected

    def test_preserve_falsy_values(self):
        """测试保留 False、0、空字符串等假值（它们不是 None）"""
        data = {"false": False, "zero": 0, "empty_str": "", "none": None}
        assert strip_none(data) == {"false": False, "zero": 0, "empty_str": ""}

    def test_strip_empty_str_removes_empty_strings(self):
        """测试 strip_empty_str=True 时，空字符串会被移除"""
        data = {"a": 1, "b": "", "c": "hello", "d": None}
        assert strip_none(data, strip_empty_str=True) == {"a": 1, "c": "hello"}

    def test_strip_empty_str_default_false_keeps_empty_strings(self):
        """测试 strip_empty_str 默认为 False，不影响空字符串"""
        data = {"a": "", "b": None, "c": 1}
        assert strip_none(data) == {"a": "", "c": 1}

    def test_strip_empty_str_nested(self):
        """测试 strip_empty_str=True 在嵌套字典中递归生效"""
        data = {"outer": {"inner_empty": "", "inner_val": "x"}, "top": ""}
        assert strip_none(data, strip_empty_str=True) == {"outer": {"inner_val": "x"}}

    def test_strip_empty_str_nested_becomes_empty_dict(self):
        """测试 strip_empty_str=True 时，嵌套字典全为空字符串后变为空字典，被 strip_empty_dict 剔除"""
        data = {"outer": {"a": "", "b": ""}, "c": 1}
        assert strip_none(data, strip_empty_str=True) == {"c": 1}

    def test_strip_empty_str_with_strip_empty_dict_false(self):
        """测试 strip_empty_dict=False 时，即使嵌套字典变空也保留"""
        data = {"outer": {"a": None}, "c": 1}
        assert strip_none(data, strip_empty_dict=False) == {"outer": {}, "c": 1}


class TestFmtRunPath:
    """测试 fmt_run_path 函数"""

    @pytest.mark.parametrize(
        "path,expected",
        [
            ("/cunyue/demo/run1", "/@cunyue/demo/runs/run1"),
            ("cunyue/demo/run1", "/@cunyue/demo/runs/run1"),
            ("/@cunyue/demo/run1", "/@cunyue/demo/runs/run1"),
            ("@cunyue/demo/run1", "/@cunyue/demo/runs/run1"),
        ],
    )
    def test_normalizes_to_at_username(self, path, expected):
        assert fmt_run_path(path) == expected

    @pytest.mark.parametrize("path", ["only-one-part", "two-parts", "", "/", "/cunyue"])
    def test_invalid_path_raises(self, path):
        with pytest.raises(ValueError, match="Invalid run path"):
            fmt_run_path(path)
