"""SDK 的运行时依赖边界，含函数内的延迟导入，排除仅供类型检查的引用。"""

import ast
import subprocess
import sys
from graphlib import TopologicalSorter
from importlib.util import resolve_name
from pathlib import Path

import swanlab.sdk

SDK = Path(swanlab.sdk.__file__).parent
CORE_FACTORIES = {"internal.impl", "internal.context.components.core"}


def _runtime_imports(node, package, modules):
    if isinstance(node, ast.If) and ast.unparse(node.test) in {"TYPE_CHECKING", "typing.TYPE_CHECKING"}:
        for child in node.orelse:
            yield from _runtime_imports(child, package, modules)
    elif isinstance(node, ast.Import):
        for item in node.names:
            yield item.name
    elif isinstance(node, ast.ImportFrom):
        base = resolve_name("." * node.level + (node.module or ""), package)
        for item in node.names:
            candidate = f"{base}.{item.name}"
            yield candidate if candidate in modules or candidate == "swanlab.vendor" else base
    else:
        for child in ast.iter_child_nodes(node):
            yield from _runtime_imports(child, package, modules)


def test_sdk_dependency_direction():
    modules = {}
    for path in SDK.rglob("*.py"):
        relative = path.relative_to(SDK.parent.parent).with_suffix("")
        modules[".".join(relative.parts).removesuffix(".__init__")] = path

    graph = TopologicalSorter()
    for module, path in modules.items():
        src = module.removeprefix("swanlab.sdk.")
        package = module if path.name == "__init__.py" else module.rpartition(".")[0]
        tree = ast.parse(path.read_bytes(), filename=str(path))
        for dependency in _runtime_imports(tree, package, modules):
            dst = dependency.removeprefix("swanlab.sdk.")
            edge = f"{module} -> {dependency}"
            if src == "internal" or src.startswith("internal."):
                assert not dst.startswith(("cmd.", "swanlab.deprecated.")), edge
                assert dependency not in {"swanlab", "swanlab.sdk", "swanlab.sdk.cmd", "swanlab.deprecated"}, edge
            if src == "cmd" or src.startswith("cmd."):
                assert not dst.startswith("internal.run.components"), edge
            if src.startswith("typings.") and src != "typings.context":  # 旧回调类型的兼容导出
                assert not dst.startswith(("internal.", "protocol.", "cmd.")), edge
                assert dst not in {"internal", "protocol", "cmd"}, edge
            if src.startswith("internal.bus"):
                assert not dst.startswith(("internal.run.", "internal.context")), edge
                assert dst != "internal.run", edge
            for backend in ("internal.core_go", "internal.core_python"):
                if dst == backend or dst.startswith(backend + "."):
                    assert src in CORE_FACTORIES or src == backend or src.startswith(backend + "."), edge
            if src.startswith("internal.core_python.api"):
                assert not dst.startswith(("internal.core_python.metrics", "internal.core_python.utils")), edge
            if dependency in modules and dependency != module:
                graph.add(module, dependency)

    # prepare 会在发现依赖环时报告具体路径，便于定位跨层的局部导入。
    graph.prepare()


def test_import_swanlab_does_not_load_core_implementations():
    # 独立解释器还能检查包级 __init__ 的隐式导入顺序。
    subprocess.run(
        [
            sys.executable,
            "-c",
            "import sys, swanlab\n"
            "assert 'swanlab.sdk.internal.core_python' not in sys.modules\n"
            "assert 'swanlab.sdk.internal.core_go' not in sys.modules\n",
        ],
        cwd=SDK.parent.parent,
        check=True,
        timeout=30,
    )
