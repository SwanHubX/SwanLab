"""core_go RPC 单元测试共享 Fake Channel fixture。"""

from typing import Any, Dict, List, Optional, Tuple, Type, TypeVar

import pytest

from swanlab.sdk.internal.core_go.config import RPC_TIMEOUT, Stage

_RespT = TypeVar("_RespT")


class FakeRpcChannel:
    """记录调用路径、请求、响应类型、超时与 Stage 的假 HTTP Channel。"""

    def __init__(self) -> None:
        self.calls: List[Tuple[str, Any, Any, Optional[float]]] = []
        self.stages: List[Any] = []
        self.responses: Dict[str, Any] = {}

    def call(
        self,
        path: str,
        request: Any,
        response_type: Type[_RespT],
        timeout: Optional[float] = RPC_TIMEOUT,
        *,
        stage: Any = Stage.RPC,
    ) -> _RespT:
        self.calls.append((path, request, response_type, timeout))
        self.stages.append(stage)
        if path in self.responses:
            return self.responses[path]
        return response_type()


@pytest.fixture
def fake_rpc_channel() -> FakeRpcChannel:
    return FakeRpcChannel()
