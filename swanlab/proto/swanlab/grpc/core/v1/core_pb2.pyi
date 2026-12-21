from google.protobuf import empty_pb2 as _empty_pb2
from swanlab.proto.swanlab.run.v1 import run_pb2 as _run_pb2
from swanlab.proto.swanlab.metric.data.v1 import data_pb2 as _data_pb2
from swanlab.proto.swanlab.metric.column.v1 import column_pb2 as _column_pb2
from swanlab.proto.swanlab.terminal.v1 import log_pb2 as _log_pb2
from swanlab.proto.swanlab.save.v1 import save_pb2 as _save_pb2
from swanlab.proto.swanlab.operation.v1 import operation_pb2 as _operation_pb2
from swanlab.proto.swanlab.settings.core.v1 import core_pb2 as _core_pb2
from google.protobuf.internal import containers as _containers
from google.protobuf.internal import enum_type_wrapper as _enum_type_wrapper
from google.protobuf import descriptor as _descriptor
from google.protobuf import message as _message
from collections.abc import Iterable as _Iterable, Mapping as _Mapping
from typing import ClassVar as _ClassVar, Optional as _Optional, Union as _Union

DESCRIPTOR: _descriptor.FileDescriptor

class CoreErrorKind(int, metaclass=_enum_type_wrapper.EnumTypeWrapper):
    __slots__ = ()
    CORE_ERROR_KIND_UNSPECIFIED: _ClassVar[CoreErrorKind]
    CORE_ERROR_KIND_AUTH: _ClassVar[CoreErrorKind]
    CORE_ERROR_KIND_TRANSIENT: _ClassVar[CoreErrorKind]
    CORE_ERROR_KIND_OTHER: _ClassVar[CoreErrorKind]
CORE_ERROR_KIND_UNSPECIFIED: CoreErrorKind
CORE_ERROR_KIND_AUTH: CoreErrorKind
CORE_ERROR_KIND_TRANSIENT: CoreErrorKind
CORE_ERROR_KIND_OTHER: CoreErrorKind

class SpinupServiceRequest(_message.Message):
    __slots__ = ()
    def __init__(self) -> None: ...

class SpinupServiceResponse(_message.Message):
    __slots__ = ()
    def __init__(self) -> None: ...

class TeardownServiceRequest(_message.Message):
    __slots__ = ()
    def __init__(self) -> None: ...

class TeardownServiceResponse(_message.Message):
    __slots__ = ()
    def __init__(self) -> None: ...

class DeliverRunStartRequest(_message.Message):
    __slots__ = ("core_settings", "start_record", "supports_session_resume")
    CORE_SETTINGS_FIELD_NUMBER: _ClassVar[int]
    START_RECORD_FIELD_NUMBER: _ClassVar[int]
    SUPPORTS_SESSION_RESUME_FIELD_NUMBER: _ClassVar[int]
    core_settings: _core_pb2.CoreSettings
    start_record: _run_pb2.StartRecord
    supports_session_resume: bool
    def __init__(self, core_settings: _Optional[_Union[_core_pb2.CoreSettings, _Mapping]] = ..., start_record: _Optional[_Union[_run_pb2.StartRecord, _Mapping]] = ..., supports_session_resume: bool = ...) -> None: ...

class DeliverRunStartResponse(_message.Message):
    __slots__ = ("success", "message", "run", "path", "name", "global_step", "global_system_step", "new_experiment", "session_id", "error_kind", "resume_token", "epoch")
    SUCCESS_FIELD_NUMBER: _ClassVar[int]
    MESSAGE_FIELD_NUMBER: _ClassVar[int]
    RUN_FIELD_NUMBER: _ClassVar[int]
    PATH_FIELD_NUMBER: _ClassVar[int]
    NAME_FIELD_NUMBER: _ClassVar[int]
    GLOBAL_STEP_FIELD_NUMBER: _ClassVar[int]
    GLOBAL_SYSTEM_STEP_FIELD_NUMBER: _ClassVar[int]
    NEW_EXPERIMENT_FIELD_NUMBER: _ClassVar[int]
    SESSION_ID_FIELD_NUMBER: _ClassVar[int]
    ERROR_KIND_FIELD_NUMBER: _ClassVar[int]
    RESUME_TOKEN_FIELD_NUMBER: _ClassVar[int]
    EPOCH_FIELD_NUMBER: _ClassVar[int]
    success: bool
    message: str
    run: _run_pb2.StartRecord
    path: str
    name: str
    global_step: int
    global_system_step: int
    new_experiment: bool
    session_id: str
    error_kind: CoreErrorKind
    resume_token: str
    epoch: int
    def __init__(self, success: bool = ..., message: _Optional[str] = ..., run: _Optional[_Union[_run_pb2.StartRecord, _Mapping]] = ..., path: _Optional[str] = ..., name: _Optional[str] = ..., global_step: _Optional[int] = ..., global_system_step: _Optional[int] = ..., new_experiment: bool = ..., session_id: _Optional[str] = ..., error_kind: _Optional[_Union[CoreErrorKind, str]] = ..., resume_token: _Optional[str] = ..., epoch: _Optional[int] = ...) -> None: ...

class UpsertColumnsRequest(_message.Message):
    __slots__ = ("columns", "session_id", "batch_id", "session_epoch")
    COLUMNS_FIELD_NUMBER: _ClassVar[int]
    SESSION_ID_FIELD_NUMBER: _ClassVar[int]
    BATCH_ID_FIELD_NUMBER: _ClassVar[int]
    SESSION_EPOCH_FIELD_NUMBER: _ClassVar[int]
    columns: _containers.RepeatedCompositeFieldContainer[_column_pb2.ColumnRecord]
    session_id: str
    batch_id: str
    session_epoch: int
    def __init__(self, columns: _Optional[_Iterable[_Union[_column_pb2.ColumnRecord, _Mapping]]] = ..., session_id: _Optional[str] = ..., batch_id: _Optional[str] = ..., session_epoch: _Optional[int] = ...) -> None: ...

class UpsertScalarsRequest(_message.Message):
    __slots__ = ("data", "session_id", "batch_id", "session_epoch")
    DATA_FIELD_NUMBER: _ClassVar[int]
    SESSION_ID_FIELD_NUMBER: _ClassVar[int]
    BATCH_ID_FIELD_NUMBER: _ClassVar[int]
    SESSION_EPOCH_FIELD_NUMBER: _ClassVar[int]
    data: _containers.RepeatedCompositeFieldContainer[_data_pb2.ScalarRecord]
    session_id: str
    batch_id: str
    session_epoch: int
    def __init__(self, data: _Optional[_Iterable[_Union[_data_pb2.ScalarRecord, _Mapping]]] = ..., session_id: _Optional[str] = ..., batch_id: _Optional[str] = ..., session_epoch: _Optional[int] = ...) -> None: ...

class UpsertMediaRequest(_message.Message):
    __slots__ = ("data", "session_id", "batch_id", "session_epoch")
    DATA_FIELD_NUMBER: _ClassVar[int]
    SESSION_ID_FIELD_NUMBER: _ClassVar[int]
    BATCH_ID_FIELD_NUMBER: _ClassVar[int]
    SESSION_EPOCH_FIELD_NUMBER: _ClassVar[int]
    data: _containers.RepeatedCompositeFieldContainer[_data_pb2.MediaRecord]
    session_id: str
    batch_id: str
    session_epoch: int
    def __init__(self, data: _Optional[_Iterable[_Union[_data_pb2.MediaRecord, _Mapping]]] = ..., session_id: _Optional[str] = ..., batch_id: _Optional[str] = ..., session_epoch: _Optional[int] = ...) -> None: ...

class UpsertHistogramsRequest(_message.Message):
    __slots__ = ("data", "session_id", "batch_id", "session_epoch")
    DATA_FIELD_NUMBER: _ClassVar[int]
    SESSION_ID_FIELD_NUMBER: _ClassVar[int]
    BATCH_ID_FIELD_NUMBER: _ClassVar[int]
    SESSION_EPOCH_FIELD_NUMBER: _ClassVar[int]
    data: _containers.RepeatedCompositeFieldContainer[_data_pb2.HistogramRecord]
    session_id: str
    batch_id: str
    session_epoch: int
    def __init__(self, data: _Optional[_Iterable[_Union[_data_pb2.HistogramRecord, _Mapping]]] = ..., session_id: _Optional[str] = ..., batch_id: _Optional[str] = ..., session_epoch: _Optional[int] = ...) -> None: ...

class UpsertLogsRequest(_message.Message):
    __slots__ = ("logs", "session_id", "batch_id", "session_epoch")
    LOGS_FIELD_NUMBER: _ClassVar[int]
    SESSION_ID_FIELD_NUMBER: _ClassVar[int]
    BATCH_ID_FIELD_NUMBER: _ClassVar[int]
    SESSION_EPOCH_FIELD_NUMBER: _ClassVar[int]
    logs: _containers.RepeatedCompositeFieldContainer[_log_pb2.LogRecord]
    session_id: str
    batch_id: str
    session_epoch: int
    def __init__(self, logs: _Optional[_Iterable[_Union[_log_pb2.LogRecord, _Mapping]]] = ..., session_id: _Optional[str] = ..., batch_id: _Optional[str] = ..., session_epoch: _Optional[int] = ...) -> None: ...

class UpsertSavesRequest(_message.Message):
    __slots__ = ("saves", "session_id", "batch_id", "session_epoch")
    SAVES_FIELD_NUMBER: _ClassVar[int]
    SESSION_ID_FIELD_NUMBER: _ClassVar[int]
    BATCH_ID_FIELD_NUMBER: _ClassVar[int]
    SESSION_EPOCH_FIELD_NUMBER: _ClassVar[int]
    saves: _containers.RepeatedCompositeFieldContainer[_save_pb2.SaveRecord]
    session_id: str
    batch_id: str
    session_epoch: int
    def __init__(self, saves: _Optional[_Iterable[_Union[_save_pb2.SaveRecord, _Mapping]]] = ..., session_id: _Optional[str] = ..., batch_id: _Optional[str] = ..., session_epoch: _Optional[int] = ...) -> None: ...

class DeliverRunFinishRequest(_message.Message):
    __slots__ = ("finish_record", "session_id", "session_epoch")
    FINISH_RECORD_FIELD_NUMBER: _ClassVar[int]
    SESSION_ID_FIELD_NUMBER: _ClassVar[int]
    SESSION_EPOCH_FIELD_NUMBER: _ClassVar[int]
    finish_record: _run_pb2.FinishRecord
    session_id: str
    session_epoch: int
    def __init__(self, finish_record: _Optional[_Union[_run_pb2.FinishRecord, _Mapping]] = ..., session_id: _Optional[str] = ..., session_epoch: _Optional[int] = ...) -> None: ...

class DeliverRunFinishResponse(_message.Message):
    __slots__ = ("success", "message")
    SUCCESS_FIELD_NUMBER: _ClassVar[int]
    MESSAGE_FIELD_NUMBER: _ClassVar[int]
    success: bool
    message: str
    def __init__(self, success: bool = ..., message: _Optional[str] = ...) -> None: ...

class GetOperationStatsRequest(_message.Message):
    __slots__ = ("session_id",)
    SESSION_ID_FIELD_NUMBER: _ClassVar[int]
    session_id: str
    def __init__(self, session_id: _Optional[str] = ...) -> None: ...

class GetOperationStatsResponse(_message.Message):
    __slots__ = ("success", "message", "stats")
    SUCCESS_FIELD_NUMBER: _ClassVar[int]
    MESSAGE_FIELD_NUMBER: _ClassVar[int]
    STATS_FIELD_NUMBER: _ClassVar[int]
    success: bool
    message: str
    stats: _operation_pb2.OperationStats
    def __init__(self, success: bool = ..., message: _Optional[str] = ..., stats: _Optional[_Union[_operation_pb2.OperationStats, _Mapping]] = ...) -> None: ...

class ConfirmRunFinishRequest(_message.Message):
    __slots__ = ("session_id", "session_epoch")
    SESSION_ID_FIELD_NUMBER: _ClassVar[int]
    SESSION_EPOCH_FIELD_NUMBER: _ClassVar[int]
    session_id: str
    session_epoch: int
    def __init__(self, session_id: _Optional[str] = ..., session_epoch: _Optional[int] = ...) -> None: ...

class ConfirmRunFinishResponse(_message.Message):
    __slots__ = ("success", "message")
    SUCCESS_FIELD_NUMBER: _ClassVar[int]
    MESSAGE_FIELD_NUMBER: _ClassVar[int]
    success: bool
    message: str
    def __init__(self, success: bool = ..., message: _Optional[str] = ...) -> None: ...

class ResumeRunSessionRequest(_message.Message):
    __slots__ = ("session_id", "resume_token")
    SESSION_ID_FIELD_NUMBER: _ClassVar[int]
    RESUME_TOKEN_FIELD_NUMBER: _ClassVar[int]
    session_id: str
    resume_token: str
    def __init__(self, session_id: _Optional[str] = ..., resume_token: _Optional[str] = ...) -> None: ...

class ResumeRunSessionResponse(_message.Message):
    __slots__ = ("success", "message", "epoch", "lease_ttl_ms")
    SUCCESS_FIELD_NUMBER: _ClassVar[int]
    MESSAGE_FIELD_NUMBER: _ClassVar[int]
    EPOCH_FIELD_NUMBER: _ClassVar[int]
    LEASE_TTL_MS_FIELD_NUMBER: _ClassVar[int]
    success: bool
    message: str
    epoch: int
    lease_ttl_ms: int
    def __init__(self, success: bool = ..., message: _Optional[str] = ..., epoch: _Optional[int] = ..., lease_ttl_ms: _Optional[int] = ...) -> None: ...
