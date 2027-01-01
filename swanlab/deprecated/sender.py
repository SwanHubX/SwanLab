"""保留旧发送器导入路径，兼容实现由 Python Core 维护。"""

from swanlab.sdk.internal.core_python.transport.legacy import DeprecatedHttpRecordSender
from swanlab.sdk.internal.core_python.transport.legacy import encode_desprecated_column as encode_desprecated_column
from swanlab.sdk.internal.core_python.transport.legacy import upload_deprecated_columns as upload_deprecated_columns

__all__ = ["DeprecatedHttpRecordSender"]
