"""
@author: cunyue
@file: consumer.py
@time: 2026/12/22
@description: 后台消费者缓冲设置
"""

from pydantic import BaseModel, ConfigDict, Field


class ConsumerSettings(BaseModel):
    max_buffered_records: int = Field(default=1_000_000, gt=0)
    """Maximum number of buffered records before dropping new records."""
    max_buffered_bytes: int = Field(default=512 * 1024 * 1024, gt=0)
    """Maximum serialized bytes of buffered records before dropping new records."""

    model_config = ConfigDict(frozen=True)
