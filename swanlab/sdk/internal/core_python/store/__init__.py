"""
@author: cunyue
@file: __init__.py
@time: 2025/6/5 16:32
@description: 记录的数据遵循LevelDB格式：https://github.com/google/leveldb/blob/main/doc/log_format.md
我们使用 crc32 计算数据校验和，crc32 相对轻量，且计算速度较快
DataStore 大致代码借鉴自 W&B

文件头版本区分了不同更新时的格式变化，这方面我们不会做向下兼容，即低版本文件不一定能被新版本读取，可以通过版本降级来区分不同版本号
"""

import struct
import threading
import zlib
from pathlib import Path
from typing import IO, Any, Optional, Protocol, Tuple

from typing_extensions import Union

from swanlab.exceptions import DataStoreError
from swanlab.sdk.internal.pkg import console, safe

__all__ = ["DataStoreWriter", "DataStoreWriterProtocol", "NullDataStoreWriter", "DataStoreReader", "DataStoreError"]

LEVELDBLOG_HEADER_LEN = 7
LEVELDBLOG_BLOCK_LEN = 32768
LEVELDBLOG_DATA_LEN = LEVELDBLOG_BLOCK_LEN - LEVELDBLOG_HEADER_LEN

LEVELDBLOG_FULL = 1
LEVELDBLOG_FIRST = 2
LEVELDBLOG_MIDDLE = 3
LEVELDBLOG_LAST = 4

LEVELDBLOG_HEADER_IDENT = b":SWL"
LEVELDBLOG_HEADER_MAGIC = 0xE1D6  # zlib.crc32(bytes("SwanLab", 'utf-8')) & 0xffff
LEVELDBLOG_HEADER_VERSION = 2

# 模块级 CRC 预计算，构造一次，读写两侧共用
_CRC = [0] * (LEVELDBLOG_LAST + 1)
for _x in range(1, LEVELDBLOG_LAST + 1):
    _CRC[_x] = zlib.crc32(bytes([_x])) & 0xFFFFFFFF


# ===========================================================================
# 写入
# ===========================================================================


class DataStoreWriterProtocol(Protocol):
    """数据写入协议。"""

    def open(self, filename: Union[Path, str]) -> None: ...

    def write(self, data: bytes) -> None: ...

    def ensure_flushed(self) -> None: ...

    def close(self) -> None: ...


class DataStoreWriter(DataStoreWriterProtocol):
    """追加写入器，持有一个长期打开的二进制文件句柄。

    同一个文件可能被多个线程写入（消费线程写训练记录，硬件监控线程写系统指标），
    因此 write/ensure_flushed/close 由同一把锁串行化：记录分块、文件写入与 _index
    更新必须在同一个临界区内完成，否则一条记录会被另一条记录从中间插入，CRC 校验失败。
    """

    def __init__(self):
        self._fp: Optional[IO[Any]] = None
        self._index: int = 0
        self._flush_offset: int = 0
        self._lock = threading.Lock()

    def open(self, filename: Union[Path, str]) -> None:
        """创建并初始化文件，文件已存在时抛出 FileExistsError。
        此方法异常安全，若 open 成功但 header 写入失败，会显式关闭句柄并删除未初始化完成的文件。
        """
        fp = open(filename, "xb")
        try:
            header = struct.pack("<4sHB", LEVELDBLOG_HEADER_IDENT, LEVELDBLOG_HEADER_MAGIC, LEVELDBLOG_HEADER_VERSION)
            assert len(header) == LEVELDBLOG_HEADER_LEN
            fp.write(header)
        except BaseException:
            # open 已成功，header 写入失败时显式关闭句柄并清理未初始化完成的文件
            try:
                fp.close()
            except OSError:
                pass
            try:
                Path(filename).unlink(missing_ok=True)
            except OSError:
                pass
            raise
        self._fp = fp
        self._index = len(header)

    def write(self, data: bytes) -> None:
        """写入任意字节，遵循 LevelDB log 分块规范。"""
        with self._lock:
            assert self._fp is not None, "writer is not open"
            offset = self._index % LEVELDBLOG_BLOCK_LEN
            space_left = LEVELDBLOG_BLOCK_LEN - offset
            data_used = 0
            data_left = len(data)
            # 剩余空间不足一个 header：填充 0，归位到下一个块
            if space_left < LEVELDBLOG_HEADER_LEN:
                self._fp.write(b"\x00" * space_left)
                self._index += space_left
                space_left = LEVELDBLOG_BLOCK_LEN
            # 数据可以放入当前块
            if data_left + LEVELDBLOG_HEADER_LEN <= space_left:
                self._write_record(data)
            # 否则分块写入
            else:
                data_room = space_left - LEVELDBLOG_HEADER_LEN
                self._write_record(data[:data_room], LEVELDBLOG_FIRST)
                data_used += data_room
                data_left -= data_room
                assert data_left, "data_left should be non-zero"
                while data_left > LEVELDBLOG_DATA_LEN:
                    self._write_record(data[data_used : data_used + LEVELDBLOG_DATA_LEN], LEVELDBLOG_MIDDLE)
                    data_used += LEVELDBLOG_DATA_LEN
                    data_left -= LEVELDBLOG_DATA_LEN
                self._write_record(data[data_used:], LEVELDBLOG_LAST)
        # 不在每次 write 后调用 flush/fsync：高频指标会产生大量磁盘 IO；文件位于 NAS 等网络文件系统时，
        # 网络重试还可能使写入线程长时间阻塞。正常关闭时由 close() 统一 flush；代价是进程异常退出时可能
        # 丢失尚在 Python 缓冲区中的尾部数据。若需要增强耐久性，应采用按批次或定时刷新，而非逐条刷新。
        # 后面用Go重写core时会考虑将本地持久化存储和远程上传分离在不同的channel中，避免阻塞写入线程，目前暂时注释掉flush/fsync
        # try:
        #     self._fp.flush()
        #     os.fsync(self._fp.fileno())
        # except OSError:
        #     pass
        # self._flush_offset = self._index

    def ensure_flushed(self) -> None:
        with self._lock:
            assert self._fp is not None, "writer is not open"
            self._fp.flush()

    def close(self) -> None:
        with self._lock:
            if self._fp is None:
                return
            self._fp.flush()
            self._fp.close()
            self._fp = None

    def _write_record(self, data: bytes, data_type: int = LEVELDBLOG_FULL) -> None:
        assert self._fp is not None
        assert len(data) + LEVELDBLOG_HEADER_LEN <= (LEVELDBLOG_BLOCK_LEN - self._index % LEVELDBLOG_BLOCK_LEN), (
            "not enough space to write new records"
        )
        checksum = zlib.crc32(data, _CRC[data_type]) & 0xFFFFFFFF
        self._fp.write(struct.pack("<IHB", checksum, len(data), data_type))
        if data:
            self._fp.write(data)
        self._index += LEVELDBLOG_HEADER_LEN + len(data)


class NullDataStoreWriter(DataStoreWriterProtocol):
    """空数据写入器，用于 skip_store：跳过所有本地文件操作。"""

    def open(self, filename: Union[Path, str]) -> None:
        """空操作，不创建本地文件。"""

    def write(self, data: bytes) -> None:
        """空操作，丢弃写入数据。"""

    def ensure_flushed(self) -> None:
        """空操作。"""

    def close(self) -> None:
        """空操作。"""


# ===========================================================================
# 读取
# ===========================================================================


class DataStoreReader:
    """顺序扫描读取器，实现迭代器协议。"""

    def __init__(self):
        self._fp: Optional[IO[Any]] = None
        self._index: int = 0

    def open(self, filename: Union[Path, str]) -> None:
        """打开文件并校验文件头。"""
        self._fp = open(filename, "rb")
        self._index = 0
        self._read_header()

    def scan(self) -> Optional[bytes]:
        """读取下一条完整记录，到达文件末尾时返回 None。"""
        assert self._fp is not None, "reader is not open"
        # 剩余空间不足一个 header：跳过填充字节
        offset = self._index % LEVELDBLOG_BLOCK_LEN
        space_left = LEVELDBLOG_BLOCK_LEN - offset
        if space_left < LEVELDBLOG_HEADER_LEN:
            pad = self._fp.read(space_left)
            assert pad == b"\x00" * space_left, "invalid padding"
            self._index += space_left
        record = self._read_record()
        if record is None:
            return None
        dtype, data = record
        if dtype == LEVELDBLOG_FULL:
            return data
        # 分块记录：连续读取直到 LAST
        assert dtype == LEVELDBLOG_FIRST, f"expected record type {LEVELDBLOG_FIRST}, got {dtype}"
        while True:
            record = self._read_record()
            if record is None:
                return None
            dtype, chunk = record
            data += chunk
            if dtype == LEVELDBLOG_LAST:
                return data
            assert dtype == LEVELDBLOG_MIDDLE, f"expected record type {LEVELDBLOG_MIDDLE}, got {dtype}"

    def close(self) -> None:
        assert self._fp is not None, "reader is not open"
        self._fp.close()
        self._fp = None

    def __iter__(self):
        assert self._fp is not None, "reader is not open"
        return self

    def __next__(self) -> bytes:
        try:
            record = self.scan()
        except DataStoreError as e:
            # 单条记录损坏通常意味着后续文件内容也不再可信；迭代器在最后一条有效记录处停止。
            console.debug(f"Failed to scan record, stopping iteration: {e}")
            raise StopIteration from e
        except Exception as e:
            # 未预期异常仍记录 trace，但不要把 StopIteration 这种迭代控制流放进 safe.block。
            with safe.block(message="Failed to scan record, stopping iteration"):
                raise
            raise StopIteration from e

        # scan 返回 None 表示正常 EOF，统一转换为迭代器协议。
        if record is None:
            raise StopIteration
        return record

    def _read_header(self) -> None:
        assert self._fp is not None
        header = self._fp.read(LEVELDBLOG_HEADER_LEN)
        assert len(header) == LEVELDBLOG_HEADER_LEN, (
            f"header is {len(header)} bytes instead of the expected {LEVELDBLOG_HEADER_LEN}"
        )
        ident, magic, version = struct.unpack("<4sHB", header)
        if ident != LEVELDBLOG_HEADER_IDENT:
            raise DataStoreError("Invalid header ident")
        if magic != LEVELDBLOG_HEADER_MAGIC:
            raise DataStoreError("Invalid header magic")
        if version != LEVELDBLOG_HEADER_VERSION:
            raise DataStoreError(
                f"Invalid run version: {version} (expected {LEVELDBLOG_HEADER_VERSION}). "
                "This file was created by an incompatible version of SwanLab SDK. "
                "Please use a matching SDK version to sync this run. "
                "For supported versions, see: https://docs.swanlab.cn/api/cli-swanlab-sync.html"
            )
        self._index += len(header)

    def _read_record(self) -> Optional[Tuple[int, bytes]]:
        assert self._fp is not None
        header = self._fp.read(LEVELDBLOG_HEADER_LEN)
        if len(header) == 0:
            return None
        assert len(header) == LEVELDBLOG_HEADER_LEN, (
            f"record header is {len(header)} bytes instead of the expected {LEVELDBLOG_HEADER_LEN}"
        )
        checksum, data_length, data_type = struct.unpack("<IHB", header)
        self._index += LEVELDBLOG_HEADER_LEN
        data = self._fp.read(data_length)
        if zlib.crc32(data, _CRC[data_type]) & 0xFFFFFFFF != checksum:
            raise DataStoreError("Invalid record checksum, data may be corrupt")
        self._index += data_length
        return int(data_type), data
