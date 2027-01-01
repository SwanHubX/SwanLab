"""
@author: cunyue
@file: test_datastore.py
@time: 2026/3/13
@description: 测试 DataStoreWriter / NullDataStoreWriter / DataStoreReader（LevelDB log 格式）的读写行为
"""

import struct
import threading
from pathlib import Path
from typing import IO, Any, cast

import pytest

from swanlab.sdk.internal import store
from swanlab.sdk.internal.core_python.store import (
    LEVELDBLOG_BLOCK_LEN,
    LEVELDBLOG_DATA_LEN,
    LEVELDBLOG_HEADER_IDENT,
    LEVELDBLOG_HEADER_LEN,
    LEVELDBLOG_HEADER_MAGIC,
    LEVELDBLOG_HEADER_VERSION,
    DataStoreError,
    DataStoreReader,
    DataStoreWriter,
    NullDataStoreWriter,
)


def test_store_compatibility():
    assert DataStoreReader is store.DataStoreReader
    assert DataStoreWriter is store.DataStoreWriter


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------


def write_records(path: Path, *payloads: bytes) -> None:
    w = DataStoreWriter()
    w.open(str(path))
    for payload in payloads:
        w.write(payload)
    w.close()


def read_all(path: Path) -> list[bytes]:
    r = DataStoreReader()
    r.open(str(path))
    results = list(r)
    r.close()
    return results


# ---------------------------------------------------------------------------
# 写入 / 读取基本行为
# ---------------------------------------------------------------------------


class TestWriteAndScan:
    def test_single_record(self, tmp_path: Path):
        p = tmp_path / "test.swanlab"
        payload = b"hello swanlab"
        write_records(p, payload)
        assert read_all(p) == [payload]

    def test_multiple_records(self, tmp_path: Path):
        p = tmp_path / "test.swanlab"
        payloads = [b"record_1", b"record_2", b"record_3"]
        write_records(p, *payloads)
        assert read_all(p) == payloads

    def test_binary_payload(self, tmp_path: Path):
        """任意二进制（如 protobuf 序列化结果）可以原样读回。"""
        p = tmp_path / "test.swanlab"
        payload = bytes(range(256))
        write_records(p, payload)
        assert read_all(p) == [payload]

    def test_scan_returns_none_at_eof(self, tmp_path: Path):
        p = tmp_path / "test.swanlab"
        write_records(p, b"only_one")
        r = DataStoreReader()
        r.open(str(p))
        r.scan()  # 消费唯一一条
        assert r.scan() is None
        r.close()

    def test_empty_file_scan_returns_none(self, tmp_path: Path):
        """只有文件头、无数据记录时，scan 应立即返回 None。"""
        p = tmp_path / "test.swanlab"
        write_records(p)
        assert read_all(p) == []


# ---------------------------------------------------------------------------
# 大数据 / 跨块写入
# ---------------------------------------------------------------------------


class TestMultiBlockWrite:
    def test_record_spanning_two_blocks(self, tmp_path: Path):
        """数据大于单块可用空间，触发 FIRST / LAST 分块写入。"""
        p = tmp_path / "test.swanlab"
        payload = b"x" * (LEVELDBLOG_DATA_LEN + 1)
        write_records(p, payload)
        assert read_all(p) == [payload]

    def test_record_spanning_three_blocks(self, tmp_path: Path):
        """超过两块，触发 FIRST / MIDDLE / LAST 路径。"""
        p = tmp_path / "test.swanlab"
        payload = b"y" * (LEVELDBLOG_DATA_LEN * 2 + 1)
        write_records(p, payload)
        assert read_all(p) == [payload]

    def test_block_boundary_padding(self, tmp_path: Path):
        """写入数据使剩余空间不足一个 header，应插入 0 填充后继续写下一条。"""
        p = tmp_path / "test.swanlab"
        w = DataStoreWriter()
        w.open(str(p))
        # 先写一条撑到距块末尾恰好 < HEADER_LEN 的位置
        # 文件头占 7 字节，故首条 payload 大小 = BLOCK_LEN - HEADER_LEN*2 - 7
        first_len = LEVELDBLOG_BLOCK_LEN - LEVELDBLOG_HEADER_LEN * 2 - LEVELDBLOG_HEADER_LEN
        w.write(b"a" * first_len)
        second = b"b" * 10
        w.write(second)
        w.close()

        results = read_all(p)
        assert results[0] == b"a" * first_len
        assert results[1] == second


# ---------------------------------------------------------------------------
# 并发写入
# ---------------------------------------------------------------------------


class _PausingFile:
    """在「记录头已写出、记录数据未写出」处暂停，稳定复现两线程交错写入。"""

    def __init__(self, fp):
        self._fp = fp
        self._writes = 0
        self.header_written = threading.Event()
        self.resume = threading.Event()

    def write(self, data):
        self._writes += 1
        # 第 1 次是 chunk 头，第 2 次是 chunk 数据；在第 2 次之前留出窗口给另一个线程
        if self._writes == 2:
            self.header_written.set()
            self.resume.wait(timeout=0.3)
        return self._fp.write(data)

    def flush(self):
        return self._fp.flush()

    def close(self):
        return self._fp.close()


class TestConcurrentWrite:
    def test_record_is_not_interleaved_by_other_thread(self, tmp_path: Path):
        """一条记录会被另一线程从「头」与「数据」之间插入时，写入必须串行化。"""
        p = tmp_path / "concurrent.swanlab"
        first, second = b"training metric", b"system metric"
        w = DataStoreWriter()
        w.open(str(p))
        proxy = _PausingFile(w._fp)
        # 用代理包住文件句柄，以便在「记录头」与「记录数据」之间插入另一个线程的写入
        w._fp = cast(IO[Any], proxy)
        errors: list[BaseException] = []

        def write_first():
            try:
                w.write(first)
            except BaseException as e:  # pragma: no cover - 失败时由断言暴露
                errors.append(e)

        def write_second():
            assert proxy.header_written.wait(5)
            try:
                w.write(second)
            finally:
                # 无论是否拿到锁都要放行第一个线程，避免用例卡死
                proxy.resume.set()

        t = threading.Thread(target=write_first)
        t.start()
        write_second()
        t.join(timeout=5)
        w.close()

        assert not errors
        assert read_all(p) == [first, second]

    def test_multithreaded_writes_are_all_readable(self, tmp_path: Path):
        """多线程并发写入后，所有记录都能被完整读出。"""
        p = tmp_path / "concurrent.swanlab"
        w = DataStoreWriter()
        w.open(str(p))
        expected: list[bytes] = []
        errors: list[BaseException] = []
        lock = threading.Lock()

        def worker(k: int):
            try:
                for i in range(200):
                    payload = f"{k}-{i}".encode().ljust(64, b"x")
                    with lock:
                        expected.append(payload)
                    w.write(payload)
            except BaseException as e:  # pragma: no cover - 失败时由断言暴露
                errors.append(e)

        threads = [threading.Thread(target=worker, args=(k,)) for k in range(4)]
        for t in threads:
            t.start()
        for t in threads:
            t.join(timeout=30)
        w.close()

        assert not errors
        assert sorted(read_all(p)) == sorted(expected)


# ---------------------------------------------------------------------------
# 迭代器协议
# ---------------------------------------------------------------------------


class TestIterator:
    def test_for_loop(self, tmp_path: Path):
        p = tmp_path / "test.swanlab"
        payloads = [b"alpha", b"beta", b"gamma"]
        write_records(p, *payloads)
        r = DataStoreReader()
        r.open(str(p))
        result = list(r)
        r.close()
        assert result == payloads

    def test_iter_before_open_raises(self):
        """未 open 时，iter 应抛出 AssertionError。"""
        r = DataStoreReader()
        with pytest.raises(AssertionError):
            iter(r)


# ---------------------------------------------------------------------------
# 文件头校验
# ---------------------------------------------------------------------------


def _write_raw_header(path: Path, ident: bytes, magic: int, version: int):
    with open(path, "wb") as f:
        f.write(struct.pack("<4sHB", ident, magic, version))


class TestHeaderValidation:
    def test_invalid_ident(self, tmp_path: Path):
        p = tmp_path / "bad.swanlab"
        _write_raw_header(p, b"XXXX", LEVELDBLOG_HEADER_MAGIC, LEVELDBLOG_HEADER_VERSION)
        r = DataStoreReader()
        with pytest.raises(DataStoreError, match="ident"):
            r.open(str(p))

    def test_invalid_magic(self, tmp_path: Path):
        p = tmp_path / "bad.swanlab"
        _write_raw_header(p, LEVELDBLOG_HEADER_IDENT, 0x0000, LEVELDBLOG_HEADER_VERSION)  # type: ignore
        r = DataStoreReader()
        with pytest.raises(DataStoreError, match="magic"):
            r.open(str(p))

    def test_invalid_version(self, tmp_path: Path):
        p = tmp_path / "bad.swanlab"
        _write_raw_header(p, LEVELDBLOG_HEADER_IDENT, LEVELDBLOG_HEADER_MAGIC, 99)  # type: ignore
        r = DataStoreReader()
        with pytest.raises(DataStoreError, match="version"):
            r.open(str(p))

    def test_legacy_version_rejected(self, tmp_path: Path):
        """旧 SDK（v1）生成的文件应被拒绝，并提示版本不匹配。"""
        p = tmp_path / "legacy.swanlab"
        _write_raw_header(p, LEVELDBLOG_HEADER_IDENT, LEVELDBLOG_HEADER_MAGIC, 1)
        r = DataStoreReader()
        with pytest.raises(DataStoreError, match="version"):
            r.open(str(p))


# ---------------------------------------------------------------------------
# CRC 校验
# ---------------------------------------------------------------------------


class TestChecksumValidation:
    def test_corrupted_data_raises(self, tmp_path: Path):
        """翻转数据区某个字节，scan 时应抛出 DataStoreError。"""
        p = tmp_path / "test.swanlab"
        write_records(p, b"intact data")
        # 文件头 + record header 之后的第一个数据字节处注入错误
        corrupt_offset = LEVELDBLOG_HEADER_LEN * 2
        data = bytearray(p.read_bytes())
        data[corrupt_offset] ^= 0xFF
        p.write_bytes(bytes(data))

        r = DataStoreReader()
        r.open(str(p))
        with pytest.raises(DataStoreError, match="checksum"):
            r.scan()
        r.close()

    def test_iteration_stops_at_corrupted_record(self, tmp_path: Path):
        p = tmp_path / "test.swanlab"
        first = b"first"
        second = b"second"
        third = b"third"
        write_records(p, first, second, third)

        second_data_offset = LEVELDBLOG_HEADER_LEN + LEVELDBLOG_HEADER_LEN + len(first) + LEVELDBLOG_HEADER_LEN
        data = bytearray(p.read_bytes())
        data[second_data_offset] ^= 0xFF
        p.write_bytes(bytes(data))

        r = DataStoreReader()
        r.open(str(p))
        assert list(r) == [first]
        r.close()


# ---------------------------------------------------------------------------
# 文件管理
# ---------------------------------------------------------------------------


class TestFileHandling:
    def test_open_for_write_exclusive(self, tmp_path: Path):
        """文件已存在时，open 应抛出 FileExistsError。"""
        p = tmp_path / "test.swanlab"
        p.touch()
        w = DataStoreWriter()
        with pytest.raises(FileExistsError):
            w.open(str(p))
        assert w._fp is None

    def test_header_write_failure_cleans_up(self, tmp_path: Path, monkeypatch):
        """header 写入失败时应关闭句柄并删除未初始化完成的文件。"""
        p = tmp_path / "test.swanlab"
        real_open = open
        closed = []

        class BrokenFile:
            def __init__(self, fp):
                self._fp = fp

            def write(self, data):
                raise OSError("disk full")

            def close(self):
                closed.append(True)
                self._fp.close()

        def broken_open(filename, mode="r", *args, **kwargs):
            return BrokenFile(real_open(filename, mode, *args, **kwargs))

        monkeypatch.setattr("builtins.open", broken_open)

        w = DataStoreWriter()
        with pytest.raises(OSError, match="disk full"):
            w.open(str(p))

        assert w._fp is None
        assert w._index == 0
        assert closed == [True]
        assert not p.exists()

    def test_data_readable_after_close(self, tmp_path: Path):
        """close() 后数据应已落盘，可被 reader 完整读取。"""
        p = tmp_path / "test.swanlab"
        payload = b"persist me"
        write_records(p, payload)
        assert read_all(p) == [payload]

    def test_write_before_open_raises(self):
        """未 open 直接 write 应抛出 AssertionError。"""
        w = DataStoreWriter()
        with pytest.raises(AssertionError):
            w.write(b"data")

    def test_close_before_open_is_noop(self):
        """未 open 直接 close 应为空操作，便于失败路径统一清理。"""
        w = DataStoreWriter()
        w.close()
        assert w._fp is None

    def test_scan_before_open_raises(self):
        """未 open 直接 scan 应抛出 AssertionError。"""
        r = DataStoreReader()
        with pytest.raises(AssertionError):
            r.scan()


# ---------------------------------------------------------------------------
# skip_store（NullDataStoreWriter 空写入器，仅 online 模式合法）
# ---------------------------------------------------------------------------


class TestSkipMode:
    def test_open_does_not_create_file(self, tmp_path: Path):
        """open() 不创建文件。"""
        p = tmp_path / "skip.swanlab"
        w = NullDataStoreWriter()
        w.open(str(p))
        assert not p.exists()

    def test_write_is_noop(self, tmp_path: Path):
        """空写入器丢弃写入：不抛错、不落盘。"""
        p = tmp_path / "skip.swanlab"
        w = NullDataStoreWriter()
        w.open(str(p))
        w.write(b"record_1")
        w.close()
        assert not p.exists()

    def test_open_twice_is_noop(self, tmp_path: Path):
        """未启用 skip 时重复 open 抛 FileExistsError；启用后始终无副作用。"""
        p = tmp_path / "skip.swanlab"
        w = NullDataStoreWriter()
        w.open(str(p))
        w.open(str(p))
        assert not p.exists()
        w.close()

    def test_default_writer_still_persists(self, tmp_path: Path):
        """默认 skip=False 行为不变：文件照常创建、写入、可读回。"""
        p = tmp_path / "keep.swanlab"
        w = DataStoreWriter()
        w.open(str(p))
        w.write(b"persist me")
        w.close()
        assert p.exists()
        assert read_all(p) == [b"persist me"]
