"""评测图片证据的本地校验、暂存与上传前语义。"""

from __future__ import annotations

import io
import struct
from pathlib import Path
from typing import Any

import pytest

from swanlab.sdk.internal.core_python.eval.errors import EvalErrorCode, EvalServerRejection
from swanlab.sdk.internal.core_python.eval.media import (
    MAX_MEDIA_BYTES,
    MAX_MEDIA_PER_FIELD,
    detect_image_mime,
    prepare_media,
    read_image_dimensions,
)
from swanlab.sdk.internal.core_python.eval.run import EvalRun
from swanlab.sdk.internal.core_python.eval.transport import RecordingTransport


def png_bytes(width: int = 32, height: int = 16) -> bytes:
    return (
        b"\x89PNG\r\n\x1a\n"
        + struct.pack(">I", 13)
        + b"IHDR"
        + struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0)
        + b"\x00\x00\x00\x00"
    )


def jpeg_bytes(width: int = 64, height: int = 48) -> bytes:
    return (
        b"\xff\xd8\xff\xc0"
        + struct.pack(">H", 11)
        + b"\x08"
        + struct.pack(">HH", height, width)
        + b"\x01\x01\x11\x00\xff\xd9"
    )


def webp_vp8x_bytes(width: int = 120, height: int = 80) -> bytes:
    return (
        b"RIFF"
        + struct.pack("<I", 22)
        + b"WEBP"
        + b"VP8X"
        + struct.pack("<I", 10)
        + b"\x00\x00\x00\x00"
        + (width - 1).to_bytes(3, "little")
        + (height - 1).to_bytes(3, "little")
    )


class TestImageValidation:
    @pytest.mark.parametrize(
        ("data", "mime", "size"),
        [
            (png_bytes(32, 16), "image/png", (32, 16)),
            (jpeg_bytes(64, 48), "image/jpeg", (64, 48)),
            (webp_vp8x_bytes(120, 80), "image/webp", (120, 80)),
        ],
    )
    def test_supported_formats_and_dimensions(self, data: bytes, mime: str, size: tuple[int, int]) -> None:
        assert detect_image_mime(data) == mime
        assert read_image_dimensions(data, mime) == size

    def test_unsupported_or_empty_bytes_are_rejected(self) -> None:
        assert detect_image_mime(b"GIF89a") is None
        assert detect_image_mime(b"") is None

    def test_accepts_path_bytes_and_file_object_and_stages_a_copy(self, tmp_path: Path) -> None:
        source_path = tmp_path / "input.png"
        source_path.write_bytes(png_bytes())
        data = jpeg_bytes()
        file_obj = io.BytesIO(webp_vp8x_bytes())
        prepared = prepare_media(
            {"input": [str(source_path), data], "output": file_obj},
            state_dir=tmp_path / "state",
            eval_id="a" * 32,
        )
        assert prepared is not None
        assert list(prepared) == ["input", "output"]
        assert len(prepared["input"]) == 2
        first, second = prepared["input"]
        assert first["name"] == "input.png"
        assert first["mime_type"] == "image/png"
        assert (first["width"], first["height"]) == (32, 16)
        assert second["mime_type"] == "image/jpeg"
        assert "name" not in second
        assert prepared["output"][0]["mime_type"] == "image/webp"
        assert (prepared["output"][0]["width"], prepared["output"][0]["height"]) == (120, 80)
        staged = tmp_path / "state" / first["local_file"]
        assert staged.read_bytes() == png_bytes()
        # 队列描述里没有原始字节 / base64
        assert "data" not in first

    def test_explicit_empty_list_is_preserved(self, tmp_path: Path) -> None:
        prepared = prepare_media({"input": []}, state_dir=tmp_path, eval_id="a" * 32)
        assert prepared == {"input": []}

    def test_unknown_role_and_count_and_size_limits(self, tmp_path: Path) -> None:
        with pytest.raises(ValueError, match="unknown media role"):
            prepare_media({"other": [png_bytes()]}, state_dir=tmp_path, eval_id="a" * 32)
        too_many = [png_bytes()] * (MAX_MEDIA_PER_FIELD + 1)
        with pytest.raises(ValueError, match="limit is 8"):
            prepare_media({"input": too_many}, state_dir=tmp_path, eval_id="a" * 32)
        oversized = b"\x89PNG\r\n\x1a\n" + b"x" * MAX_MEDIA_BYTES
        with pytest.raises(ValueError, match="10MB"):
            prepare_media({"input": oversized}, state_dir=tmp_path, eval_id="a" * 32)
        with pytest.raises(ValueError, match="not a supported image"):
            prepare_media({"input": b"GIF89a"}, state_dir=tmp_path, eval_id="a" * 32)
        with pytest.raises(ValueError, match="empty"):
            prepare_media({"input": b""}, state_dir=tmp_path, eval_id="a" * 32)

    def test_failed_preparation_cleans_already_staged_files(self, tmp_path: Path) -> None:
        state = tmp_path / "state"
        with pytest.raises(ValueError):
            prepare_media({"input": [png_bytes(), b"GIF89a"]}, state_dir=state, eval_id="b" * 32)
        media_dir = state / "media" / ("b" * 32)
        assert not media_dir.exists() or not list(media_dir.iterdir())


class _RunTransport(RecordingTransport):
    def __init__(self, *, fail_upload: int = 0, fail_sample: int = 0) -> None:
        super().__init__()
        self.fail_upload = fail_upload
        self.fail_sample = fail_sample
        self.upload_attempts = 0
        self.sample_attempts = 0

    def upload_media(self, payload: dict[str, Any]) -> str:
        self.upload_attempts += 1
        if self.upload_attempts <= self.fail_upload:
            raise ConnectionError("policy/upload endpoint dropped")
        return super().upload_media(payload)

    def log_sample(self, payload: dict[str, Any]) -> None:
        self.sample_attempts += 1
        if self.sample_attempts <= self.fail_sample:
            raise ConnectionError("sample write dropped")
        super().log_sample(payload)


def make_run(tmp_path: Path, transport: Any = None) -> EvalRun:
    return EvalRun(
        run_id="run-1",
        step=1,
        dataset="mnist",
        dataset_version="v1",
        scoring_rule="exact_match@v1",
        metric="accuracy",
        manifest_digest="d" * 64,
        project_id="proj_cuid_1",
        state_dir=tmp_path,
        transport=transport or RecordingTransport(),
    )


def test_log_sample_stages_media_and_flush_uploads_before_sending_the_sample(tmp_path: Path) -> None:
    transport = _RunTransport()
    run = make_run(tmp_path, transport)
    run.log_sample(
        sample_id="q_1",
        value=1.0,
        judged="correct",
        media={"input": [png_bytes(32, 16), jpeg_bytes(64, 48)], "output": io.BytesIO(webp_vp8x_bytes())},
    )
    # 调用点不发网络请求，只落本地队列 + 本地文件
    assert transport.calls == []
    pending = run._queue.pending()
    sample_record = [r for r in pending if r.kind == "sample"][0]
    staged_media = sample_record.payload["media"]
    assert "url" not in sample_record.payload
    assert "fields" not in sample_record.payload
    for item in staged_media["input"]:
        assert (tmp_path / item["local_file"]).is_file()
        assert "key" not in item

    assert run.flush() == 2  # create + sample（上传是样本写前的前置步骤，不算队列记录）
    names = [name for name, _ in transport.calls]
    assert names == ["create", "upload_media", "upload_media", "upload_media", "log_sample"]
    uploaded = [payload for name, payload in transport.calls if name == "upload_media"]
    assert [p["mime_type"] for p in uploaded] == ["image/png", "image/jpeg", "image/webp"]
    assert all(p["project_id"] == "proj_cuid_1" and p["eval_id"] == run.eval_id for p in uploaded)
    assert uploaded[0]["data"] == png_bytes(32, 16)
    sample_payload = [payload for name, payload in transport.calls if name == "log_sample"][0]
    refs = sample_payload["media"]
    assert [r["key"] for r in refs["input"]] == [
        f"eval-media/proj_cuid_1/{run.eval_id}/test-1.png",
        f"eval-media/proj_cuid_1/{run.eval_id}/test-2.jpg",
    ]
    assert refs["output"][0]["mime_type"] == "image/webp"
    assert all("url" not in r and "fields" not in r and r["key"] for refs_ in refs.values() for r in refs_)
    assert not (tmp_path / "media" / run.eval_id).exists() or not list((tmp_path / "media" / run.eval_id).iterdir())


def test_upload_failure_keeps_sample_queued_and_reacquires_on_retry(tmp_path: Path) -> None:
    transport = _RunTransport(fail_upload=1)
    run = make_run(tmp_path, transport)
    run.log_sample(sample_id="q_1", value=1.0, judged="correct", media={"input": [png_bytes()]})
    assert run.flush() == 1  # create 成功，第一张上传失败
    assert transport.sample_attempts == 0
    pending = run._queue.pending()
    assert [r.kind for r in pending] == ["sample"]
    assert "key" not in pending[0].payload["media"]["input"][0]
    assert run.flush() == 1  # 重新领取 policy + 写出剩余的那条 sample 记录
    assert transport.upload_attempts == 2
    assert transport.sample_attempts == 1
    assert run._queue.pending() == []


def test_uploaded_key_is_reused_after_sample_write_fails_even_across_restart(tmp_path: Path) -> None:
    transport = _RunTransport(fail_sample=1)
    run = make_run(tmp_path, transport)
    run.log_sample(sample_id="q_1", value=1.0, judged="correct", media={"input": [png_bytes()]})
    assert run.flush() == 1  # create 成功，上传成功，sample 写失败
    assert transport.upload_attempts == 1
    assert transport.sample_attempts == 1
    restarted = EvalRun(
        run_id="run-1",
        step=1,
        dataset="mnist",
        dataset_version="v1",
        scoring_rule="exact_match@v1",
        metric="accuracy",
        manifest_digest="d" * 64,
        project_id="proj_cuid_1",
        eval_id=run.eval_id,
        state_dir=tmp_path,
        transport=transport,
    )
    assert restarted.flush() == 1  # 复用已上传 key，不重新上传
    assert transport.upload_attempts == 1
    assert transport.sample_attempts == 2
    sent_sample = [payload for name, payload in transport.calls if name == "log_sample"][-1]
    assert sent_sample["media"]["input"][0]["key"].startswith(f"eval-media/proj_cuid_1/{run.eval_id}/")


def test_explicit_empty_media_list_reaches_sample_without_upload(tmp_path: Path) -> None:
    transport = RecordingTransport()
    run = make_run(tmp_path, transport)
    run.log_sample(sample_id="q_1", value=1.0, judged="correct", media={"input": []})
    run.flush()
    assert [name for name, _ in transport.calls] == ["create", "log_sample"]
    sample_payload = transport.calls[-1][1]
    assert sample_payload["media"] == {"input": []}


def test_dead_sample_rejection_cleans_staged_media_and_releases_the_id(tmp_path: Path) -> None:
    class _RejectSample(RecordingTransport):
        def log_sample(self, payload: dict[str, Any]) -> None:
            raise EvalServerRejection(EvalErrorCode.INVALID_SAMPLE)

    transport = _RejectSample()
    run = make_run(tmp_path, transport)
    run.log_sample(sample_id="q_1", value=1.0, judged="correct", media={"input": [png_bytes()]})
    with pytest.raises(EvalServerRejection):
        run.flush()
    assert run.log_sample(sample_id="q_1", value=1.0, judged="correct") == 1
    media_dir = tmp_path / "media" / run.eval_id
    assert not media_dir.exists() or not list(media_dir.iterdir())


def test_sample_id_retry_after_invalid_media_can_be_logged_cleanly(tmp_path: Path) -> None:
    run = make_run(tmp_path)
    with pytest.raises(ValueError):
        run.log_sample(sample_id="q_1", value=1.0, judged="correct", media={"input": [b"GIF89a"]})
    assert [r.kind for r in run._queue.pending()] == ["create"]
    run.log_sample(sample_id="q_1", value=1.0, judged="correct", media={"input": [png_bytes()]})
    assert [r.kind for r in run._queue.pending()] == ["create", "sample"]


def test_path_media_is_snapshotted_at_log_sample_time(tmp_path: Path) -> None:
    source = tmp_path / "source.png"
    original = png_bytes(32, 16)
    source.write_bytes(original)
    transport = RecordingTransport()
    run = make_run(tmp_path / "state", transport)
    run.log_sample(sample_id="q_1", value=1.0, judged="correct", media={"input": [source]})
    source.write_bytes(jpeg_bytes())  # 调用后源文件变化不影响队列里的快照
    run.flush()
    uploaded = [payload for name, payload in transport.calls if name == "upload_media"][0]
    assert uploaded["data"] == original
    assert uploaded["mime_type"] == "image/png"


def test_queued_media_uploads_after_restart_without_prior_key(tmp_path: Path) -> None:
    transport = RecordingTransport()
    run = make_run(tmp_path, transport)
    run.log_sample(sample_id="q_1", value=1.0, judged="correct", media={"input": [png_bytes()]})
    restarted = EvalRun(
        run_id="run-1",
        step=1,
        dataset="mnist",
        dataset_version="v1",
        scoring_rule="exact_match@v1",
        metric="accuracy",
        manifest_digest="d" * 64,
        project_id="proj_cuid_1",
        eval_id=run.eval_id,
        state_dir=tmp_path,
        transport=transport,
    )
    assert restarted.flush() == 2
    assert [name for name, _ in transport.calls] == ["create", "upload_media", "log_sample"]


def test_nonretryable_upload_error_surfaces_and_keeps_the_sample_queued(tmp_path: Path) -> None:
    from swanlab.sdk.internal.core_python.eval.errors import EvalMediaUploadError

    class _Unsupported(RecordingTransport):
        def upload_media(self, payload: dict[str, Any]) -> str:
            raise EvalMediaUploadError("MEDIA_UPLOAD_UNSUPPORTED", retryable=False)

    transport = _Unsupported()
    run = make_run(tmp_path, transport)
    run.log_sample(sample_id="q_1", value=1.0, judged="correct", media={"input": [png_bytes()]})
    with pytest.raises(EvalMediaUploadError):
        run.flush()
    assert [r.kind for r in run._queue.pending()] == ["sample"]
    assert [name for name, _ in transport.calls] == ["create"]
