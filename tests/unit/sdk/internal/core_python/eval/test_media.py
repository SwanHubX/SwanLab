"""评测媒体证据（图片/音频/视频）的本地校验、暂存与上传前语义。"""

from __future__ import annotations

import io
import struct
from pathlib import Path
from typing import Any

import pytest

from swanlab.sdk.internal.core_python.eval.errors import EvalErrorCode, EvalServerRejection
from swanlab.sdk.internal.core_python.eval.media import (
    MAX_AUDIO_BYTES,
    MAX_IMAGE_BYTES,
    MAX_MEDIA_BYTES_BY_MIME,
    MAX_MEDIA_DIMENSION,
    MAX_MEDIA_NAME_BYTES,
    MAX_MEDIA_PER_FIELD,
    MAX_VIDEO_BYTES,
    MIME_EXTENSIONS,
    detect_image_mime,
    detect_media_mime,
    house_media_payload,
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


def mp3_bytes() -> bytes:
    return b"ID3\x04\x00\x00\x00\x00\x00\x00" + b"\x00" * 16


def mp3_frame_bytes() -> bytes:
    return b"\xff\xfb\x90\x64" + b"\x00" * 16


def wav_bytes() -> bytes:
    return b"RIFF" + struct.pack("<I", 36) + b"WAVEfmt " + b"\x00" * 16


def mp4_bytes() -> bytes:
    return b"\x00\x00\x00\x18ftypisom" + b"\x00" * 12


def webm_bytes() -> bytes:
    return b"\x1a\x45\xdf\xa3" + b"\x00" * 16


class _NamedBytesIO(io.BytesIO):
    def __init__(self, data: bytes, name: str) -> None:
        super().__init__(data)
        self.name = name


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
        oversized = b"\x89PNG\r\n\x1a\n" + b"x" * MAX_IMAGE_BYTES
        with pytest.raises(ValueError, match="limit for image/png"):
            prepare_media({"input": oversized}, state_dir=tmp_path, eval_id="a" * 32)
        with pytest.raises(ValueError, match="not a supported image, audio or video"):
            prepare_media({"input": b"GIF89a"}, state_dir=tmp_path, eval_id="a" * 32)
        with pytest.raises(ValueError, match="empty"):
            prepare_media({"input": b""}, state_dir=tmp_path, eval_id="a" * 32)

    def test_mixed_media_slots_preserve_order_and_use_combined_eight_item_limit(self, tmp_path: Path) -> None:
        mixed = [
            png_bytes(32, 16),
            mp3_bytes(),
            jpeg_bytes(64, 48),
            wav_bytes(),
            webp_vp8x_bytes(120, 80),
            mp4_bytes(),
            webm_bytes(),
            mp3_frame_bytes(),
        ]
        state = tmp_path / "state"
        prepared = prepare_media({"input": mixed}, state_dir=state, eval_id="c" * 32)
        assert prepared is not None
        refs = prepared["input"]
        assert [item["mime_type"] for item in refs] == [
            "image/png",
            "audio/mpeg",
            "image/jpeg",
            "audio/wav",
            "image/webp",
            "video/mp4",
            "video/webm",
            "audio/mpeg",
        ]
        assert [MIME_EXTENSIONS[item["mime_type"]] for item in refs] == [
            "png",
            "mp3",
            "jpg",
            "wav",
            "webp",
            "mp4",
            "webm",
            "mp3",
        ]
        assert [(item.get("width"), item.get("height")) for item in refs] == [
            (32, 16),
            (None, None),
            (64, 48),
            (None, None),
            (120, 80),
            (None, None),
            (None, None),
            (None, None),
        ]
        for item, extension in zip(refs, ["png", "mp3", "jpg", "wav", "webp", "mp4", "webm", "mp3"]):
            assert item["local_file"].endswith(f".{extension}")

        with pytest.raises(ValueError, match="limit is 8"):
            prepare_media({"input": [*mixed, png_bytes()]}, state_dir=state, eval_id="d" * 32)

    def test_audio_and_video_size_limits_are_enforced_by_mime(
        self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import swanlab.sdk.internal.core_python.eval.media as media_module

        assert MAX_IMAGE_BYTES == 10 * 1024 * 1024
        assert MAX_AUDIO_BYTES == 25 * 1024 * 1024
        assert MAX_VIDEO_BYTES == 100 * 1024 * 1024
        assert MAX_MEDIA_BYTES_BY_MIME == {
            "image/png": MAX_IMAGE_BYTES,
            "image/jpeg": MAX_IMAGE_BYTES,
            "image/webp": MAX_IMAGE_BYTES,
            "audio/mpeg": MAX_AUDIO_BYTES,
            "audio/wav": MAX_AUDIO_BYTES,
            "video/mp4": MAX_VIDEO_BYTES,
            "video/webm": MAX_VIDEO_BYTES,
        }

        class _CountingStream(io.BytesIO):
            def __init__(self, data: bytes) -> None:
                super().__init__(data)
                self.bytes_read = 0

            def read(self, size: int | None = -1) -> bytes:
                chunk = super().read(size)
                self.bytes_read += len(chunk)
                return chunk

        cases = [
            ("image/png", png_bytes()),
            ("audio/mpeg", mp3_bytes()),
            ("audio/wav", wav_bytes()),
            ("video/mp4", mp4_bytes()),
            ("video/webm", webm_bytes()),
        ]
        for mime_type, header in cases:
            with monkeypatch.context() as patch:
                patch.setitem(media_module.MAX_MEDIA_BYTES_BY_MIME, mime_type, 72)
                stream = _CountingStream(header + b"\x00" * 1000)
                with pytest.raises(ValueError, match=f"limit for {mime_type}"):
                    prepare_media({"input": [stream]}, state_dir=tmp_path / "state", eval_id="e" * 32)
                assert stream.bytes_read == 73
                prepared = prepare_media(
                    {"input": [header + b"\x00" * (72 - len(header))]},
                    state_dir=tmp_path / "state",
                    eval_id="e" * 32,
                )
                assert prepared is not None
                assert prepared["input"][0]["size"] == 72

    def test_detects_supported_audio_and_video_signatures(self) -> None:
        for data, mime in [
            (png_bytes(), "image/png"),
            (jpeg_bytes(), "image/jpeg"),
            (webp_vp8x_bytes(), "image/webp"),
            (mp3_bytes(), "audio/mpeg"),
            (mp3_frame_bytes(), "audio/mpeg"),
            (wav_bytes(), "audio/wav"),
            (mp4_bytes(), "video/mp4"),
            (webm_bytes(), "video/webm"),
        ]:
            assert detect_media_mime(data) == mime
        for unsupported in (
            b"GIF89a",
            b"OggS" + b"\x00" * 16,
            b"fLaC" + b"\x00" * 16,
            b"\x00\x00\x00\x18ftypavif" + b"\x00" * 12,
            b"\x00\x00\x00\x18ftypM4A " + b"\x00" * 12,
            b"\x00\x00\x00\x18ftypqt  " + b"\x00" * 12,
            b"\x1a\x45\xdf\xa3" + b"\x00" * 16 + b"matroska",
            b"",
        ):
            assert detect_media_mime(unsupported) is None

    def test_failed_preparation_cleans_already_staged_files(self, tmp_path: Path) -> None:
        state = tmp_path / "state"
        with pytest.raises(ValueError):
            prepare_media({"input": [png_bytes(), b"GIF89a"]}, state_dir=state, eval_id="b" * 32)
        media_dir = state / "media" / ("b" * 32)
        assert not media_dir.exists() or not list(media_dir.iterdir())

    def test_name_and_dimension_limits_match_house(self, tmp_path: Path) -> None:
        state = tmp_path / "state"
        max_name = "a" * (MAX_MEDIA_NAME_BYTES - 4) + ".png"
        prepared = prepare_media(
            {"input": [_NamedBytesIO(png_bytes(MAX_MEDIA_DIMENSION, 1), max_name)]},
            state_dir=state,
            eval_id="1" * 32,
        )
        assert prepared is not None
        assert prepared["input"][0]["name"] == max_name
        assert (prepared["input"][0]["width"], prepared["input"][0]["height"]) == (MAX_MEDIA_DIMENSION, 1)

        with pytest.raises(ValueError, match="257 UTF-8 bytes"):
            prepare_media(
                {"input": [_NamedBytesIO(png_bytes(), "a" * (MAX_MEDIA_NAME_BYTES - 3) + ".png")]},
                state_dir=state,
                eval_id="2" * 32,
            )
        with pytest.raises(ValueError, match="limit is 256 bytes"):
            prepare_media(
                {"input": [_NamedBytesIO(png_bytes(), "图" * 86)]},
                state_dir=state,
                eval_id="3" * 32,
            )
        with pytest.raises(ValueError, match="control characters"):
            prepare_media(
                {"input": [_NamedBytesIO(png_bytes(), "bad\x01.png")]},
                state_dir=state,
                eval_id="4" * 32,
            )
        with pytest.raises(ValueError, match="control characters"):
            prepare_media(
                {"input": [_NamedBytesIO(png_bytes(), "bad\x7f.png")]},
                state_dir=state,
                eval_id="4" * 32,
            )
        c1_name = _NamedBytesIO(png_bytes(), "c1\x85.png")
        c1_prepared = prepare_media({"input": [c1_name]}, state_dir=state, eval_id="8" * 32)
        assert c1_prepared is not None
        assert c1_prepared["input"][0]["name"] == "c1\x85.png"
        with pytest.raises(ValueError, match=f"1..{MAX_MEDIA_DIMENSION}"):
            prepare_media({"input": [png_bytes(MAX_MEDIA_DIMENSION + 1, 1)]}, state_dir=state, eval_id="5" * 32)

    def test_log_sample_rejects_house_invalid_media_before_queueing(self, tmp_path: Path) -> None:
        run = make_run(tmp_path)
        invalid_cases = [
            (_NamedBytesIO(png_bytes(), "a" * 304), "limit is 256 bytes"),
            (_NamedBytesIO(png_bytes(), "bad\x01.png"), "control characters"),
            (png_bytes(100001, 1), f"1..{MAX_MEDIA_DIMENSION}"),
        ]
        for item, expected in invalid_cases:
            with pytest.raises(ValueError, match=expected):
                run.log_sample(sample_id="q_1", value=1.0, judged="correct", media={"input": [item]})
            assert [record.kind for record in run._queue.pending()] == ["create"]
        assert run.log_sample(sample_id="q_1", value=1.0, judged="correct", media={"input": [png_bytes()]}) is None

    def test_short_read_file_object_is_read_to_eof(self, tmp_path: Path) -> None:
        class _ShortReader:
            def __init__(self, data: bytes) -> None:
                self._buffer = io.BytesIO(data)
                self.name = "short.png"

            def read(self, size: int = -1) -> bytes:
                limit = 3 if size < 0 else min(size, 3)
                return self._buffer.read(limit)

        original = png_bytes(32, 16)
        prepared = prepare_media(
            {"input": [_ShortReader(original)]},
            state_dir=tmp_path / "state",
            eval_id="6" * 32,
        )
        assert prepared is not None
        staged = tmp_path / "state" / prepared["input"][0]["local_file"]
        assert staged.read_bytes() == original

    def test_failed_spool_replace_removes_tmp_file(self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        import swanlab.sdk.internal.core_python.eval.media as media_module

        def fail_replace(src: Any, dst: Any) -> None:
            raise OSError("replace failed")

        monkeypatch.setattr(media_module.os, "replace", fail_replace)
        state = tmp_path / "state"
        with pytest.raises(OSError, match="replace failed"):
            prepare_media({"input": [png_bytes()]}, state_dir=state, eval_id="7" * 32)
        media_dir = state / "media" / ("7" * 32)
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
        dataset_name="mnist",
        dataset_version="v1",
        scoring_rule_ref="exact_match@v1",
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


def test_duplicate_same_key_samples_keep_distinct_media_keys_during_one_flush(tmp_path: Path) -> None:
    transport = RecordingTransport()
    run = make_run(tmp_path, transport)
    run.log_sample(
        sample_id="q_1",
        value=0.1,
        judged="incorrect",
        media={"input": [png_bytes(8, 8)]},
    )
    run.log_sample(
        sample_id="q_1",
        value=0.9,
        judged="correct",
        media={"input": [png_bytes(16, 16)]},
    )
    assert run.flush() == 3
    samples = [payload for name, payload in transport.calls if name == "log_sample"]
    assert [sample["value"] for sample in samples] == [0.1, 0.9]
    keys = [sample["media"]["input"][0]["key"] for sample in samples]
    assert len(set(keys)) == 2  # 两条同键样本各自保留自己的媒体 key，未被另一条覆盖
    media_dir = tmp_path / "media" / run.eval_id
    assert not media_dir.exists() or not list(media_dir.iterdir())


def test_log_sample_uploads_mixed_image_audio_video_in_declared_order(tmp_path: Path) -> None:
    transport = _RunTransport()
    run = make_run(tmp_path, transport)
    run.log_sample(
        sample_id="q_1",
        value=1.0,
        judged="correct",
        media={
            "input": [png_bytes(32, 16), mp3_bytes(), mp4_bytes()],
            "output": [wav_bytes(), webm_bytes()],
        },
    )
    assert run.flush() == 2
    uploaded = [payload for name, payload in transport.calls if name == "upload_media"]
    assert [payload["mime_type"] for payload in uploaded] == [
        "image/png",
        "audio/mpeg",
        "video/mp4",
        "audio/wav",
        "video/webm",
    ]
    sample_payload = [payload for name, payload in transport.calls if name == "log_sample"][0]
    refs = house_media_payload(sample_payload["media"])
    assert refs is not None
    assert [item["key"].rsplit(".", 1)[-1] for item in refs["input"]] == ["png", "mp3", "mp4"]
    assert [item["key"].rsplit(".", 1)[-1] for item in refs["output"]] == ["wav", "webm"]
    assert refs["input"][0]["mimeType"] == "image/png"
    assert (refs["input"][0]["width"], refs["input"][0]["height"]) == (32, 16)
    for item in refs["input"][1:] + refs["output"]:
        assert "width" not in item and "height" not in item
        assert "local_file" not in item and "size" not in item
        assert "url" not in item and "fields" not in item
    assert run._queue.pending() == []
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
        dataset_name="mnist",
        dataset_version="v1",
        scoring_rule_ref="exact_match@v1",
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
    assert run.log_sample(sample_id="q_1", value=1.0, judged="correct") is None
    media_dir = tmp_path / "media" / run.eval_id
    assert not media_dir.exists() or not list(media_dir.iterdir())


@pytest.mark.parametrize("code", [EvalErrorCode.INVALID_MEDIA, EvalErrorCode.MEDIA_OBJECT_INVALID])
def test_media_dead_sample_rejection_releases_id_and_can_be_resubmitted(tmp_path: Path, code: EvalErrorCode) -> None:
    class _RejectOnce(RecordingTransport):
        def __init__(self) -> None:
            super().__init__()
            self.rejected = False

        def log_sample(self, payload: dict[str, Any]) -> None:
            if not self.rejected:
                self.rejected = True
                raise EvalServerRejection(code, sample_id="q_1", message=f"{code.value} q_1")
            super().log_sample(payload)

    transport = _RejectOnce()
    run = make_run(tmp_path, transport)
    run.log_sample(sample_id="q_1", value=1.0, judged="correct", media={"input": [png_bytes()]})
    with pytest.raises(EvalServerRejection) as excinfo:
        run.flush()
    assert excinfo.value.code is code
    assert excinfo.value.retryable is False
    assert excinfo.value.sample_id == "q_1"
    assert run._queue.pending() == []
    media_dir = tmp_path / "media" / run.eval_id
    assert not media_dir.exists() or not list(media_dir.iterdir())

    run.log_sample(sample_id="q_1", value=1.0, judged="correct", media={"input": [png_bytes(8, 8)]})
    run.report(metric="accuracy", avg_value=1.0)
    run.finish()
    assert run.flush() == 3
    assert run._queue.pending() == []


def test_media_storage_unavailable_keeps_uploaded_key_and_retries_without_reupload(tmp_path: Path) -> None:
    class _StorageBusyOnce(RecordingTransport):
        def __init__(self) -> None:
            super().__init__()
            self.failed = False

        def log_sample(self, payload: dict[str, Any]) -> None:
            if not self.failed:
                self.failed = True
                raise EvalServerRejection(
                    EvalErrorCode.MEDIA_STORAGE_UNAVAILABLE,
                    sample_id="q_1",
                    message="object storage unavailable",
                )
            super().log_sample(payload)

    transport = _StorageBusyOnce()
    run = make_run(tmp_path, transport)
    run.log_sample(sample_id="q_1", value=1.0, judged="correct", media={"input": [png_bytes()]})
    with pytest.raises(EvalServerRejection) as excinfo:
        run.flush()
    assert excinfo.value.code is EvalErrorCode.MEDIA_STORAGE_UNAVAILABLE
    assert excinfo.value.retryable is True
    pending = run._queue.pending()
    assert [record.kind for record in pending] == ["sample"]
    assert pending[0].payload["media"]["input"][0]["key"]
    uploads_before = sum(1 for name, _ in transport.calls if name == "upload_media")
    assert uploads_before == 1
    media_dir = tmp_path / "media" / run.eval_id
    assert not media_dir.exists() or not list(media_dir.iterdir())

    assert run.flush() == 1
    assert sum(1 for name, _ in transport.calls if name == "upload_media") == uploads_before
    assert run._queue.pending() == []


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
        dataset_name="mnist",
        dataset_version="v1",
        scoring_rule_ref="exact_match@v1",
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
