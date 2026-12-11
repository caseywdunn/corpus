"""A failed required OCR must have a diagnostic and stay eligible for resume."""
import subprocess
from pathlib import Path

import pytest

from pipeline import scan
from pipeline.stages import _stage, _should_run_stage


@pytest.fixture
def preparation(tmp_path, monkeypatch):
    import fitz
    from pipeline import native_text_recovery, source_spacing_recovery
    source = tmp_path / "source.pdf"
    with fitz.open() as pdf:
        pdf.new_page()
        pdf.save(source)
    monkeypatch.setattr(native_text_recovery, "inspect_native_text_regions",
                        lambda *args: {"candidate_count": 0, "unresolved": []})
    monkeypatch.setattr(source_spacing_recovery, "inspect_source_spacing",
                        lambda *args: {"candidate_count": 0, "unresolved": []})
    monkeypatch.setattr(scan.shutil, "which", lambda name: "/mock/" + name)
    monkeypatch.setattr(scan, "_report_ocr_page_loss", lambda *args: {})
    detection = dict(needs_ocr=True, ocr_mode="redo_ocr", ocrlang_honored=True,
                     tesseract_packs=["eng"])
    return source, tmp_path / "processed.pdf", detection


def test_exhausted_ocr_retries_remain_retryable(preparation, monkeypatch):
    source, output, detection = preparation
    root = source.parent
    output.write_bytes(b"previous prepared file")
    summary = {}
    codes = iter([4, 4, 4, 0])

    def run(cmd, timeout):
        code = next(codes)
        Path(cmd[-1]).write_bytes(b"invalid" if code else source.read_bytes())
        return subprocess.CompletedProcess(cmd, code, "", "x" * 1000 + "validation error")

    monkeypatch.setattr(scan, "_run_ocr", run)

    def should_run():
        return _should_run_stage("pdf_preparation", hash_dir=root, resume=True,
                                 expected_fingerprint={}, processing_summary={})

    with pytest.raises(scan.OCRPreparationError):
        with _stage(summary, "pdf_preparation", hash_dir=root):
            scan.prepare_pdf(source, detection, output)
    assert should_run()
    assert output.read_bytes() == b"previous prepared file"
    attempts = summary["stage_failures"][0]["ocr_attempts"]
    assert [(a["mode"], a["exit_code"]) for a in attempts] == [
        ("--redo-ocr", 4), ("--force-ocr", 4)]
    assert all((root / a["stderr_file"]).read_text().endswith("validation error")
               for a in attempts)
    with _stage({}, "pdf_preparation", hash_dir=root):
        scan.prepare_pdf(source, detection, output)
    assert output.read_bytes() == source.read_bytes()
    assert not should_run()


@pytest.mark.parametrize("missing", ["executable", "packs"])
def test_required_ocr_cannot_succeed_without_prerequisites(preparation, monkeypatch, missing):
    source, output, detection = preparation
    if missing == "executable":
        monkeypatch.setattr(scan.shutil, "which", lambda _: None)
    else:
        detection["tesseract_packs"] = []
    with pytest.raises((FileNotFoundError, RuntimeError), match="Required OCR unavailable"):
        scan.prepare_pdf(source, detection, output)
    assert not output.exists()
