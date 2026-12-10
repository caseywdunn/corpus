"""Native stages run under per-document deadlines, including their descendants."""
import json
import subprocess

import pytest

from pipeline import stage_worker
from pipeline.stages import _stage


def test_scan_worker_uses_config_and_returns_detection(tmp_path):
    import fitz
    path = tmp_path / "paper.pdf"
    with fitz.open() as doc:
        doc.new_page().insert_text((25, 40), "A short native text control. " * 8)
        doc.save(path)
    result = stage_worker.detect_scan_type(path, ocrmode="skip-text")
    assert result["ocr_mode"] == "skip_text"


@pytest.mark.parametrize("stage", ["scan_detection", "figure_pass3a_rois"])
def test_native_stage_deadline_records_timeout_and_preserves_file(tmp_path, monkeypatch, stage):
    source = tmp_path / "figures.json"
    source.write_text(json.dumps({"figures": []}))
    launcher = tmp_path / "slow-interpreter"
    launcher.write_text("#!/bin/sh\nsleep 60\n")
    launcher.chmod(0o755)
    monkeypatch.setattr(stage_worker.sys, "executable", str(launcher))
    monkeypatch.setitem(stage_worker.CONFIG["stage_timeouts"], stage, 0.1)
    summary = {}
    with pytest.raises(subprocess.TimeoutExpired):
        with _stage(summary, stage, hash_dir=tmp_path):
            stage_worker._run_stage(stage, source)
    assert summary["stage_failures"][0]["reason_code"] == "timeout"
    assert json.loads(source.read_text()) == {"figures": []}
    assert not list(tmp_path.glob(".stage-*"))
