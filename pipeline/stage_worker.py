"""Run native scan detection and figure OCR in killable process groups."""
from __future__ import annotations

import json
import logging
import os
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

from .config import CONFIG
from .process_group import run_process_group


def _run_stage(stage, path, **options):
    # Start a fresh interpreter on both Linux and macOS. Native PDF calls
    # can spin without yielding to a Python signal handler.
    with TemporaryDirectory(dir=path.parent, prefix=".stage-") as tmp:
        request = Path(tmp) / "request.json"
        result_file = Path(tmp) / "result.json"
        request.write_text(json.dumps({
            "stage": stage, "path": str(path.resolve()), "options": options,
            "ocr": CONFIG["ocr"],
        }), encoding="utf-8")
        command = [sys.executable, "-m", "pipeline.stage_worker", str(request.resolve())]
        # The caller may be running an editable checkout from a corpuscle.
        package_root = str(Path(__file__).resolve().parents[1])
        env = os.environ.copy()
        env["PYTHONPATH"] = os.pathsep.join(filter(None, [package_root, env.get("PYTHONPATH")]))
        result = run_process_group(command, CONFIG["stage_timeouts"][stage], env=env)
        if result.stderr:
            logging.getLogger(__name__).info("%s", result.stderr.rstrip())
        result.check_returncode()
        if stage == "scan_detection":
            return json.loads(result_file.read_text(encoding="utf-8"))
        os.replace(request.with_name("figures.json"), path)


def detect_scan_type(path, **options):
    return _run_stage("scan_detection", path, **options)


def annotate_figure_rois(path):
    _run_stage("figure_pass3a_rois", path)


def main(request_file):
    request = json.loads(request_file.read_text(encoding="utf-8"))
    CONFIG["ocr"] = request["ocr"]
    path = Path(request["path"])
    if request["stage"] == "scan_detection":
        from .scan import detect_scan_type
        result = detect_scan_type(path, **request["options"])
        request_file.with_name("result.json").write_text(json.dumps(result), encoding="utf-8")
    elif request["stage"] == "figure_pass3a_rois":
        from .figure_passes import _pass3a_annotate_rois
        # Publish only after the complete stage succeeds. The parent cleans
        # up this directory even if it kills us during serialization.
        staged = request_file.with_name("figures.json")
        shutil.copyfile(path, staged)
        _pass3a_annotate_rois(staged)
    else:
        raise ValueError(f"Unknown stage {request['stage']!r}")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main(Path(sys.argv[1]))
