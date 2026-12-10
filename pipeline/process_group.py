"""Subprocess deadlines that include child processes."""
import os
import signal
import subprocess


def run_process_group(cmd, timeout, *, env=None):
    """Run a command with a deadline that also covers its worker processes.

    For example, killing only OCRmyPDF leaves Tesseract running. The new
    session lets the caller terminate the process group on timeout or Ctrl-C.
    """
    proc = subprocess.Popen(
        cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        start_new_session=True, env=env,
    )

    def _kill_tree():
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except (ProcessLookupError, PermissionError):
            pass                          # already gone

    try:
        stdout, stderr = proc.communicate(timeout=timeout)
    except BaseException:                 # KeyboardInterrupt, SystemExit, ...
        _kill_tree()
        proc.communicate()
        raise
    return subprocess.CompletedProcess(cmd, proc.returncode, stdout, stderr)
