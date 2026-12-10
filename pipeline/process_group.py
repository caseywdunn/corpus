"""Subprocess deadlines that include child processes."""
import os
import signal
import subprocess


def run_process_group(cmd, timeout, *, env=None):
    """Run ocrmypdf, and take its Tesseract workers down with it (#209).

    ``subprocess.run(..., timeout=)`` kills the direct child only. ocrmypdf's
    Tesseract workers are *grandchildren*, so on a timeout they were reparented
    to PID 1 and kept running — holding ~20 GB on the host that reported this,
    long after the pipeline had given up on the document.

    Running ocrmypdf in its own process group makes the whole tree killable in
    one call. The cost is that a terminal signal no longer reaches it by
    itself, so ``KeyboardInterrupt`` is forwarded explicitly; without that,
    Ctrl-C would leave exactly the orphans this is meant to prevent.

    A ``SIGKILL`` delivered to the pipeline from outside still cannot be
    handled here — nothing can — but that is now the only path that orphans
    the tree.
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
    except subprocess.TimeoutExpired:
        _kill_tree()
        proc.communicate()                # reap, so no zombie is left behind
        raise
    except BaseException:                 # KeyboardInterrupt, SystemExit, ...
        _kill_tree()
        proc.communicate()
        raise
    return subprocess.CompletedProcess(cmd, proc.returncode, stdout, stderr)
