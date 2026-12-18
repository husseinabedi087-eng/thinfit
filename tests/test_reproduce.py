"""Checks of the reproduce.py entry point (no analysis or fit is run)."""
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import reproduce  # noqa: E402


def _run(*args):
    return subprocess.run([sys.executable, os.path.join(ROOT, "reproduce.py"), *args],
                          cwd=ROOT, capture_output=True, text=True)


def test_every_step_script_exists():
    for _, cmd, _ in reproduce.ANALYSIS:
        assert os.path.exists(os.path.join(ROOT, "examples", cmd[0])), cmd[0]
    for cmds in reproduce.RERUN.values():
        for cmd in cmds:
            assert os.path.exists(os.path.join(ROOT, "examples", cmd[0])), cmd[0]


def test_list():
    r = _run("--list")
    assert r.returncode == 0
    for name, _, _ in reproduce.ANALYSIS:
        assert name in r.stdout


def test_rerun_refuses_stored_results():
    for out in ("results/revision", "results/full/x", "results/measured"):
        r = _run("rerun", "oom", "--out", out)
        assert r.returncode != 0 and "refusing" in (r.stderr + r.stdout)


def test_unknown_step():
    r = _run("--only", "nosuchstep")
    assert r.returncode != 0


def test_rruff_checksums_listed():
    with open(os.path.join(ROOT, "data", "rruff", "SHA256SUMS"), encoding="utf-8") as fh:
        lines = [ln.split() for ln in fh if ln.strip()]
    assert len(lines) == 4 and all(len(d) == 64 for d, _ in lines)
