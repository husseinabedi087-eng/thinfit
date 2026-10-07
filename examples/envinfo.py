"""Record the software and hardware environment of a run (appended to results/environment.txt)."""
import datetime
import os
import platform
import subprocess
import sys


def _cpu_name():
    if sys.platform == "win32":
        try:
            import winreg
            key = winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,
                                 r"HARDWARE\DESCRIPTION\System\CentralProcessor\0")
            return winreg.QueryValueEx(key, "ProcessorNameString")[0].strip()
        except OSError:
            pass
    return platform.processor() or "unknown"


def _run(cmd):
    try:
        return subprocess.run(cmd, capture_output=True, text=True, timeout=60,
                              cwd=os.path.dirname(os.path.abspath(__file__))).stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return ""


def describe(command, n_procs):
    lines = [
        f"run started:   {datetime.datetime.now().isoformat(timespec='seconds')}",
        f"command:       {command}",
        f"git commit:    {_run(['git', 'rev-parse', '--short', 'HEAD']) or 'unknown'}"
        + (" (uncommitted changes)" if _run(['git', 'status', '--porcelain', '--untracked-files=no']) else ""),
        f"python:        {sys.version.split()[0]} ({sys.executable})",
        f"platform:      {platform.platform()}",
        f"cpu:           {_cpu_name()}; logical cores {os.cpu_count()}; worker processes {n_procs}",
        "threads:       " + ", ".join(f"{v}={os.environ.get(v, 'unset')}" for v in
                                      ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")),
        "pip freeze:",
    ]
    freeze = _run([sys.executable, "-m", "pip", "freeze"]) or "(pip freeze failed)"
    lines += ["    " + ln for ln in freeze.splitlines()]
    return "\n".join(lines)


def record(results_dir, command, n_procs):
    """Append this run's environment to <results_dir>/environment.txt; return the text."""
    os.makedirs(results_dir, exist_ok=True)
    text = describe(command, n_procs)
    with open(os.path.join(results_dir, "environment.txt"), "a", encoding="utf-8") as fh:
        fh.write(("=" * 78) + "\n" + text + "\n")
    return text
