"""Single entry point: regenerate every table, number and figure of the revised paper.

Default (no arguments): analysis only. Reads the stored results in results/revision/ and
results/measured/ and rewrites the analysis CSVs, the generated tables and figures/revision/,
figures/measured/. No fit is repeated; it takes a few minutes.

    python reproduce.py                      # every analysis step, in order
    python reproduce.py --list               # steps, scripts and outputs
    python reproduce.py --only oom,hp        # selected analysis steps

Re-running a study from scratch (hours; see README for run times). The output goes to a new
folder (default rerun/<study>) so the stored results are never touched:

    python reproduce.py rerun main           # studies 1-8, revised version (independent streams)
    python reproduce.py rerun submitted      # studies 1-8 with the original runners (submitted manuscript)
    python reproduce.py rerun hp|uncertainty|oom|measured
    python reproduce.py rerun oom --out D --scale 0.05     # quick smoke test at 5 % budget

Each runner is crash-safe: run the same command again (with --resume) to continue an
interrupted run.

Study 8 (and the Study 8 parts of 'rerun main|submitted|uncertainty' and of the 'extra' analysis
step) needs the RRUFF profiles, which are not redistributed: python examples/rruff_fetch.py study8
"""
import argparse
import os
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
EX = os.path.join(ROOT, "examples")
REV = "results/revision"

# name, script + arguments, main outputs (relative to the repository root)
ANALYSIS = [
    ("main", ["analyze_full.py", "--in", REV, "--figures", "figures/revision", "--no-readme"],
     "studies 1-5: results/revision/analysis/report.md, stats_*.csv; figures/revision/fig1-fig7"),
    ("extra", ["analyze_extra.py", "--in", REV, "--dst", f"{REV}/analysis", "--figures", "figures/revision"],
     "studies 6-8: results/revision/analysis/report_extra.md, study6-8 CSVs; figures/revision/fig8-fig10"),
    ("sensitivity", ["threshold_sensitivity.py"],
     "success-threshold sensitivity: results/revision/analysis/sensitivity_*.csv"),
    ("methods", ["methods_facts.py"], "Methods-section facts: results/revision/analysis/methods_facts.csv"),
    ("compare", ["rerun_compare.py"],
     "submitted vs revised value of every number: results/revision/analysis/rerun_compare.csv"),
    ("streams", ["streams_check.py"],
     "shared vs independent random streams: results/revision/streams_only/streams_check_tables.md"),
    ("hp", ["analyze_hp.py"],
     "hyperparameter sensitivity: results/revision/hp/analysis/; figures/revision/fig_hp_sensitivity.png"),
    ("uncertainty", ["analyze_uncertainty.py"],
     "identifiability and uncertainty: results/revision/uncertainty/analysis/; figures/revision/fig_uncertainty.png"),
    ("oom", ["analyze_oom.py"],
     "out-of-model tests: results/revision/oom/analysis/; figures/revision/fig_oom.png"),
    ("measured", ["measured_report.py"],
     "measured-data case studies: results/measured/analysis/report_tables.md; figures/measured/fig_measured_cases.png"),
    ("convergence", ["convergence_wallclock.py"],
     "convergence histories and wall times: figures/revision/figS_convergence.png; analysis/convergence.csv, wallclock.csv"),
    ("graphical", ["graphical_abstract.py"],
     "graphical abstract / highlight image: figures/revision/graphical_abstract.{png,tif,jpg} (needs 'convergence')"),
]

# study -> list of commands; "{out}" is replaced by the output folder, "{scale}" by the budget factor
RERUN = {
    "main": [["revision_runs.py", "--out", "{out}", "--budget-scale", "{scale}"],
             ["calibrate_threshold.py", "--n", "2000", "--objective", "deviance", "--independent-streams",
              "--out", "{out}"]],
    # the original runners that produced results/full (submitted manuscript), shared random streams
    "submitted": [["full_study.py", "--out", "{out}", "--objective", "deviance", "--no-commit",
                   "--budget-scale", "{scale}"],
                  ["extra_studies.py", "--out", "{out}", "--no-commit", "--log", "{out}/extra_studies.log"],
                  ["calibrate_threshold.py", "--n", "2000", "--objective", "deviance", "--out", "{out}"]],
    "hp": [["hp_runs.py", "--out", "{out}", "--budget-scale", "{scale}"]],
    "uncertainty": [["uncertainty_runs.py", "--out", "{out}", "--scale", "{scale}"]],
    "oom": [["oom_runs.py", "--out", "{out}", "--scale", "{scale}"]],
    "measured": [["measured_cases.py", "--out", "{out}"]],
}
PROTECTED = ["results/full", "results/revision", "results/measured"]


def run(cmd):
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    t0 = time.time()
    print(f"\n>>> python examples/{' '.join(cmd)}", flush=True)
    r = subprocess.run([sys.executable, os.path.join(EX, cmd[0])] + cmd[1:], cwd=ROOT, env=env)
    print(f"<<< exit {r.returncode} after {time.time() - t0:.0f} s", flush=True)
    return r.returncode


def analysis(only):
    steps = [s for s in ANALYSIS if not only or s[0] in only]
    unknown = set(only) - {s[0] for s in ANALYSIS}
    if unknown:
        sys.exit(f"unknown step(s): {', '.join(sorted(unknown))}")
    skipped, failed = [], []
    for name, cmd, _ in steps:
        if name == "extra" and not rruff_present():
            # Part C (Study 8) refits the RRUFF reference peaks, and report_extra.md is written whole,
            # so without the RRUFF files the step is skipped and the stored outputs are left as they are
            skipped.append("extra (studies 6-8 tables, fig8-fig10): RRUFF files missing; run "
                           "'python examples/rruff_fetch.py study8' and then 'python reproduce.py --only extra'")
            continue
        if run(cmd) != 0:
            failed.append(name)
    for msg in skipped:
        print(f"\nSKIPPED {msg}")
    print("\n" + ("all analysis steps finished" if not failed else f"FAILED: {', '.join(failed)}"))
    return 1 if failed else 0


def rruff_present():
    d = os.path.join(ROOT, "data", "rruff")
    with open(os.path.join(d, "SHA256SUMS"), encoding="utf-8") as fh:
        names = [ln.split(None, 1)[1].strip() for ln in fh if ln.strip()]
    return all(os.path.exists(os.path.join(d, n)) for n in names)


def rerun(study, out, scale, resume):
    out = out or os.path.join("rerun", study)
    full = os.path.abspath(os.path.join(ROOT, out))
    for p in PROTECTED:
        prot = os.path.abspath(os.path.join(ROOT, p))
        if full == prot or full.startswith(prot + os.sep):
            sys.exit(f"refusing to write into the stored results ({p}); choose another --out")
    if os.path.isdir(full) and os.listdir(full) and not resume:
        sys.exit(f"{out} is not empty; add --resume to continue an interrupted run there")
    os.makedirs(full, exist_ok=True)
    for cmd in RERUN[study]:
        cmd = [c.replace("{out}", out).replace("{scale}", str(scale)) for c in cmd]
        if run(cmd) != 0:
            return 1
    print(f"\nfinished; results in {out}. Analyse them with the scripts listed by --list "
          "(each takes --in/--src/--rev pointing at that folder).")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", nargs="?", default="analysis", choices=["analysis", "rerun"])
    ap.add_argument("study", nargs="?", choices=sorted(RERUN), help="study to re-run (with 'rerun')")
    ap.add_argument("--only", default="", help="comma-separated analysis steps")
    ap.add_argument("--list", action="store_true", help="list the steps and exit")
    ap.add_argument("--out", default="", help="output folder for 'rerun' (default rerun/<study>)")
    ap.add_argument("--scale", type=float, default=1.0, help="budget factor for 'rerun' (quick tests only)")
    ap.add_argument("--resume", action="store_true", help="continue a 'rerun' in a non-empty folder")
    a = ap.parse_args()
    if a.list:
        print("Analysis steps (python reproduce.py [--only ...]):")
        for name, cmd, out in ANALYSIS:
            print(f"  {name:12s} examples/{' '.join(cmd)}\n  {'':12s} -> {out}")
        print("\nRe-runs (python reproduce.py rerun <study> [--out DIR]):")
        for name, cmds in RERUN.items():
            for c in cmds:
                print(f"  {name:12s} examples/{' '.join(c)}")
        return 0
    if a.command == "rerun":
        if not a.study:
            ap.error("rerun needs a study: " + ", ".join(sorted(RERUN)))
        return rerun(a.study, a.out, a.scale, a.resume)
    return analysis([s for s in a.only.split(",") if s])


if __name__ == "__main__":
    sys.exit(main())
