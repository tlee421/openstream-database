"""Port of projects/Obstruction.m: two-track (obstruction) solver on the Farrell runs.

Usage: python obstruction.py [--workers 6] [--runs 1 2 3] [--out figures_dir]
"""
import argparse
import time

import _common  # noqa: F401
from openstream_database import Dataset, Obstruction


def options():
    opts = Obstruction.inputOptions()
    opts["model"].update(
        NNODES=105, NNODESWAKE=51, VOID="SLIP", SLIP=1.0, TPFM="SLIP", OAFENTRAINED="EQUILIBRIUM",
        OAFDROPRATIO=0.001, DEPOSITION="OKAWA", ENTRAINMENT="OKAWAMFVAL", MOMENTFILM="ALGEBRAIC",
        THINFILMFRIC="LAMINAR", THINFILMTHICK=5e-6, VAPORFRIC="WALLISTHICK", OAFTRANSITION=[0.1, -0.1],
        FWLAM=16, OBSWSPLIT="BASEFILM", OBSWSPLITCOEF=0.53, VELPROFILE="UNIFORM", WAKEWIDTH="LARGEOBS",
        BASEYPLUS=8, MNODEHT=125, NNODEHT=125, FILMCROSSFLOW="NONE", KWALL=1.2, DRYWAKEWIDTH="EMPIRICAL",
        WLDRY=1e-4)
    opts["options"].update(RELAXUF=0.1, ERRORWF=1e-8)
    return opts


def main():
    from openstream_database import run_parallel
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--runs", type=int, nargs="*")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    solver = "Obstruction"
    alldata = Obstruction()
    runs = a.runs or list(range(1, len(alldata.dataset["TestName"].unique()) + 1))
    t0 = time.time()
    data = run_parallel([(Obstruction, r, alldata.row(r)) for r in runs], solver, options(),
                        {"overwriteSessionFiles": True, "LOGMODE": "NONE"}, False, a.workers)
    print(f"Elapsed time is {time.time() - t0:.1f} seconds.")
    failed = [d for d in data if d.results is None]
    for d in failed:
        print(f"Run {d.entryData['TestName']} failed: {d.error}")
    data = [d for d in data if d.results is not None]
    mixno, filmno = Dataset.checkConvergence(data)
    bad = sorted(set(mixno) | set(filmno))
    conv = [d for i, d in enumerate(data) if i not in bad]
    if bad:
        names = ", ".join(str(data[i].entryData["TestName"]) for i in bad)
        print(f"Excluding {len(bad)} non-converged run(s) from figures: {names}\n")
    Obstruction.plotPreObsThickness(conv, solver)
    Obstruction.plotPostObsThickness(conv, solver)
    Obstruction.plotDryoutLocation(conv, solver)
    Obstruction.plotWallTempParity(conv, solver)
    Obstruction.plotDryWakeWidthParity(conv, solver)
    _common.finish(a.out)
    return data


if __name__ == "__main__":
    main()
