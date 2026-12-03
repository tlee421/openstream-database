"""Ports of projects/Sawai.m, Wurtz.m, Groeneveld.m and Adamsson.m.

NOTE: these MATLAB projects currently fail in MATLAB as well:
- Dataset.makeInputFiles writes an obstruction file from entry.obsWall etc.,
  which these datasets do not have (see projects/closureSearch/README.md).
- Sawai.m and Wurtz.m set VAPORFRIC = 'CONST', which is not a valid
  VAPORFRIC member (CONSTANT is).
The Python port reproduces both behaviours (errors).  To run them anyway,
pass --fix, which adds dummy obstruction fields to each entry (the file is
not read by these solvers) and uses VAPORFRIC = CONSTANT.

Usage: python datasets_other.py sawai|wurtz|groeneveld|adamsson [--fix] [--workers 6]
"""
import argparse
import time

import numpy as np

import _common  # noqa: F401
from openstream_database import Adamsson2006, Dataset, Groeneveld2019, Sawai1989, Wurtz1978, run_parallel


def _fix(entry):
    entry = entry.copy()
    entry.setdefault("obsWall", 1.0)
    entry.setdefault("obsShape", "CIRCLE")
    entry.setdefault("obsDiameter", 1e-3)
    entry.setdefault("obsRLocation", np.array([0.5, 0.5]))
    return entry


def sawai(fix):
    opts = Sawai1989.inputOptions()
    opts["model"].update(THERMALNONEQ="EPRI", VOID="EPRI", TPFM="EPRI", OAFENTRAINED="EQUILIBRIUM", DEPOSITION="OKAWA",
                         ENTRAINMENT="OKAWA2003", OAFFILMSPLIT="EQUILIBRIUM", MOMENTWAVE="FULL", MOMENTBASE="FULLNOP",
                         VAPORFRIC="CONSTANT" if fix else "CONST", VAPORFRICCST=0.005, WAVEMIXCOEF=2,
                         THINFILMTHICK=1e-4, THINWAVETHICK=1e-5, SHAPEFACTORCOEF=[1.325e5, 2], EQSTROUHAL="SAWAI",
                         RELAXTB=0.5, WAVEFREQUENCY="RELAXATION", RELAXTW=0.1)
    return Sawai1989, "FourField", opts, None


def wurtz(fix):
    opts = Wurtz1978.inputOptions()
    opts["model"].update(VOID="BESTION", OAFENTRAINED="EQUILIBRIUM", DEPOSITION="OKAWA", ENTRAINMENT="OKAWAGEN",
                         OKAWACOEFS=[320, 0.111, 15.0e-4, 1], OAFFILMSPLIT="EQUILIBRIUM", MOMENTBASE="FULLNOP",
                         MOMENTWAVE="FULL", VAPORFRIC="CONSTANT" if fix else "CONST", VAPORFRICCST=0.005,
                         WAVEBASEINT="VAPORSHEAR")
    return Wurtz1978, "FourField", opts, "TS 1726L"


def groeneveld(fix):
    opts = Groeneveld2019.inputOptions()
    opts["options"]["SSMAXITER"] = 50
    opts["model"].update(ID="FILM", PROPERTIES="SATURATED", OAFENTRAINED="EQUILIBRIUM", DEPOSITION="OKAWA",
                         ENTRAINMENT="OKAWA2003", POSFILM=0)
    opts["options"]["RELAXWF"] = 0.2
    return Groeneveld2019, "ThreeField", opts, None


def adamsson(fix):
    opts = Adamsson2006.inputOptions()
    opts["options"]["AXIALINTERP"] = "LINEAR"
    opts["model"].update(OAFENTRAINED="EQUILIBRIUM", DEPOSITION="OKAWA", ENTRAINMENT="OKAWA2003")
    return Adamsson2006, "ThreeField", opts, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("project", choices=["sawai", "wurtz", "groeneveld", "adamsson"])
    ap.add_argument("--fix", action="store_true")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--nruns", type=int, default=None, help="limit the number of runs (Groeneveld uses 500)")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    cls, solver, opts, testName = globals()[a.project](a.fix)
    alldata = cls()
    if a.project == "groeneveld":
        rng = {"Pressure": [6e6, 20e6], "XOUT": [0.3, 1.1], "MassFlux": [0, 2000], "InletSubcooling": [0, 2e6]}
        runs = list(np.random.permutation(alldata.filterRuns(rng))[: (a.nruns or 500)])
    elif testName:
        runs = list(alldata.dataset.index[alldata.dataset["TestName"] == testName])
    else:
        runs = list(alldata.dataset.index)
    if a.nruns:
        runs = runs[: a.nruns]
    items = [(cls, int(r), _fix(alldata.row(r)) if a.fix else alldata.row(r)) for r in runs]
    t0 = time.time()
    post = "postProcessor" if a.project in ("groeneveld", "adamsson") else None
    data = run_parallel(items, solver, opts, {"overwriteSessionFiles": True, "LOGMODE": "NONE"}, False, a.workers, post)
    print(f"Elapsed time is {time.time() - t0:.1f} seconds.")
    errs = [d for d in data if d.results is None]
    for d in errs[:5]:
        print(f"Run {d.entryID} failed: {d.error}")
    data = [d for d in data if d.results is not None]
    if not data:
        return data
    Dataset.checkConvergence(data)
    if a.project == "sawai":
        Sawai1989.plotResults(data, solver)
    elif a.project == "wurtz":
        for p in ("Quality", "filmFlow", "basethickness", "wavestrouhal", "wavevelocity", "waveperiod",
                  "wavenumberdensity", "waveamplitude"):
            Wurtz1978.plotResults(data, p, solver)
    elif a.project == "adamsson":
        Adamsson2006.plotResults(data, "Results with Okawa 2003 model", "film")
    elif a.project == "groeneveld":
        rng = {"Pressure": [6e6, 20e6], "XOUT": [0.3, 1.1], "MassFlux": [0, 2000], "InletSubcooling": [0, 2e6]}
        sel = [d for d in data if d.misc[-1]["AFL"] > 0.75]
        if sel:
            Groeneveld2019.plotResults(sel, solver, rng)
    _common.finish(a.out)
    return data


if __name__ == "__main__":
    main()
