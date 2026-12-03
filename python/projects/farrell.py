"""Port of projects/Farrell.m: three-field solver on the Farrell2024 (pre-obstruction) runs."""
import argparse
import time

import _common  # noqa: F401
from openstream_database import Dataset, Farrell2024, run_parallel


def options():
    opts = Farrell2024.inputOptions()
    opts["model"].update(OAFENTRAINED="EQUILIBRIUM", OAFDROPRATIO=0.001, DEPOSITION="OKAWA", ENTRAINMENT="OKAWARD",
                         MOMENTFILM="FULL", THINFILMFRIC="TRACE", THINFILMTHICK=5e-9, VAPORFRIC="WALLISTHICK",
                         RETRANSITION=1200, VAPORFRICCST=0.005, FWLAM=16, OAFTRANSITION=[0.1, -0.1])
    opts["options"].update(RELAXUF=0.1)
    return opts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    solver = "ThreeField"
    alldata = Farrell2024()
    runs = list(range(1, len(alldata.dataset["TestName"].unique()) + 1))
    t0 = time.time()
    data = run_parallel([(Farrell2024, r, alldata.row(r)) for r in runs], solver, options(),
                        {"overwriteSessionFiles": True, "LOGMODE": "NONE"}, False, a.workers)
    print(f"Elapsed time is {time.time() - t0:.1f} seconds.")
    data = [d for d in data if d.results is not None]
    Dataset.checkConvergence(data)
    Farrell2024.plotResults(data, solver)
    unheated = [d for d in data if d.entryData["Power"] == 0]
    if unheated:
        Farrell2024.plotResults(unheated, solver)
    else:
        print("No unheated cases found in the dataset.")
    _common.finish(a.out)
    return data


if __name__ == "__main__":
    main()
