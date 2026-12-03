"""Validate the closure-search port against MATLAB (make_cs_refs.m).

1. configuration keys (MD5) are identical,
2. Python records (csRun) match the MATLAB records,
3. csErrors/csScore/csRank/csScreen on the MATLAB records give the same tables.
"""
import pathlib
import sys
import tempfile

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
DB = HERE.parents[1]
sys.path.insert(0, str(DB / "python"))
sys.path.insert(0, str(DB.parent / "openstream" / "python"))


def rel(a, b):
    a = np.asarray(a, dtype=float).ravel()
    b = np.asarray(b, dtype=float).ravel()
    if a.size != b.size:
        return np.inf
    m = ~(np.isnan(a) & np.isnan(b))
    if not m.any():
        return 0.0
    if np.any(np.isnan(a[m]) != np.isnan(b[m])):
        return np.inf
    m &= ~np.isnan(a)
    if not m.any():
        return 0.0
    return float(np.max(np.abs(a[m] - b[m])) / max(np.max(np.abs(b[m])), 1e-30))


def main():
    from scipy.io import loadmat
    from openstream_database import Farrell2024, Obstruction
    from openstream_database import closure_search as cs
    M = loadmat(HERE / "refs" / "cs_refs.mat", squeeze_me=True, struct_as_record=False)
    alldata = Obstruction()
    base = cs.csConfig(cs.csBaseline(), {}, "baseline")
    num = {"WAKE": [{"NNODESWAKE": 101}], "RELAXUF": cs.csLevels("OPT_RELAXUF", 0.05),
           "ENT": cs.csLevels("ENTRAINMENT", ["OKAWA2003", "GOVAN"])}
    cfg = cs.csOAT(base, num)
    ok = True
    mkeys = [str(k) for k in np.atleast_1d(M["keys"])]
    pkeys = [c["key"] for c in cfg]
    print("keys identical:", mkeys == pkeys, "| labels identical:", [str(x) for x in np.atleast_1d(M["labels"])] == [c["label"] for c in cfg])
    ok &= mkeys == pkeys
    runs = [3, 20, 41]
    # 2. Python records
    R = cs.csRun(cfg, runs, alldata, mode="full", cacheDir=tempfile.mkdtemp(), nWorkers=6)
    MR = np.atleast_2d(M["R"])
    worst, bad = 0.0, []
    for c in range(len(cfg)):
        for r in range(len(runs)):
            mr = cs._matlab_record(MR[c, r])
            pr = R[c, r]
            if mr["status"] != pr["status"]:
                bad.append((c, r, "status", pr["status"], mr["status"]))
            for k, v in pr.items():
                if isinstance(v, (float, np.ndarray)) and k not in ("runtime", "runIdx"):
                    e = rel(v, mr[k])
                    worst = max(worst, e if np.isfinite(e) else 0)
                    if e > 1e-8:
                        bad.append((c, r, k, e))
    print(f"records (full): worst {worst:.2e}, {len(bad)} mismatches")
    for b in bad[:10]:
        print("   ", b)
    ok &= not bad
    Rp = cs.csRun(cfg[:2], [20, 41], alldata, mode="pre", preData=Farrell2024(), cacheDir=tempfile.mkdtemp(), nWorkers=4)
    MRp = np.atleast_2d(M["Rp"])
    bad = []
    for c in range(2):
        for r in range(2):
            mr = cs._matlab_record(MRp[c, r])
            for k in ("FTpre", "WLpre", "Upre", "Epre", "thickPre", "zPre"):
                e = rel(Rp[c, r][k], mr[k])
                if e > 1e-8:
                    bad.append((c, r, k, e))
            if mr["status"] != Rp[c, r]["status"]:
                bad.append((c, r, "status"))
    print(f"records (pre): {len(bad)} mismatches")
    ok &= not bad
    # 3. Scoring on MATLAB records
    Rm = np.empty(MR.shape, dtype=object)
    for c in range(MR.shape[0]):
        for r in range(MR.shape[1]):
            Rm[c, r] = cs._matlab_record(MR[c, r])
    E = cs.csErrors(Rm, cfg, runs, alldata)
    S = cs.csScore(E)
    worstS, badS = 0.0, []
    for col in S.columns:
        if col in ("label", "key", "cfg"):
            continue
        e = rel(S[col].to_numpy(dtype=float), getattr(M["S"], col))
        worstS = max(worstS, e if np.isfinite(e) else 0)
        if e > 1e-10:
            badS.append((col, e))
    print(f"csScore on MATLAB records: worst {worstS:.2e}, mismatches {badS}")
    ok &= not badS
    T, beam, _ = cs.csRank(E, "FTpost_rmse_um", K=2, tieTol=1.1, tieBreak="FTpost_withinU", show=0)
    mbeam = [int(b) - 1 for b in np.atleast_1d(M["beam"])]
    mT_cfg = [int(x) - 1 for x in np.atleast_1d(M["T"].cfg)]
    print("csRank order identical:", list(T["cfg"]) == mT_cfg, "| beam identical:", list(beam) == mbeam)
    ok &= list(T["cfg"]) == mT_cfg and list(beam) == mbeam
    F, _ = cs.csScreen(E, cfg, "FTpost", "FTpost_rmse_um", 4.3e-6)
    mF = M["F"]
    same = [str(x) for x in np.atleast_1d(mF.factor)] == list(F["factor"]) and rel(F["maxEffect"], mF.maxEffect) < 1e-10
    print("csScreen identical:", same)
    ok &= same
    print("\nCLOSURE SEARCH VALIDATION:", "PASS" if ok else "FAIL")


if __name__ == "__main__":
    main()
