"""Port of projects/ClosureSearch.m: staged closure search for wake dryout.

Run the whole search, or stop after a stage with --stop.  Environment
variables as in MATLAB: CS_SMOKE=1 (3 runs, one level per factor),
CS_OUTDIR (checkpoint folder).  Checkpoints are pickles of the stage
variables plus PNG figures.

Usage: python closure_search.py [--stop stage1b] [--workers 6]
"""
import argparse
import datetime
import math
import os
import pathlib
import pickle

import numpy as np

import _common
from openstream_database import Farrell2024, Obstruction
from openstream_database.closure_search import (
    csApplyLevel, csBaseline, csBundle, csConfig, csCrossValidate, csErrors, csExpand, csLevels, csOAT,
    csPlotRanking, csPlotScreen, csProfile, csRank, csRebuild, csRun, csRunTable, csScore, csScreen,
    csStageFactors, csUnion)

HERE = _common.DB / "projects" / "closureSearch"


def first_levels(s):
    return {k: v[:1] for k, v in s.items()}


def checkpoint(outDir, name, variables):
    import matplotlib.pyplot as plt
    keep = {k: v for k, v in variables.items()
            if not k.startswith("R") and k not in ("alldata", "preData", "dataBest") and not callable(v)
            and not isinstance(v, type(os))}
    with open(pathlib.Path(outDir) / f"{name}.pkl", "wb") as f:
        pickle.dump(keep, f)
    used = set()
    for n in plt.get_fignums():
        fig = plt.figure(n)
        fn = "".join(c if c.isalnum() else "_" for c in (fig.get_label() or f"fig{n}"))
        b, k = fn, 2
        while fn in used:
            fn, k = f"{b}_{k}", k + 1
        used.add(fn)
        fig.savefig(pathlib.Path(outDir) / f"{name}_{fn}.png", dpi=150, bbox_inches="tight")
        plt.close(fig)
    print(f"[{datetime.datetime.now():%H:%M}] checkpoint {name} saved")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stop", default=None, help="stop after this stage (stage0, stage1a, ... stage4)")
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()
    SMOKE = os.environ.get("CS_SMOKE") == "1"
    alldata = Obstruction()
    runs = list(range(1, len(alldata.dataset) + 1))
    if SMOKE:
        runs = [3, 20, 41]
    ftU = 8.6e-6
    ftScreen = ftU / 2
    ftTie = ftU / math.sqrt(len(runs)) * 1e6
    zTol = 0.002
    K = 5
    runOpts = dict(cacheDir=HERE / "results" / "cache_py", workDir=None, nWorkers=a.workers)
    scoreOpts = dict(ftUncertainty=ftU, dryoutSource="temperature")
    base = csConfig(csBaseline(), {}, "baseline")
    outDir = os.environ.get("CS_OUTDIR") or str(HERE / "results" / f"run_py_{datetime.datetime.now():%Y%m%d_%H%M}")
    pathlib.Path(outDir).mkdir(parents=True, exist_ok=True)
    print(f"Checkpoints and figures: {outDir}")
    V = {}

    def stop(name):
        checkpoint(outDir, name, V)
        return a.stop == name

    # ---- Stage 0: numerics
    num = {"MESH": [{"NNODES": 210, "NNODESWAKE": 101}], "WAKE": [{"NNODESWAKE": 101}],
           "ERRORWF": csLevels("OPT_ERRORWF", 1e-9), "RELAXUF": csLevels("OPT_RELAXUF", 0.05)}
    cfg0 = csOAT(base, num)
    R0 = csRun(cfg0, runs, alldata, mode="full", **runOpts)
    E0 = csErrors(R0, cfg0, runs, alldata, **scoreOpts)
    csScreen(E0, cfg0, "FTpre", "FTpre_rmse_um", ftScreen)
    csScreen(E0, cfg0, "FTpost", "FTpost_rmse_um", ftScreen)
    csScreen(E0, cfg0, "zDry", "DO_mae_mm", zTol)
    V.update(cfg0=cfg0, E0=E0)
    if stop("stage0"):
        return V

    # ---- Stage 1a: adiabatic upstream screening (Farrell2024, mode "pre")
    preData = Farrell2024()
    names = alldata.dataset["TestName"].astype(str)
    preNames = set(preData.dataset["TestName"].astype(str))
    preRuns = [r for r in runs if names.loc[r] in preNames]
    adRuns = [r for r in preRuns if alldata.dataset.loc[r, "Power"] == 0]
    preOpts = dict(cacheDir=HERE / "results" / "cache_pre_py", nWorkers=a.workers, mode="pre", preData=preData)
    ftTieAd = ftU / math.sqrt(max(len(adRuns), 1)) * 1e6
    ftTiePre = ftU / math.sqrt(max(len(preRuns), 1)) * 1e6
    s1 = {"ENTRAINMENT": csLevels("ENTRAINMENT", ["GOVAN", "OKAWA2003", "OKAWA2004", "OKAWA2004MOD", "OKAWAMFVAL", "OKAWARD"]),
          "DEPOSITION": csLevels("DEPOSITION", "GOVAN"),
          "THINFILMFRIC": csLevels("THINFILMFRIC", ["LAMINAR", "TURBULENT", "TRANSITION"]),
          "MOMENTFILM": csLevels("MOMENTFILM", ["EQUILIBRIUMS", "EQUILIBRIUM", "FULL"]),
          "VAPORFRIC": csLevels("VAPORFRIC", ["WALLIS", "SMOOTH"]),
          "TPFM": csLevels("TPFM", ["SLIP", "EPRI"]),
          "VOID": csLevels("VOID", ["HOMOGENEOUS", "BESTION", "EPRI"]),
          "MOMENTDROP": csLevels("MOMENTDROP", ["ALGEBRAIC", "EQUILIBRIUM", "EQUILIBRIUMS", "FULL"]),
          "OAFTRANSITION": csLevels("OAFTRANSITION", [[0.1, 0], [0.1, -0.3]])}
    if SMOKE:
        s1 = first_levels(s1)
    cfg1a = csOAT(base, s1)
    R1a = csRun(cfg1a, adRuns, alldata, **preOpts)
    E1a = csErrors(R1a, cfg1a, adRuns, alldata, **scoreOpts)
    F1, L1 = csScreen(E1a, cfg1a, "FTpre", "FTpre_rmse_um", ftScreen)
    csPlotScreen(F1, "FTpre", ftScreen)
    chB = {"ENTRAINMENT": "NONE", "DEPOSITION": "NONE", "OAFENTRAINED": "RATIO", "OAFDROPRATIO": 1e-6}
    noEnt = csConfig(csApplyLevel(base["opts"], chB), chB, "bound: all liquid in film")
    Rb = csRun([base, noEnt], adRuns, alldata, **preOpts)
    Eb = csErrors(Rb, [base, noEnt], adRuns, alldata, **scoreOpts)
    print(csRunTable(Eb, 0).to_string())
    print(csRunTable(Eb, 1).to_string())
    V.update(cfg1a=cfg1a, E1a=E1a, F1=F1, L1=L1, Eb=Eb)
    if stop("stage1a"):
        return V

    # ---- Stage 1b: adiabatic factorial
    f1, _ = csStageFactors(F1, s1, base["opts"], maxConfigs=400)
    maxCfg1 = 1500
    while np.prod([len(x) for x in f1]) > maxCfg1 and len(f1) > 1:
        infl = F1[F1["influential"]]
        j = infl["maxEffect"].idxmin()
        print(f"Stage 1b: dropping {F1.loc[j, 'factor']} (effect {1e6*F1.loc[j, 'maxEffect']:.2f} um) "
              f"to keep the factorial below {maxCfg1}.")
        F1.loc[j, "influential"] = False
        f1, _ = csStageFactors(F1, s1, base["opts"], maxConfigs=maxCfg1)
    cfg1 = csExpand(base, f1)
    R1ad = csRun(cfg1, adRuns, alldata, **preOpts)
    E1ad = csErrors(R1ad, cfg1, adRuns, alldata, **scoreOpts)
    T1ad, beam1ad, _ = csRank(E1ad, "FTpre_rmse_um", K=K, tieTol=ftTieAd, tieBreak="FTpre_withinU")
    csPlotRanking(T1ad, "FTpre_rmse_um", 25)
    csCrossValidate(E1ad, "FTpre_rmse_um")
    V.update(cfg1=cfg1, E1ad=E1ad, T1ad=T1ad, beam1ad=beam1ad)
    if stop("stage1b"):
        return V

    # ---- Stage 1c: heated upstream
    okAd = T1ad.loc[T1ad["eligible"] & (T1ad["FTpre_rmse_um"] <= T1ad["FTpre_rmse_um"].iloc[0] + 2 * ftTieAd), "cfg"]
    cfg1c = [cfg1[i] for i in okAd]
    R1 = csRun(cfg1c, preRuns, alldata, **preOpts)
    E1 = csErrors(R1, cfg1c, preRuns, alldata, **scoreOpts)
    T1, beam1, _ = csRank(E1, "FTpre_rmse_um", K=K, tieTol=ftTiePre, tieBreak="FTpre_withinU")
    csPlotRanking(T1, "FTpre_rmse_um", 25)
    csCrossValidate(E1, "FTpre_rmse_um")
    cfg1 = cfg1c
    V.update(cfg1=cfg1, E1=E1, T1=T1, beam1=beam1)
    if stop("stage1c"):
        return V

    # ---- Stage 2: split / wake
    best1 = cfg1[beam1[0]]
    s2 = {"OBSWSPLIT": csBundle(csLevels("OBSWSPLIT", "COEFFICIENT"), csLevels("OBSWSPLITCOEF", 0.53)),
          "VELPROFILE": csLevels("VELPROFILE", ["LINEAR", "UNIFORM"]),
          "BASEYPLUS": csLevels("BASEYPLUS", [3, 8, 12]),
          "WAKEWIDTH": csLevels("WAKEWIDTH", "OBSWIDTH"),
          "VAPORFRIC": csLevels("VAPORFRIC", ["WALLIS", "SMOOTH"]),
          "VOID": csLevels("VOID", ["HOMOGENEOUS", "BESTION", "EPRI"])}
    if SMOKE:
        s2 = first_levels(s2)
    cfg2a = csOAT(best1, s2)
    R2a = csRun(cfg2a, runs, alldata, mode="full", **runOpts)
    E2a = csErrors(R2a, cfg2a, runs, alldata, **scoreOpts)
    F2, L2 = csScreen(E2a, cfg2a, "FTpost", "FTpost_rmse_um", ftScreen)
    csPlotScreen(F2, "FTpost", ftScreen)
    V.update(cfg2a=cfg2a, E2a=E2a, F2=F2, L2=L2)
    if stop("stage2a"):
        return V
    yplusGrid = [2, 3, 4, 5, 6, 8, 10, 12, 15, 20]
    split = csUnion(csBundle(csLevels("OBSWSPLIT", "COEFFICIENT"), csLevels("OBSWSPLITCOEF", 0.53)),
                    csBundle(csLevels("OBSWSPLIT", "BASEFILM"), csLevels("VELPROFILE", ["NUSSELT", "LINEAR", "UNIFORM"]),
                             csLevels("BASEYPLUS", yplusGrid)))
    if SMOKE:
        split = [split[0], split[-1]]
    parents2 = [cfg1[i] for i in beam1[:3]]
    cfg2b = csExpand(parents2, [split])
    R2b = csRun(cfg2b, runs, alldata, mode="full", **runOpts)
    E2b = csErrors(R2b, cfg2b, runs, alldata, **scoreOpts)
    T2b, beam2b, _ = csRank(E2b, "FTpost_rmse_um", K=K, tieTol=ftTie, tieBreak="FTpost_withinU")
    csPlotRanking(T2b, "FTpost_rmse_um", 25)
    fromBest1 = [i for i, c in enumerate(cfg2b) if c["parentKey"] == best1["key"]]
    csProfile(E2b, cfg2b, "BASEYPLUS", "FTpost_rmse_um", fromBest1)
    V.update(cfg2b=cfg2b, E2b=E2b, T2b=T2b, beam2b=beam2b)
    if stop("stage2b"):
        return V
    f2, _ = csStageFactors(F2, s2, best1["opts"], exclude=["OBSWSPLIT", "VELPROFILE", "BASEYPLUS"], maxConfigs=400)
    if not f2:
        cfg2, E2 = cfg2b, E2b
    else:
        cfg2c = csExpand([cfg2b[i] for i in beam2b], f2)
        cfg2, seen = [], set()
        for c in [cfg2b[i] for i in beam2b] + cfg2c:
            if c["key"] not in seen:
                seen.add(c["key"])
                cfg2.append(c)
        R2 = csRun(cfg2, runs, alldata, mode="full", **runOpts)
        E2 = csErrors(R2, cfg2, runs, alldata, **scoreOpts)
    S2 = csScore(E2)
    ftPreBest = S2.loc[S2["convFrac"] >= 0.95, "FTpre_rmse_um"].min()
    T2, beam2, _ = csRank(E2, "FTpost_rmse_um", K=K, tieTol=ftTie, tieBreak="FTpost_withinU",
                          constraints=[("FTpre_rmse_um", ftPreBest + 2 * ftTie)])
    csPlotRanking(T2, "FTpost_rmse_um", 25)
    csCrossValidate(E2, "FTpost_rmse_um")
    V.update(cfg2=cfg2, E2=E2, T2=T2, beam2=beam2)
    if stop("stage2"):
        return V

    # ---- Stage 3: dryout
    best2 = cfg2[beam2[0]]
    s3 = {"DRYWAKEWIDTH": csLevels("DRYWAKEWIDTH", ["EMPIRICAL", "TWOTRACK"]),
          "FILMCROSSFLOW": csLevels("FILMCROSSFLOW", "FTPOTENTIAL")}
    if SMOKE:
        s3 = first_levels(s3)
    cfg3a = csOAT(best2, s3)
    R3a = csRun(cfg3a, runs, alldata, mode="full", **runOpts)
    E3a = csErrors(R3a, cfg3a, runs, alldata, **scoreOpts)
    F3, L3 = csScreen(E3a, cfg3a, "zDry", "DO_mae_mm", zTol)
    csPlotScreen(F3, "zDry", zTol)
    dry = csUnion(csLevels("DRYWAKEWIDTH", "EMPIRICAL"),
                  csBundle(csLevels("DRYWAKEWIDTH", "TWOTRACK"), csLevels("FILMCROSSFLOW", ["NONE", "FTPOTENTIAL"])))
    if SMOKE:
        dry = [dry[0], dry[-1]]
    cfg3 = csExpand([cfg2[i] for i in beam2], [dry])
    R3 = csRun(cfg3, runs, alldata, mode="full", **runOpts)
    E3 = csErrors(R3, cfg3, runs, alldata, **scoreOpts)
    ftPostBest = T2["FTpost_rmse_um"].iloc[0]
    T3, beam3, _ = csRank(E3, "DO_mae_mm", K=K, tieTol=zTol * 1e3 / 2, tieBreak="DO_hit",
                          constraints=[("FTpre_rmse_um", ftPreBest + 2 * ftTie),
                                       ("FTpost_rmse_um", ftPostBest + 2 * ftTie)])
    csPlotRanking(T3, "DO_mae_mm", 25)
    csCrossValidate(E3, "DO_mae_mm")
    V.update(cfg3=cfg3, E3=E3, T3=T3, beam3=beam3, F3=F3, L3=L3)
    if stop("stage3"):
        return V

    # ---- Stage 4: validation with wall heat transfer
    cfg4 = [cfg3[i] for i in beam3]
    R4 = csRun(cfg4, runs, alldata, mode="fullHT", **runOpts)
    E4 = csErrors(R4, cfg4, runs, alldata, **scoreOpts)
    T4, _, _ = csRank(E4, "DO_mae_mm", K=len(cfg4), minConvFrac=0)
    print(T4[["rank", "DO_mae_mm", "DO_hit", "FTpre_rmse_um", "FTpost_rmse_um", "DWW_rmse_mm", "TW_rmse_C"]].to_string())
    winner = cfg4[int(T4["cfg"].iloc[0])]
    print(winner["changes"])
    print(csRunTable(E4, int(T4["cfg"].iloc[0])).to_string())
    V.update(cfg4=cfg4, E4=E4, T4=T4, winner=winner)
    if stop("stage4"):
        return V
    dataBest, failed = csRebuild(winner, runs, alldata, nWorkers=a.workers)
    Obstruction.plotPreObsThickness(dataBest, "Obstruction")
    Obstruction.plotPostObsThickness(dataBest, "Obstruction")
    Obstruction.plotDryoutLocation(dataBest, "Obstruction")
    Obstruction.plotDryWakeWidthParity(dataBest, "Obstruction")
    Obstruction.plotWallTempParity(dataBest, "Obstruction")
    stop("winner")
    return V


if __name__ == "__main__":
    main()
