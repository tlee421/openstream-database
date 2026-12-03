"""Port of ``projects/closureSearch`` (closure search for wake dryout).

See ``projects/closureSearch/README.md`` for the method.  The functions keep
the MATLAB names (``csRun``, ``csErrors``, ...).  Configurations are dicts
with keys ``opts, changes, label, key, parentKey, factor, level`` and the
score tables are pandas DataFrames.

Configuration keys are the same MD5 hashes as in MATLAB (``csConfigKey``),
so a configuration has the same key in both implementations.  The Python
cache (``<key>.pkl``) is separate from the MATLAB cache (``<key>.mat``);
``csRun(..., readMatlabCache=True)`` reuses MATLAB records when no Python
record exists.
"""

from __future__ import annotations

import copy as _copy
import hashlib
import os
import pathlib
import pickle
import re
import tempfile
import time
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

VERSION = 2


def csVersion():
    return VERSION


# ---------------------------------------------------------------------------
# Configurations
# ---------------------------------------------------------------------------

def csBaseline():
    from .dataset import Dataset
    opts = Dataset.inputOptions()
    m = opts["model"]
    m.update(NNODES=105, NNODESWAKE=51, VOID="SLIP", SLIP=1.0, OAFENTRAINED="EQUILIBRIUM", OAFDROPRATIO=0.001,
             DEPOSITION="OKAWA", ENTRAINMENT="OKAWACT", MOMENTFILM="ALGEBRAIC", THINFILMFRIC="TRACE",
             THINFILMTHICK=5e-6, VAPORFRIC="WALLISTHICK", OAFTRANSITION=[0.1, -0.1], OBSWSPLIT="BASEFILM",
             OBSWSPLITCOEF=0.53, VELPROFILE="NUSSELT", WAKEWIDTH="LARGEOBS", BASEYPLUS=5, MNODEHT=125,
             NNODEHT=125, FILMCROSSFLOW="NONE", KWALL=1.2, DRYWAKEWIDTH="EMPIRICAL", WLDRY=1e-4)
    opts["options"].update(RELAXUF=0.1, ERRORWF=1e-8)
    return opts


def csValueString(v):
    if isinstance(v, str):
        return v.upper()
    if isinstance(v, (list, tuple, np.ndarray)) and len(v) and all(isinstance(x, str) for x in v):
        return " ".join(v).upper()
    if isinstance(v, (bool, np.bool_)):
        return "%.10g" % float(v)
    if isinstance(v, (int, float, np.integer, np.floating)):
        return "%.10g" % float(v)
    if isinstance(v, (list, tuple, np.ndarray)):
        a = np.asarray(v, dtype=float).ravel(order="F")
        if a.size == 1:
            return "%.10g" % a[0]
        return "[" + " ".join("%.10g" % x for x in a) + "]"
    return type(v).__name__


def csConfigKey(opts):
    parts = []
    for grp in ("model", "options"):
        if grp not in opts:
            continue
        s = opts[grp]
        for f in sorted(s.keys()):
            parts.append(f"{grp}.{f}={csValueString(s[f])}")
    txt = ";".join(parts)
    return hashlib.md5(txt.encode("utf-8")).hexdigest()


def csConfig(opts, changes=None, label="baseline", parentKey=""):
    return {"opts": _copy.deepcopy(opts), "changes": dict(changes or {}), "label": label,
            "key": csConfigKey(opts), "parentKey": parentKey, "factor": "", "level": ""}


def csMergeStruct(s, t):
    out = dict(s)
    out.update(t)
    return out


def csApplyLevel(opts, lvl):
    opts = _copy.deepcopy(opts)
    for name, v in lvl.items():
        if name.startswith("OPT_"):
            opts["options"][name[4:]] = v
        else:
            opts["model"][name] = v
    return opts


def csLevels(field, values):
    if isinstance(values, str):
        values = [values]
    if isinstance(values, np.ndarray):
        values = list(values)
    if not isinstance(values, (list, tuple)):
        values = [values]
    return [{field: v} for v in values]


def csBundle(*levelLists):
    L = [{}]
    for B in levelLists:
        L = [csMergeStruct(a, b) for a in L for b in B]
    return L


def csUnion(*levelLists):
    out = []
    for L in levelLists:
        out += list(L)
    return out


def csDescribe(lvl):
    s = ", ".join(f"{k}={csValueString(v)}" for k, v in lvl.items())
    return s or "(no change)"


def csWithBaseline(L, opts):
    fields = []
    for lv in L:
        for f in lv:
            if f not in fields:
                fields.append(f)
    b = {}
    for name in fields:
        src, fld = (opts["options"], name[4:]) if name.startswith("OPT_") else (opts["model"], name)
        if fld in src:
            b[name] = src[fld]
    return [b] + list(L)


def csOAT(base, factors):
    if "key" not in base:
        base = csConfig(base)
    base = dict(base)
    base["factor"] = "baseline"
    base["level"] = "baseline"
    configs = [base]
    keys = {base["key"]}
    for name, L in factors.items():
        for lv in L:
            opts = csApplyLevel(base["opts"], lv)
            cfg = csConfig(opts, csMergeStruct(base["changes"], lv), csDescribe(lv), base["key"])
            if cfg["key"] in keys:
                continue
            cfg["factor"] = name
            cfg["level"] = csDescribe(lv)
            configs.append(cfg)
            keys.add(cfg["key"])
    return configs


def csExpand(parents, factors):
    if isinstance(parents, dict):
        parents = [parents if "key" in parents else csConfig(parents)]
    combos = [{}] if not factors else csBundle(*factors)
    configs, keys = [], set()
    for p, par in enumerate(parents, start=1):
        for lvl in combos:
            opts = csApplyLevel(par["opts"], lvl)
            chg = csMergeStruct(par["changes"], lvl)
            label = csDescribe(lvl)
            if len(parents) > 1:
                label = f"{label} [parent {p}]"
            cfg = csConfig(opts, chg, label, par["key"])
            if cfg["key"] in keys:
                continue
            keys.add(cfg["key"])
            configs.append(cfg)
    return configs


# ---------------------------------------------------------------------------
# Records and running
# ---------------------------------------------------------------------------

def csEmptyRecord():
    return {
        "version": csVersion(), "runIdx": np.nan, "TestName": "", "mode": "", "status": "", "message": "",
        "runtime": np.nan, "segState": [], "mixState": "", "zPre": np.zeros(0), "thickPre": np.zeros(0),
        "thickPreHH": np.zeros(0), "FTpre": np.nan, "FTpreHH": np.nan, "WLpre": np.nan, "Upre": np.nan,
        "Epre": np.nan, "TAUWpre": np.nan, "TAUIpre": np.nan, "wakeWidth": np.nan, "massSplit": np.nan,
        "wakeWLratio": np.nan, "zWake": np.zeros(0), "thickWake": np.zeros(0), "thickFree": np.zeros(0),
        "thickWakeHH": np.zeros(0), "WLwake": np.zeros(0), "WLfree": np.zeros(0), "dryW": np.zeros(0),
        "zDry": np.nan, "Tcenter": np.zeros(0),
    }


def csConformRecord(rec, template=None):
    out = dict(template or csEmptyRecord())
    for k in out:
        if k in rec:
            out[k] = rec[k]
    return out


def _ok_state(s):
    return s in ("SOLVEDCONVERGED", "INITIALSTEPCONVERGED")


def csExtract(rec, s, seg1, entry, mode):
    w = int(entry["obsWall"]) - 1

    def adderr(where, err):
        rec["status"] = "error"
        rec["message"] = (rec["message"] + f" [{where}] {err}").strip()

    film = seg1.film[-1]
    try:
        drop = seg1.drop[-1]
        th = film.THICK()
        rec["FTpre"] = float(th[-1, w])
        rec["WLpre"] = float(film.WL()[-1, w])
        rec["Upre"] = float(film.U[-1, w])
        liqW = film.mix.liquid.W()
        rec["Epre"] = float(drop.W[-1, 0] / liqW[-1, 0])
        tw = film.mix.TAUW()
        rec["TAUWpre"] = float(tw[-1, min(w, tw.shape[1] - 1)])
        zc = (s.axialBounds[1] + s.axialBounds[2]) / 2
        rec["zPre"] = np.asarray(seg1.Z).ravel() - zc
        rec["thickPre"] = th[:, w].copy()
    except Exception as err:  # noqa: BLE001
        adderr("pre-obstruction", err)
    try:
        rec["TAUIpre"] = float(film.FVAPOR()[-1, w])
        thHH = film.THICKHH()
        rec["FTpreHH"] = float(thHH[-1, w])
        rec["thickPreHH"] = thHH[:, w].copy()
    except Exception as err:  # noqa: BLE001
        rec["message"] = (rec["message"] + f" [diagnostic, not fatal] {err}").strip()
    if mode == "upstream":
        return rec
    try:
        seg3 = s.solutionSets[2].solver
        film3 = seg3.film[-1]
        zc = (s.axialBounds[1] + s.axialBounds[2]) / 2
        rec["zWake"] = np.asarray(seg3.Z).ravel() - zc
        th3 = film3.THICK()
        rec["thickFree"] = th3[:, w].copy()
        rec["thickWake"] = th3[:, w + 1].copy()
        try:
            rec["thickWakeHH"] = film3.THICKHH()[:, w + 1].copy()
        except Exception as err:  # noqa: BLE001
            rec["message"] = (rec["message"] + f" [diagnostic, not fatal] {err}").strip()
        wl3 = film3.WL()
        rec["WLfree"] = wl3[:, w].copy()
        rec["WLwake"] = wl3[:, w + 1].copy()
        rec["wakeWidth"] = float(s.solutionSets[2].inputSet.geometry.PERIM[w + 1])
        W1 = seg1.film[-1].W
        W3 = film3.W
        obs = s.originalInputset.obs
        perimRatio = obs.DIAMETER / s.originalInputset.geometry.PERIM[w]
        rec["massSplit"] = float(W3[0, w + 1] / (W1[-1, w] * perimRatio))
        rec["wakeWLratio"] = float(rec["WLwake"][0] / rec["WLfree"][0])
    except Exception as err:  # noqa: BLE001
        adderr("wake", err)
    try:
        rec["dryW"] = np.asarray(s.DRYWAKEW()).ravel()
        idx = np.flatnonzero(rec["dryW"] > 0)
        if idx.size:
            rec["zDry"] = float(rec["zWake"][idx[0]])
    except Exception as err:  # noqa: BLE001
        adderr("dry wake", err)
    if mode == "fullHT":
        try:
            if s.htSolution and "centerTemp" in s.htSolution:
                rec["Tcenter"] = np.asarray(s.htSolution["centerTemp"]).ravel()
        except Exception as err:  # noqa: BLE001
            adderr("wall HT", err)
    return rec


def _runPre(rec, opts, entry, workDir):
    from openstream import InputSet
    from openstream.solvers.three_field import ThreeFieldSolver
    from .datasets import Farrell2024

    d = Farrell2024(1, isLightWeight=True, lightWeightEntryData=entry, caseRoot=workDir)
    d._entryID = f"cs-pre-p{os.getpid()}"
    d.makeInputFiles(opts)
    iset = InputSet(overwriteSessionFiles=True, LOGMODE="NONE", modelFilePath=d.modelFilePath, modelID=d.modelID,
                    optionsFilePath=d.optionsFilePath, optionsID=d.optionsID,
                    geometryFilePath=d.geometryFilePath, geometryID=d.geometryID, bcFilePath=d.bcFilePath,
                    sessionParentDir=d.caseFolderPaths["results"])
    seg = ThreeFieldSolver(iset)
    seg.solve()
    rec["segState"] = [seg.STATE.name]
    rec["mixState"] = seg.mixSolver.STATE.name
    w = 0
    film = seg.film[-1]
    drop = seg.drop[-1]
    th = film.THICK()
    rec["FTpre"] = float(th[-1, w])
    rec["WLpre"] = float(film.WL()[-1, w])
    rec["Upre"] = float(film.U[-1, w])
    rec["Epre"] = float(drop.W[-1, 0] / film.mix.liquid.W()[-1, 0])
    tw = film.mix.TAUW()
    rec["TAUWpre"] = float(tw[-1, min(w, tw.shape[1] - 1)])
    Z = np.asarray(seg.Z).ravel()
    rec["zPre"] = Z - Z[-1] + float(entry["PreObsFTZLocation"])
    rec["thickPre"] = th[:, w].copy()
    try:
        rec["TAUIpre"] = float(film.FVAPOR()[-1, w])
        thHH = film.THICKHH()
        rec["FTpreHH"] = float(thHH[-1, w])
        rec["thickPreHH"] = thHH[:, w].copy()
    except Exception as err:  # noqa: BLE001
        rec["message"] = (rec["message"] + f" [diagnostic, not fatal] {err}").strip()
    rec["status"] = "ok" if _ok_state(rec["segState"][0]) else "notconverged"
    return rec


def csRunOne(opts, entry, runIdx, mode, workDir):
    """Run one case (one closure set on one dataset entry) and return its record."""
    import contextlib
    import io

    from openstream import InputSet
    from openstream.solvers.mixture import MixtureSolver
    from openstream.solvers.obstruction import ObstructionSolver
    from openstream.solvers.three_field import ThreeFieldSolver
    from .datasets import Obstruction

    rec = csEmptyRecord()
    rec["runIdx"] = runIdx
    rec["TestName"] = str(entry["TestName"])
    rec["mode"] = mode
    t0 = time.time()
    warnings.filterwarnings("ignore")
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            if mode == "pre":
                rec = _runPre(rec, opts, entry, workDir)
                rec["runtime"] = time.time() - t0
                return rec
            d = Obstruction(runIdx, isLightWeight=True, lightWeightEntryData=entry, caseRoot=workDir)
            d._entryID = f"cs-p{os.getpid()}"
            d.makeInputFiles(opts)
            iset = InputSet(overwriteSessionFiles=True, LOGMODE="NONE", modelFilePath=d.modelFilePath,
                            modelID=d.modelID, optionsFilePath=d.optionsFilePath, optionsID=d.optionsID,
                            geometryFilePath=d.geometryFilePath, geometryID=d.geometryID,
                            obsFilePath=d.obsFilePath, obsIDs=d.obsID, bcFilePath=d.bcFilePath,
                            sessionParentDir=d.caseFolderPaths["results"])
            s = ObstructionSolver(iset, "THREEFIELD")
            if mode == "upstream":
                mixU = MixtureSolver(s.originalInputset)
                mixU.solve()
                b = s.axialBoundIndices
                mix1 = mixU.subset(b[0, 0], b[1, 0] - b[0, 0] + 1, inputSet=s.inputSet[0])
                seg1 = ThreeFieldSolver(s.inputSet[0], mix1)
                seg1.solve()
                rec["segState"] = [seg1.STATE.name]
                rec["mixState"] = mixU.STATE.name
                rec = csExtract(rec, s, seg1, entry, mode)
            else:
                s.solve()
                rec["segState"] = [ss.solver.STATE.name for ss in s.solutionSets]
                rec["mixState"] = s.solutionSets[0].solver.mixSolver.STATE.name
                if mode == "fullHT" and s.STATE.name == "SOLVEDCONVERGED":
                    s.solveWallHT()
                rec = csExtract(rec, s, s.solutionSets[0].solver, entry, mode)
        if rec["status"] == "":
            rec["status"] = "ok" if all(_ok_state(x) for x in rec["segState"]) else "notconverged"
    except Exception as err:  # noqa: BLE001
        rec["status"] = "error"
        rec["message"] = f"{type(err).__name__}: {err}"
    rec["runtime"] = time.time() - t0
    return rec


def _matlab_record(m):
    """Convert one record loaded from a MATLAB cache (.mat) into a Python record."""
    rec = csEmptyRecord()
    for k in rec:
        if not hasattr(m, k):
            continue
        v = getattr(m, k)
        if isinstance(rec[k], str):
            rec[k] = str(v) if np.size(v) else ""
        elif isinstance(rec[k], list):
            rec[k] = [str(x) for x in np.atleast_1d(v)]
        elif isinstance(rec[k], np.ndarray):
            rec[k] = np.atleast_1d(np.asarray(v, dtype=float)).ravel()
        else:
            try:
                rec[k] = float(v)
            except (TypeError, ValueError):
                rec[k] = v
    return rec


def _loadCache(cacheDir, cfg, nRunTotal, readMatlab):
    recs = [None] * nRunTotal
    f = pathlib.Path(cacheDir) / f"{cfg['key']}.pkl"
    if f.is_file():
        with open(f, "rb") as fh:
            S = pickle.load(fh)
        for i, r in enumerate(S["recs"][:nRunTotal]):
            recs[i] = r
    elif readMatlab and (pathlib.Path(cacheDir) / f"{cfg['key']}.mat").is_file():
        from scipy.io import loadmat
        S = loadmat(pathlib.Path(cacheDir) / f"{cfg['key']}.mat", squeeze_me=True, struct_as_record=False)
        for i, r in enumerate(np.atleast_1d(S["recs"])[:nRunTotal]):
            if hasattr(r, "status"):
                recs[i] = _matlab_record(r)
    return recs


def _saveCache(cacheDir, cfg, recs):
    f = pathlib.Path(cacheDir) / f"{cfg['key']}.pkl"
    tmp = pathlib.Path(cacheDir) / f"{cfg['key']}.tmp.pkl"
    with open(tmp, "wb") as fh:
        pickle.dump({"cfg": cfg, "recs": recs}, fh)
    os.replace(tmp, f)


def _preEntry(P, obsRow):
    sel = P.index[P["TestName"].astype(str) == str(obsRow["TestName"])]
    if len(sel) == 0:
        return None
    from .dataset import Entry
    e = Entry(P.loc[sel[0]].to_dict())
    e["PreObsFTZLocation"] = obsRow.get("PreObsFTZLocation", -0.017)
    for f in ("obsWall", "obsShape", "obsDiameter", "obsRLocation"):
        if (f not in e or (isinstance(e[f], float) and np.isnan(e[f]))) and f in obsRow:
            e[f] = obsRow[f]
    return e


def _task(args):
    opts, ent, run, mode, workDir = args
    if ent is None:
        r0 = csEmptyRecord()
        r0.update(runIdx=run, mode=mode, status="nodata", message="no Farrell2024 entry for this run")
        return r0
    wd = pathlib.Path(workDir) / f"p{os.getpid()}"
    wd.mkdir(parents=True, exist_ok=True)
    return csRunOne(opts, ent, run, mode, str(wd))


def _fmt(sec):
    if not np.isfinite(sec):
        return "?"
    sec = int(round(sec))
    return f"{sec // 3600:02d}:{(sec % 3600) // 60:02d}:{sec % 60:02d}"


def csRun(configs, runIdx, alldata, mode="full", preData=None, cacheDir=None,
          workDir=None, chunkSize=48, useParallel=True, nWorkers=6, retryErrors=False, verbose=True,
          readMatlabCache=False):
    """Run (or load from cache) every configuration on every run. Returns a nC x nR array of records."""
    if mode not in ("upstream", "full", "fullHT", "pre"):
        raise ValueError("mode must be upstream, full, fullHT or pre")
    rank = {"upstream": 1, "full": 2, "fullHT": 3}
    need = rank.get(mode, 0)

    def modeOK(m):
        if mode == "pre":
            return m == "pre"
        return m != "pre" and rank.get(m, 0) >= need

    if mode == "pre" and preData is None:
        raise ValueError('mode "pre" needs preData = Farrell2024().')
    cacheDir = pathlib.Path(cacheDir)
    workDir = pathlib.Path(workDir or (pathlib.Path(tempfile.gettempdir()) / "closureSearch"))
    cacheDir.mkdir(parents=True, exist_ok=True)
    workDir.mkdir(parents=True, exist_ok=True)
    runIdx = [int(r) for r in runIdx]
    nRunTotal = len(alldata.dataset)
    nC, nR = len(configs), len(runIdx)
    template = csEmptyRecord()
    R = np.empty((nC, nR), dtype=object)
    cache = []
    tasks = []
    for c, cfg in enumerate(configs):
        cache.append(_loadCache(cacheDir, cfg, nRunTotal, readMatlabCache))
        for r, run in enumerate(runIdx):
            rec = cache[c][run - 1]
            usable = (rec is not None and rec.get("version", 0) >= csVersion() and modeOK(rec.get("mode", ""))
                      and not (retryErrors and rec.get("status") == "error"))
            if usable:
                R[c, r] = csConformRecord(rec, template)
            else:
                tasks.append((c, r))
    if verbose:
        print(f"\ncsRun [{mode}]: {nC} configs x {nR} runs = {nC*nR} cases, {nC*nR - len(tasks)} cached, {len(tasks)} to run")
    if not tasks:
        return R
    t0 = time.time()
    done = 0
    ex = ProcessPoolExecutor(max_workers=nWorkers) if useParallel and nWorkers > 1 else None
    try:
        for c0 in range(0, len(tasks), chunkSize):
            ch = tasks[c0: c0 + chunkSize]
            args = []
            for c, r in ch:
                run = runIdx[r]
                ent = alldata.row(run)
                if mode == "pre":
                    ent = _preEntry(preData.dataset, ent)
                args.append((configs[c]["opts"], ent, run, mode, str(workDir)))
            out = list(ex.map(_task, args)) if ex else [_task(a) for a in args]
            dirty = set()
            for (c, r), rec in zip(ch, out):
                R[c, r] = csConformRecord(rec, template)
                cache[c][runIdx[r] - 1] = rec
                dirty.add(c)
            for c in dirty:
                _saveCache(cacheDir, configs[c], cache[c])
            done += len(ch)
            if verbose:
                el = time.time() - t0
                st = [o["status"] for o in out]
                print(f"  {done:4d}/{len(tasks)} cases | {_fmt(el)} elapsed | ~{_fmt(el/done*(len(tasks)-done))} left | "
                      f"this batch: {st.count('ok')} ok, {st.count('notconverged')} not converged, {st.count('error')} errors")
    finally:
        if ex:
            ex.shutdown()
    return R


# ---------------------------------------------------------------------------
# Errors, scores, ranking
# ---------------------------------------------------------------------------

def _num(v):
    if isinstance(v, str):
        try:
            return np.array([float(v)])
        except ValueError:
            return np.array([np.nan])
    return np.atleast_1d(np.asarray(v, dtype=float)).ravel()


def _interp(x, y, xq):
    from openstream.mlab import interp1
    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()
    if x.size < 2:
        return np.full(np.shape(np.atleast_1d(xq)), np.nan)
    return interp1(x, y, np.atleast_1d(np.asarray(xq, dtype=float)), "linear", np.nan)


_DWW_FULL = ["PARAM_07_03", "PARAM_07_04", "PARAM_08_02", "PARAM_10_02", "PARAM_15_02", "PARAM_13_02",
             "PARAM_11_04", "PARAM_12_03", "PARAM_06_04"]
_DWW_TC = [("PARAM_05_04", [5]), ("PARAM_03_03", [2]), ("PARAM_09_02", [1, 2]), ("PARAM_12_04", [1, 2, 3])]


def _dwwKeep(name, nTC):
    norm = lambda s: str(s).replace("_", "").upper()  # noqa: E731
    keep = np.ones(nTC, dtype=bool)
    if any(norm(f) == norm(name) for f in _DWW_FULL):
        keep[:] = False
    for n, idx in _DWW_TC:
        if norm(n) == norm(name):
            for i in idx:
                if i <= nTC:
                    keep[i - 1] = False
    return keep


def csErrors(R, configs, runIdx, alldata, ftUncertainty=8.6e-6, postFTNode=3, dryoutSource="temperature",
             filterDWW=True, excludeFTpre=("PARAM01_01", "PARAM01_02", "PARAM01_03", "PARAM01_04", "PARAM07_03")):
    nC, nR = R.shape
    T = alldata.dataset
    E = {"labels": np.array([c["label"] for c in configs], dtype=object),
         "keys": np.array([c["key"] for c in configs], dtype=object), "runIdx": list(runIdx),
         "spec": dict(ftUncertainty=ftUncertainty, postFTNode=postFTNode, dryoutSource=dryoutSource,
                      filterDWW=filterDWW, excludeFTpre=list(excludeFTpre))}
    for k in ("heatFlux", "massFlux", "quality", "FTpre_meas", "FTpost_meas", "zL", "zU", "zLastTC", "zFTpre", "zFTpost"):
        E[k] = np.full(nR, np.nan)
    E["TestName"] = np.empty(nR, dtype=object)
    E["group"] = np.empty(nR, dtype=object)
    E["ftU"] = ftUncertainty
    zTC, dwwMeas, twMeas = [], [], []
    cols = set(T.columns)
    for r, i in enumerate(runIdx):
        row = T.loc[int(i)]
        name = str(row["TestName"])
        E["TestName"][r] = name
        E["group"][r] = (name + "_").split("_")[0]
        E["heatFlux"][r] = _num(row["HeatFlux"])[0]
        E["massFlux"][r] = _num(row["MassFlux"])[0]
        E["quality"][r] = _num(row["InletQuality"])[0]
        E["FTpre_meas"][r] = _num(row["PreObsFilmThickness"])[0]
        if name in excludeFTpre:
            E["FTpre_meas"][r] = np.nan
        E["FTpost_meas"][r] = _num(row["PostObsFilmThickness"])[0]
        if "PreObsFTZLocation" in cols:
            E["zFTpre"][r] = _num(row["PreObsFTZLocation"])[0]
        if "PostObsFTZLocation" in cols:
            E["zFTpost"][r] = _num(row["PostObsFTZLocation"])[0]
        if dryoutSource == "temperature":
            E["zL"][r] = _num(row["DryoutZLower"])[0]
            E["zU"][r] = _num(row["DryoutZUpper"])[0]
        else:
            E["zL"][r] = _num(row["WakeDryoutZLower"])[0]
            E["zU"][r] = _num(row["WakeDryoutZUpper"])[0]
        z = _num(row["MeasurementZLocation"])
        dw = _num(row["DryWakeWidth"]).copy()
        tw = _num(row["Temps"])
        E["zLastTC"][r] = np.nanmax(z)
        if filterDWW:
            dw[~_dwwKeep(name, z.size)] = np.nan
        zTC.append(z)
        dwwMeas.append(dw)
        twMeas.append(tw)
    E["isAdiabatic"] = E["heatFlux"] == 0
    E["measDry"] = np.isfinite(E["zU"])
    E["status"] = np.empty((nC, nR), dtype=object)
    E["ok"] = np.zeros((nC, nR), dtype=bool)
    for k in ("FTpre_pred", "FTpost_pred", "zPred", "zEnd", "massSplit", "wakeWLratio", "Epre", "WLpre", "Upre",
              "wakeWidth", "DWW_sse", "TW_sse"):
        E[k] = np.full((nC, nR), np.nan)
    E["DWW_n"] = np.zeros((nC, nR))
    E["TW_n"] = np.zeros((nC, nR))
    for c in range(nC):
        for r in range(nR):
            rec = R[c, r]
            E["status"][c, r] = rec["status"]
            E["ok"][c, r] = rec["status"] == "ok"
            if np.isfinite(E["zFTpre"][r]) and np.size(rec["zPre"]):
                E["FTpre_pred"][c, r] = _interp(rec["zPre"], rec["thickPre"], E["zFTpre"][r])[0]
            else:
                E["FTpre_pred"][c, r] = rec["FTpre"]
            for k in ("Epre", "WLpre", "Upre", "massSplit", "wakeWLratio", "wakeWidth"):
                E[k][c, r] = rec[k]
            if not np.size(rec["zWake"]):
                continue
            z = np.asarray(rec["zWake"], dtype=float)
            if np.isfinite(E["zFTpost"][r]):
                E["FTpost_pred"][c, r] = _interp(z, rec["thickWake"], E["zFTpost"][r])[0]
            else:
                k = min(postFTNode, z.size)
                E["FTpost_pred"][c, r] = rec["thickWake"][k - 1]
            E["zPred"][c, r] = rec["zDry"]
            E["zEnd"][c, r] = z[-1]
            if np.size(rec["dryW"]):
                d = _interp(z, rec["dryW"], zTC[r]) - dwwMeas[r]
                v = np.isfinite(d)
                E["DWW_sse"][c, r] = np.sum(d[v] ** 2)
                E["DWW_n"][c, r] = np.count_nonzero(v)
            if np.size(rec["Tcenter"]):
                d = _interp(z, rec["Tcenter"], zTC[r]) - twMeas[r]
                v = np.isfinite(d)
                E["TW_sse"][c, r] = np.sum(d[v] ** 2)
                E["TW_n"][c, r] = np.count_nonzero(v)
    with np.errstate(divide="ignore", invalid="ignore"):
        E["FTpre_err"] = np.log(E["FTpre_pred"] / E["FTpre_meas"])
        E["FTpost_err"] = np.log(E["FTpost_pred"] / E["FTpost_meas"])
    E["FTpre_abs"] = E["FTpre_pred"] - E["FTpre_meas"]
    E["FTpost_abs"] = E["FTpost_pred"] - E["FTpost_meas"]
    zP = E["zPred"]
    predDryIn = np.isfinite(zP) & (zP <= E["zLastTC"])
    E["predDry"] = predDryIn
    E["DO_err"] = np.full((nC, nR), np.nan)
    E["DO_hit"] = np.zeros((nC, nR), dtype=bool)
    for r in range(nR):
        if E["measDry"][r]:
            zEff = zP[:, r].copy()
            none = ~np.isfinite(zEff)
            zEff[none] = E["zEnd"][none, r]
            E["DO_err"][:, r] = np.maximum(0, np.fmax(E["zL"][r] - zEff, zEff - E["zU"][r]))
            E["DO_err"][np.isnan(zEff), r] = np.nan
            E["DO_hit"][:, r] = ~none & (zEff >= E["zL"][r]) & (zEff <= E["zU"][r])
        else:
            e = np.zeros(nC)
            sel = predDryIn[:, r]
            e[sel] = E["zLastTC"][r] - zP[sel, r]
            E["DO_err"][:, r] = e
    E["DO_err"][np.isnan(E["zEnd"])] = np.nan
    return E


def _rowAgg(X, use, fn):
    X = np.asarray(X, dtype=float)
    v = np.full(X.shape[0], np.nan)
    for i in range(X.shape[0]):
        u = use[i]
        if np.any(u):
            v[i] = fn(X[i, u])
    return v


def csScore(E, mask=None, cIdx=None, band=0.25):
    nC, nR = E["ok"].shape
    mask = np.ones(nR, dtype=bool) if mask is None or np.size(mask) == 0 else np.asarray(mask, dtype=bool).ravel()
    cIdx = np.arange(nC) if cIdx is None or np.size(cIdx) == 0 else np.asarray(cIdx, dtype=int)
    n = cIdx.size
    S = pd.DataFrame({"cfg": cIdx, "label": E["labels"][cIdx]})
    S["nRun"] = np.count_nonzero(mask)
    S["nOK"] = np.sum(E["ok"][cIdx] & mask, axis=1)
    S["convFrac"] = S["nOK"] / max(np.count_nonzero(mask), 1)
    ad = E["isAdiabatic"]
    u = E["ftU"]
    for X in ("FTpre", "FTpost"):
        err = E[X + "_err"][cIdx]
        ab = E[X + "_abs"][cIdx]
        with np.errstate(divide="ignore", invalid="ignore"):
            rat = E[X + "_pred"][cIdx] / E[X + "_meas"]
        use = E["ok"][cIdx] & mask & np.isfinite(err)
        rmse = _rowAgg(ab ** 2, use, lambda v: np.sqrt(np.mean(v))) * 1e6
        S[X + "_rmse_um"] = rmse
        S[X + "_bias_um"] = _rowAgg(ab, use, np.mean) * 1e6
        S[X + "_nrmse"] = rmse / (u * 1e6)
        S[X + "_withinU"] = _rowAgg(np.abs(ab) <= u, use, np.mean)
        S[X + "_rmsLog"] = _rowAgg(err ** 2, use, lambda v: np.sqrt(np.mean(v)))
        S[X + "_bias"] = _rowAgg(err, use, lambda v: np.exp(np.mean(v)) - 1)
        S[X + "_mape"] = _rowAgg(np.abs(rat - 1), use, np.mean)
        S[X + "_within"] = _rowAgg(np.abs(rat - 1) <= band, use, np.mean)
        S[X + "_rmsLogAd"] = _rowAgg(err ** 2, use & ad, lambda v: np.sqrt(np.mean(v)))
        S[X + "_rmsLogHt"] = _rowAgg(err ** 2, use & ~ad, lambda v: np.sqrt(np.mean(v)))
    doErr = E["DO_err"][cIdx]
    use = E["ok"][cIdx] & mask & np.isfinite(doErr)
    S["DO_mae_mm"] = _rowAgg(doErr * 1e3, use, np.mean)
    measDry = np.tile(E["measDry"], (n, 1))
    S["DO_hit"] = _rowAgg(E["DO_hit"][cIdx], use & measDry, np.mean)
    S["DO_classAcc"] = _rowAgg(E["predDry"][cIdx] == measDry, use, np.mean)
    S["DO_missed"] = np.sum(use & measDry & ~E["predDry"][cIdx], axis=1)
    S["DO_false"] = np.sum(use & ~measDry & E["predDry"][cIdx], axis=1)
    for X in ("DWW", "TW"):
        sse = E[X + "_sse"][cIdx].copy()
        cnt = E[X + "_n"][cIdx].copy()
        use = E["ok"][cIdx] & mask & np.isfinite(sse)
        sse[~use] = 0
        cnt[~use] = 0
        with np.errstate(divide="ignore", invalid="ignore"):
            v = np.sqrt(sse.sum(axis=1) / cnt.sum(axis=1))
        v[cnt.sum(axis=1) == 0] = np.nan
        if X == "DWW":
            S["DWW_rmse_mm"] = v * 1e3
        else:
            S["TW_rmse_C"] = v
    use = E["ok"][cIdx] & mask
    for k, fn, nm in (("Epre", np.mean, "Epre_mean"), ("massSplit", np.mean, "massSplit_mean"),
                      ("massSplit", np.max, "massSplit_max"), ("wakeWLratio", np.mean, "wakeWLratio_mean"),
                      ("wakeWLratio", np.max, "wakeWLratio_max")):
        A = E[k][cIdx]
        S[nm] = _rowAgg(A, use & np.isfinite(A), fn)
    S["key"] = E["keys"][cIdx]
    return S


def _hib(metric):
    return any(s in metric for s in ("_hit", "_classAcc", "_within"))


def csRank(E, primary, K=5, tieTol=0.0, maxBeam=np.nan, minConvFrac=0.95, commonSupport=True, constraints=(),
           tieBreak="", higherIsBetter=None, mask=None, show=15):
    nR = E["ok"].shape[1]
    mask = np.ones(nR, dtype=bool) if mask is None else np.asarray(mask, dtype=bool)
    if np.isnan(maxBeam):
        maxBeam = 3 * K
    hib = _hib(primary) if higherIsBetter is None else higherIsBetter
    S0 = csScore(E, mask)
    elig = (S0["convFrac"] >= minConvFrac).to_numpy()
    if not np.any(elig):
        warnings.warn(f"No configuration reaches minConvFrac = {minConvFrac:.2f}; ranking all configurations.")
        elig[:] = True
    common = mask.copy()
    if commonSupport:
        common = mask & np.all(E["ok"][elig], axis=0)
        if np.count_nonzero(common) < 0.5 * np.count_nonzero(mask):
            warnings.warn(f"Common support has only {np.count_nonzero(common)} of {np.count_nonzero(mask)} runs. "
                          "Consider raising minConvFrac.")
    T = csScore(E, common)
    T["convFrac"] = S0["convFrac"]
    T["nOK"] = S0["nOK"]
    for row in constraints:
        m = row[0]
        if len(row) == 2:
            ok = (T[m] <= row[1]).to_numpy()
        elif row[1] == "<=":
            ok = (T[m] <= row[2]).to_numpy()
        elif row[1] == ">=":
            ok = (T[m] >= row[2]).to_numpy()
        else:
            raise ValueError('csRank:badConstraint Use "<=" or ">=".')
        elig = elig & ok
    T["eligible"] = elig
    p = T[primary].to_numpy(dtype=float).copy()
    if hib:
        p = -p
    p[np.isnan(p)] = np.inf
    keys = [(~elig).astype(float), p]
    if tieBreak:
        tb = T[tieBreak].to_numpy(dtype=float).copy()
        if _hib(tieBreak):
            tb = -tb
        tb[np.isnan(tb)] = np.inf
        keys.append(tb)
    order = np.lexsort(tuple(reversed(keys)))      # stable, primary key first
    T = T.iloc[order].reset_index(drop=True)
    T.insert(0, "eligible", T.pop("eligible"))
    T.insert(0, "rank", np.arange(1, len(T) + 1))
    eligRows = np.flatnonzero(T["eligible"].to_numpy())
    beamRows = list(eligRows[: min(K, eligRows.size)])
    if tieTol > 0 and eligRows.size:
        best = T[primary].iloc[eligRows[0]]
        ties = eligRows[np.abs(T[primary].to_numpy()[eligRows] - best) <= tieTol]
        for t in ties:
            if t not in beamRows:
                beamRows.append(t)
    beamRows = beamRows[: int(min(maxBeam, len(beamRows)))]
    beam = list(T["cfg"].to_numpy()[beamRows])
    T["inBeam"] = T["cfg"].isin(beam)
    if show > 0:
        print(f"\nRanking on {primary} ({len(T)} configs, {T['eligible'].sum()} eligible, scored on "
              f"{np.count_nonzero(common)} common runs of {np.count_nonzero(mask)})")
        cols = [c for c in dict.fromkeys(["rank", "eligible", "inBeam", primary, tieBreak, "convFrac", "label"]) if c]
        with pd.option_context("display.max_colwidth", 80, "display.width", 200):
            print(T[cols].head(show).to_string(index=False))
    return T, beam, common


def csScreen(E, configs, observable, metric, tol):
    if observable not in ("FTpre", "FTpost", "zDry"):
        raise ValueError("observable must be FTpre, FTpost or zDry")
    factor = np.array([c["factor"] for c in configs], dtype=object)
    bidx = np.flatnonzero(factor == "baseline")
    if bidx.size == 0:
        raise ValueError("csScreen:noBaseline configs must come from csOAT (needs a baseline entry).")
    b = bidx[0]
    if observable == "zDry":
        val = E["zPred"].copy()
        none = ~np.isfinite(val)
        val[none] = E["zEnd"][none]
    else:
        val = E[observable + "_pred"]
    nC = len(configs)
    S = csScore(E)
    L = pd.DataFrame({"cfg": np.arange(nC), "factor": factor, "level": [c["level"] for c in configs]})
    L["maxEffect"] = np.nan
    L["meanEffect"] = np.nan
    L["metric"] = S[metric].to_numpy()
    L["dMetric"] = S[metric].to_numpy() - S[metric].to_numpy()[b]
    L["convFrac"] = S["convFrac"].to_numpy()
    for c in range(nC):
        use = E["ok"][c] & E["ok"][b] & np.isfinite(val[c]) & np.isfinite(val[b])
        if not np.any(use):
            continue
        d = np.abs(val[c, use] - val[b, use])
        L.loc[c, "maxEffect"] = d.max()
        L.loc[c, "meanEffect"] = d.mean()
    names = list(dict.fromkeys(f for f in factor if f != "baseline"))
    rows = []
    for nm in names:
        sel = L[L["factor"] == nm]
        m = sel["metric"].to_numpy(dtype=float)
        mm = -m if _hib(metric) else m
        i = int(np.nanargmin(mm)) if np.any(np.isfinite(mm)) else 0
        rows.append(dict(factor=nm, nLevels=len(sel), maxEffect=sel["maxEffect"].max(skipna=True),
                         meanEffect=sel["meanEffect"].max(skipna=True), bestLevel=sel["level"].iloc[i],
                         bestMetric=m[i], worstMetric=np.nanmax(m) if np.any(np.isfinite(m)) else np.nan,
                         minConvFrac=sel["convFrac"].min()))
    F = pd.DataFrame(rows, columns=["factor", "nLevels", "maxEffect", "meanEffect", "bestLevel", "bestMetric",
                                    "worstMetric", "minConvFrac"])
    F["influential"] = F["maxEffect"] > tol
    F = F.sort_values("maxEffect", ascending=False, kind="stable").reset_index(drop=True)
    print(f"\nScreening on {observable} (baseline {metric} = {S[metric].iloc[b]:.4g}, tolerance {tol:.3g})")
    print(F.to_string(index=False))
    return F, L


def csStageFactors(F, screenFactors, baseOpts, include=(), exclude=(), maxConfigs=400):
    names = list(F.loc[F["influential"], "factor"])
    for n in include:
        if n not in names:
            names.append(n)
    names = [n for n in names if n not in exclude]
    factors = []
    n = 1
    for nm in names:
        factors.append(csWithBaseline(screenFactors[nm], baseOpts))
        n *= len(factors[-1])
    print(f"\nStage factorial on {', '.join(names)}: {n} configurations per parent")
    if n > maxConfigs:
        warnings.warn(f"{n} configurations per parent exceeds maxConfigs = {maxConfigs}. Trim levels or factors.")
    return factors, names


def csCrossValidate(E, primary, cIdx=None, mask=None, minConvFrac=0.95):
    nC, nR = E["ok"].shape
    cIdx = np.arange(nC) if cIdx is None else np.asarray(cIdx)
    mask = np.ones(nR, dtype=bool) if mask is None else np.asarray(mask, dtype=bool)
    hib = _hib(primary)
    groups = list(dict.fromkeys(E["group"][mask]))
    rows = []
    for g in groups:
        test = mask & (E["group"] == g)
        train = mask & ~test
        St = csScore(E, train, cIdx)
        v = St[primary].to_numpy(dtype=float).copy()
        if hib:
            v = -v
        v[(St["convFrac"].to_numpy() < minConvFrac) | np.isnan(v)] = np.inf
        i = int(np.argmin(v))
        sel = cIdx[i]
        Sv = csScore(E, test, cIdx)
        tv = Sv[primary].to_numpy(dtype=float)
        rows.append(dict(group=g, selected=sel, label=E["labels"][sel], trainScore=St[primary].iloc[i],
                         testScore=Sv[primary].iloc[i], bestTest=np.nanmax(tv) if hib else np.nanmin(tv)))
    CV = pd.DataFrame(rows)
    Sall = csScore(E, mask, cIdx)
    v = Sall[primary].to_numpy(dtype=float).copy()
    if hib:
        v = -v
    v[(Sall["convFrac"].to_numpy() < minConvFrac) | np.isnan(v)] = np.inf
    iBest = int(np.argmin(v))
    sel_counts = CV["selected"].value_counts()
    summary = {"inSampleBest": cIdx[iBest], "inSampleLabel": E["labels"][cIdx[iBest]],
               "inSample": Sall[primary].iloc[iBest], "cvMetric": np.nanmean(CV["testScore"]),
               "selection": pd.DataFrame({"cfg": sel_counts.index, "label": E["labels"][sel_counts.index.to_numpy()],
                                          "nFolds": sel_counts.to_numpy()})}
    print(f"\nLeave-one-group-out on {primary}: in-sample best {summary['inSample']:.4g}, cross-validated "
          f"{summary['cvMetric']:.4g} ({len(groups)} folds)")
    print(summary["selection"].to_string(index=False))
    return CV, summary


def csRunTable(E, c):
    return pd.DataFrame({
        "TestName": E["TestName"], "G": E["massFlux"], "x_in": E["quality"], "q": E["heatFlux"],
        "status": E["status"][c], "FTpre_meas": 1e6 * E["FTpre_meas"], "FTpre_pred": 1e6 * E["FTpre_pred"][c],
        "FTpost_meas": 1e6 * E["FTpost_meas"], "FTpost_pred": 1e6 * E["FTpost_pred"][c],
        "zDry_lo_mm": 1e3 * E["zL"], "zDry_hi_mm": 1e3 * E["zU"], "zDry_pred_mm": 1e3 * E["zPred"][c],
        "DO_err_mm": 1e3 * E["DO_err"][c], "Epre": E["Epre"][c], "WLpre": E["WLpre"][c], "Upre": E["Upre"][c],
        "massSplit": E["massSplit"][c], "wakeW_mm": 1e3 * E["wakeWidth"][c]})


def csProfile(E, configs, field, metric, cIdx=None):
    cIdx = list(range(len(configs))) if cIdx is None else list(cIdx)
    S = csScore(E, None, np.array(cIdx))
    rows = []
    for k, c in enumerate(cIdx):
        cfg = configs[c]
        if field not in cfg["changes"]:
            continue
        o = _copy.deepcopy(cfg["opts"])
        v = o["model"][field]
        o["model"][field] = 0
        lab = re.sub(r"(^|, )" + field + r"=[^,\[]*", "", cfg["label"]).strip()
        lab = re.sub(r"^, ", "", lab)
        rows.append((f"{lab} {{{csConfigKey(o)[:6]}}}", v, S[metric].iloc[k]))
    T = pd.DataFrame(rows, columns=["group", field, metric]).sort_values(["group", field])
    if T.empty:
        return pd.DataFrame(), T
    P = T.pivot(index=field, columns="group", values=metric).sort_index()
    print(f"\n{metric} versus {field} (columns: other settings {{key prefix}})")
    print(P.to_string())
    return P, T


def csRebuild(cfg, runIdx, alldata, workDir=None, nWorkers=6):
    """Re-run one configuration as Obstruction dataset objects (for the existing plots)."""
    from .dataset import run_parallel
    from .datasets import Obstruction
    items = [(Obstruction, int(r), alldata.row(r)) for r in runIdx]
    data = run_parallel(items, "Obstruction", cfg["opts"],
                        {"overwriteSessionFiles": True, "LOGMODE": "NONE"}, False, nWorkers)
    ok = [d for d in data if d.results is not None and d.results.STATE.name == "SOLVEDCONVERGED"]
    failed = [str(d.entryData["TestName"]) for d in data if d not in ok]
    if failed:
        print(f"csRebuild: {len(failed)} run(s) failed or did not converge: {', '.join(failed)}")
    return ok, failed


def csPlotScreen(F, observable, tol):
    import matplotlib.pyplot as plt
    F = F.sort_values("maxEffect", ascending=True)
    if observable == "zDry":
        eff, tolp, unit = F["maxEffect"] * 1e3, tol * 1e3, "largest change in dryout onset [mm]"
    else:
        eff, tolp, unit = F["maxEffect"] * 1e6, tol * 1e6, "largest change in film thickness [µm]"
    fig, ax = plt.subplots(num=f"Screening: {observable}")
    ax.barh(np.arange(len(F)), eff, 0.6, color="#2970B3")
    ax.axvline(tolp, ls="--", color="0.35", lw=1.2)
    ax.set_yticks(np.arange(len(F)))
    ax.set_yticklabels(F["factor"])
    ax.set_xlabel(unit)
    ax.grid(axis="x", color="0.85")
    ax.set_title(f"One-at-a-time screening: {observable}")
    fig.tight_layout()
    return fig


def csPlotRanking(T, metric, topN=20):
    import matplotlib.pyplot as plt
    T = T[T["eligible"]].head(topN)
    lab = [("* " + l if b else l) for l, b in zip(T["label"], T["inBeam"])]
    v = T[metric].to_numpy()
    fig, ax = plt.subplots(num=f"Ranking: {metric}", figsize=(9, max(3, 0.3 * len(T))))
    ax.barh(np.arange(len(T)), v[::-1], 0.6, color="#2970B3")
    if v.size:
        ax.axvline(v[0], ls="--", color="0.35", lw=1.2)
    ax.set_yticks(np.arange(len(T)))
    ax.set_yticklabels(lab[::-1], fontsize=8)
    ax.set_xlabel(metric)
    ax.grid(axis="x", color="0.85")
    ax.set_title(f"Top {len(T)} of eligible configurations (* = carried forward)")
    fig.tight_layout()
    return fig
