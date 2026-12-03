"""Compare the Python openstream-database port with MATLAB references (make_db_refs.m).

Checks, per case: generated input files (byte for byte), solver state and
result arrays.  Run from the openstream-database repository root::

    ../openstream/.venv-port/Scripts/python python/validation/run_db_validation.py
"""

from __future__ import annotations

import pathlib
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
DB = HERE.parents[1]
OS_VALID = DB.parent / "openstream" / "python" / "validation"
sys.path.insert(0, str(DB / "python"))
sys.path.insert(0, str(DB.parent / "openstream" / "python"))
sys.path.insert(0, str(OS_VALID))


def obstruction_opts():
    from openstream_database import Dataset
    o = Dataset.inputOptions()
    o["model"].update(NNODES=105, NNODESWAKE=51, VOID="SLIP", SLIP=1.0, TPFM="SLIP", OAFENTRAINED="EQUILIBRIUM",
                      OAFDROPRATIO=0.001, DEPOSITION="OKAWA", ENTRAINMENT="OKAWAMFVAL", MOMENTFILM="ALGEBRAIC",
                      THINFILMFRIC="LAMINAR", THINFILMTHICK=5e-6, VAPORFRIC="WALLISTHICK",
                      OAFTRANSITION=[0.1, -0.1], FWLAM=16, OBSWSPLIT="BASEFILM", OBSWSPLITCOEF=0.53,
                      VELPROFILE="UNIFORM", WAKEWIDTH="LARGEOBS", BASEYPLUS=8, MNODEHT=125, NNODEHT=125,
                      FILMCROSSFLOW="NONE", KWALL=1.2, DRYWAKEWIDTH="EMPIRICAL", WLDRY=1e-4)
    o["options"].update(RELAXUF=0.1, ERRORWF=1e-8)
    return o


def cases():
    import copy
    from openstream_database import Dataset
    o = obstruction_opts()
    out = [(f"obs_{r:02d}", "Obstruction", r, "Obstruction", o) for r in (1, 3, 20, 41, 60)]
    b = copy.deepcopy(o)
    b["model"].update(TPFM="HOMOGENEOUS", ENTRAINMENT="OKAWACT", THINFILMFRIC="TRACE", VELPROFILE="NUSSELT", BASEYPLUS=5)
    out.append(("obs_csbase_20", "Obstruction", 20, "Obstruction", b))
    f = Dataset.inputOptions()
    f["model"].update(OAFENTRAINED="EQUILIBRIUM", OAFDROPRATIO=0.001, DEPOSITION="OKAWA", ENTRAINMENT="OKAWARD",
                      MOMENTFILM="FULL", THINFILMFRIC="TRACE", THINFILMTHICK=5e-9, VAPORFRIC="WALLISTHICK",
                      RETRANSITION=1200, VAPORFRICCST=0.005, FWLAM=16, OAFTRANSITION=[0.1, -0.1])
    f["options"].update(RELAXUF=0.1)
    out += [(f"farrell_{r:02d}", "Farrell2024", r, "ThreeField", f) for r in (1, 10, 30)]
    out.append(("groeneveld_11", "Groeneveld2019", 11, "ThreeField", Dataset.inputOptions()))
    a = Dataset.inputOptions()
    a["options"]["AXIALINTERP"] = "LINEAR"
    a["model"].update(OAFENTRAINED="EQUILIBRIUM", DEPOSITION="OKAWA", ENTRAINMENT="OKAWA2003")
    out.append(("adamsson_01", "Adamsson2006", 1, "ThreeField", a))
    w = Dataset.inputOptions()
    w["model"].update(VOID="BESTION", OAFENTRAINED="EQUILIBRIUM", DEPOSITION="OKAWA", ENTRAINMENT="OKAWAGEN",
                      OKAWACOEFS=[320, 0.111, 15.0e-4, 1], OAFFILMSPLIT="EQUILIBRIUM", MOMENTBASE="FULLNOP",
                      MOMENTWAVE="FULL", VAPORFRIC="CONSTANT", VAPORFRICCST=0.005, WAVEBASEINT="VAPORSHEAR")
    out.append(("wurtz_01", "Wurtz1978", 1, "FourField", w))
    return out


def run(case):
    import warnings
    warnings.filterwarnings("ignore")
    from openstream_database import ALL
    from run_matrix import extract
    name, ds, r, solver, opts = case
    t0 = time.time()
    files = {}
    try:
        cls = ALL[ds]
        alldata = cls()
        entry = alldata.row(r)
        d = cls(r, isLightWeight=True, lightWeightEntryData=entry, caseRoot=tempfile.mkdtemp())
        d.makeInputFiles(opts)
        for k, p in (("model", d.modelFilePath), ("geom", d.geometryFilePath), ("bc", d.bcFilePath),
                     ("options", d.optionsFilePath), ("obs", d.obsFilePath)):
            files[k] = pathlib.Path(p).read_text()
        d.runCase(solver, inputSetOpts={"overwriteSessionFiles": True, "LOGMODE": "NONE"}, saveResultsToFile=False)
        data = extract(d.results, getattr(d.results, "mixSolver", None))
        return name, data, files, None, time.time() - t0
    except Exception as e:  # noqa: BLE001
        return name, None, files, f"{type(e).__name__}: {e}", time.time() - t0


def main():
    from scipy.io import loadmat
    from run_matrix import compare, key_tol
    cs = cases()
    with ProcessPoolExecutor(max_workers=6) as ex:
        res = list(ex.map(run, cs))
    lines, npass = [], 0
    for name, data, files, err, dt in res:
        R = loadmat(HERE / "refs" / f"{name}.mat", squeeze_me=True, struct_as_record=False)
        merr = str(R["err"]) if np.size(R["err"]) else ""
        if merr:
            ok = err is not None
            npass += ok
            lines.append(f"[{'PASS' if ok else 'FAIL'}] {name}: MATLAB error ({merr[:70]}) | Python: {(err or 'ran')[:90]}")
            continue
        if err:
            lines.append(f"[FAIL] {name}: Python error {err}")
            continue
        bad = []
        mf = R["files"]
        for k in ("model", "geom", "bc", "options", "obs"):
            a = files[k].replace("\r\n", "\n")
            b = str(getattr(mf, k)).replace("\r\n", "\n")
            if a != b:
                bad.append((f"file {k}", "differs"))
        pairs = compare(data, R["ref"])
        bad += [(k, e) for k, e in pairs if isinstance(e, str) or e > key_tol(k, 1e-8)]
        worst = max([e for _, e in pairs if not isinstance(e, str)] or [0])
        ok = not bad
        npass += ok
        lines.append(f"[{'PASS' if ok else 'FAIL'}] {name}: inputs identical={not any(k.startswith('file') for k, _ in bad)}, "
                     f"worst {worst:.2e} over {len(pairs)} arrays | py {dt:.1f}s, MATLAB {float(R['elapsed']):.1f}s")
        for k, e in bad[:6]:
            lines.append(f"       {k}: {e}")
    lines.append(f"\n{npass}/{len(res)} database cases pass")
    txt = "\n".join(lines)
    print(txt)
    (HERE / "refs" / "db_summary.txt").write_text(txt)


if __name__ == "__main__":
    main()
