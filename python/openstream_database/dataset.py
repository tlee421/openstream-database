"""Port of ``@Dataset`` (Dataset.m, makeInputFiles.m, runCase.m).

A dataset is a folder ``+<Name>`` in the database root containing a
``+src/<Name>.xml`` file.  ``Dataset`` reads the XML into a table (pandas
DataFrame), creates OpenSTREAM input files for one entry and runs a solver.

Index conventions
-----------------
``entryID`` is the 1-based row number of the dataset table, exactly as in
MATLAB (``data.dataset(entryID,:)``).
"""

from __future__ import annotations

import copy as _copy
import os
import pathlib
import sys
import warnings
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd

DB_ROOT = pathlib.Path(__file__).resolve().parents[2]       # openstream-database repo root


def _ensure_openstream_on_path():
    try:
        import openstream  # noqa: F401
    except ImportError:
        cand = DB_ROOT.parent / "openstream" / "python"
        if cand.is_dir():
            sys.path.insert(0, str(cand))
        import openstream  # noqa: F401


_ensure_openstream_on_path()   # before datasets.py / plots.py import openstream


class Entry(dict):
    """One dataset row (MATLAB ``entryData``) with attribute access."""

    def __getattr__(self, k):
        try:
            return self[k]
        except KeyError:
            raise AttributeError(k) from None

    def __setattr__(self, k, v):
        self[k] = v

    def copy(self):
        return Entry({k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in self.items()})

    @property
    def VariableNames(self):
        return list(self.keys())


def _convert_text(t):
    if t is None:
        return ""
    s = t.strip()
    try:
        return float(s)
    except ValueError:
        return s


def readstruct(path):
    """MATLAB ``readstruct`` for the flat dataset XML files: list of dicts.

    Repeated child elements become 1-D numpy arrays; numeric text becomes
    float; other text stays a string.
    """
    tree = ET.parse(path)
    out = []
    for ds in tree.getroot().findall("dataset"):
        rec = {}
        for child in ds:
            v = _convert_text(child.text)
            if child.tag in rec:
                prev = rec[child.tag]
                if not isinstance(prev, list):
                    prev = [prev]
                prev.append(v)
                rec[child.tag] = prev
            else:
                rec[child.tag] = v
        for k, v in list(rec.items()):
            if isinstance(v, list):
                if all(isinstance(x, float) for x in v):
                    rec[k] = np.asarray(v, dtype=float)
                else:
                    rec[k] = np.asarray([str(x) for x in v], dtype=object)
        out.append(rec)
    return out


def struct2table(records):
    """Build the dataset table; mirrors readstruct + struct2table + convertvars."""
    cols = []
    for r in records:
        for k in r:
            if k not in cols:
                cols.append(k)
    data = {c: [r.get(c, np.nan) for r in records] for c in cols}
    df = pd.DataFrame(data, columns=cols)
    # strings that parse as doubles (checked on the first row) -> double
    for c in cols:
        v0 = df[c].iloc[0] if len(df) else None
        if isinstance(v0, str):
            try:
                float(v0)
                df[c] = pd.to_numeric(df[c], errors="coerce")
            except ValueError:
                pass
    df.index = pd.RangeIndex(1, len(df) + 1)    # 1-based like MATLAB
    return df


class Dataset:
    """Base class of all datasets (port of ``Dataset``)."""

    NAME = "DEFAULT"
    XML = None  # relative to the dataset package folder, e.g. "+src/Sawai1989.xml"

    def __init__(self, entryID=-1, isLightWeight=False, lightWeightEntryData=None, caseRoot=None):
        _ensure_openstream_on_path()
        self.name = self.NAME
        self.path = None
        self._entryID = -1
        self.dataset = None
        self.caseFolderPaths = None
        self.modelID = "DEFAULT"
        self.geometryID = "DEFAULT"
        self.optionsID = "DEFAULT"
        self.obsID = "DEFAULT"
        self.entryData = None
        self.isLightWeight = bool(isLightWeight)
        self.results = None
        self.misc = None
        # MATLAB creates case folders relative to the current folder
        self.caseRoot = pathlib.Path(caseRoot) if caseRoot is not None else None
        try:
            self.preprocessor()
        except Exception:  # noqa: BLE001
            print("No database file was read to create the dataset object")
        if isinstance(entryID, (int, float, np.integer, np.floating)) and entryID == -1:
            return
        if self.isLightWeight:
            if lightWeightEntryData is None or len(lightWeightEntryData) == 0:
                raise ValueError("In light weight mode, lightWeightEntryData cannot be empty")
            self.entryID = entryID
            self.setEntryData(lightWeightEntryData)
        else:
            self.entryID = entryID

    # ------------------------------------------------------------------
    def addPath(self):
        self.name = self.NAME
        self.path = str(DB_ROOT / f"+{self.name}" / self.XML) if self.XML else None

    def preprocessor(self):
        self.addPath()
        if not self.isLightWeight:
            self.dataset = struct2table(readstruct(self.path))

    @property
    def entryID(self):
        return self._entryID

    @entryID.setter
    def entryID(self, value):
        self.validateEntry(value)
        self._entryID = value
        if not self.isLightWeight:
            self.setEntryData()

    def setEntryData(self, entryData=None):
        if self.isLightWeight:
            if isinstance(entryData, pd.DataFrame):
                entryData = entryData.iloc[0]
            if isinstance(entryData, pd.Series):
                entryData = entryData.to_dict()
            self.entryData = Entry(entryData)
        else:
            self.entryData = Entry(self.dataset.loc[self.entryID].to_dict())

    def row(self, i):
        """Dataset row ``i`` (1-based) as an :class:`Entry`."""
        return Entry(self.dataset.loc[int(i)].to_dict())

    def validateEntry(self, entryID):
        if self.isLightWeight:
            return
        if not isinstance(entryID, (int, float, np.integer, np.floating)):
            raise ValueError(f"InvalidEntryIDError:NonNumericID {entryID} is not a numeric value.")
        if entryID <= 0 or entryID > len(self.dataset):
            raise ValueError(f"InvalidEntryIDError:IDOutOfBounds ID needs to be between 1 and {len(self.dataset)}. {entryID} given.")

    def filterRuns(self, rng):
        mask = np.ones(len(self.dataset), dtype=bool)
        for k, (lo, hi) in rng.items():
            v = self.dataset[k].to_numpy(dtype=float)
            mask &= (v >= lo) & (v <= hi)
        return np.flatnonzero(mask) + 1

    def listEntries(self):
        return self.dataset

    def listEntryIDs(self):
        return self.dataset["TestID"].to_numpy()

    # --- file paths -------------------------------------------------------
    @property
    def modelFilePath(self):
        return os.path.join(self.caseFolderPaths["inputs"], "model.inp")

    @property
    def optionsFilePath(self):
        return os.path.join(self.caseFolderPaths["inputs"], "options.inp")

    @property
    def geometryFilePath(self):
        return os.path.join(self.caseFolderPaths["inputs"], "geom.inp")

    @property
    def bcFilePath(self):
        return os.path.join(self.caseFolderPaths["inputs"], "bc.inp")

    @property
    def obsFilePath(self):
        return os.path.join(self.caseFolderPaths["inputs"], "obstruction.inp")

    def makeCaseFolder(self, datasetPath):
        if isinstance(self.entryID, (int, float, np.integer, np.floating)):
            cid = f"case-{int(self.entryID):06d}"
        else:
            cid = f"case-{self.entryID}"
        root = self.caseRoot if self.caseRoot is not None else pathlib.Path(os.getcwd())
        paths = {}
        for p in ("inputs", "results"):
            d = root / datasetPath / f"+{p}" / cid
            d.mkdir(parents=True, exist_ok=True)
            for f in d.glob("*.inp"):
                f.unlink()
            paths[p] = str(d)
        self.caseFolderPaths = paths

    # ------------------------------------------------------------------
    @staticmethod
    def inputOptions():
        return {"geometry": {}, "model": {}, "options": {}, "boundaryConditions": {}, "obstruction": {}}

    @staticmethod
    def inputOptions2Cell(opt):
        out = []
        for k, v in opt.items():
            out += [k, v]
        return out

    def makeInputFiles(self, opts=None):
        from openstream.inputs import BoundaryConditions, Geometry, Model, Obstruction, Options

        opts = self.inputOptions() if opts is None else _copy.deepcopy(opts)
        self.makeCaseFolder("+" + self.name)
        e = self.entryData

        def setdef(d, k, v, pop=False):
            if k not in d:
                d[k] = v
            if pop:
                return d.pop(k)
            return None

        g = dict(opts.get("geometry", {}))
        setdef(g, "ID", self.name.upper())
        setdef(g, "LENGTH", e.get("Length"))
        setdef(g, "AREA", e.get("Area"))
        setdef(g, "PERIM", e.get("Perimeter"))
        self.geometryID = g.pop("ID")
        Geometry.writeInputFile(self.geometryFilePath, self.geometryID, *self.inputOptions2Cell(g))

        m = dict(opts.get("model", {}))
        setdef(m, "ID", "DEFAULT")
        setdef(m, "NNODES", 100)
        setdef(m, "FLUID", e.get("Fluid"))
        self.modelID = m.pop("ID")
        Model.writeInputFile(self.modelFilePath, self.modelID, *self.inputOptions2Cell(m))

        b = dict(opts.get("boundaryConditions", {}))
        TIME = setdef(b, "TIME", 0, True)
        PRESSURE = setdef(b, "PRESSURE", e.get("Pressure"), True)
        HIN = setdef(b, "HIN", e.get("InletEnthalpy"), True)
        MFLOW = setdef(b, "MFLOW", e.get("MassFlow"), True)
        setdef(b, "POWER", e.get("Power"))
        setdef(b, "WMESH", e.get("WallMesh"))
        setdef(b, "WPOWER", e.get("WallPower"))
        bcCell = self.inputOptions2Cell(b)
        BoundaryConditions.writeInputFile(self.bcFilePath, TIME, PRESSURE, HIN, MFLOW, *bcCell)

        o = dict(opts.get("obstruction", {}))
        setdef(o, "ID", "DEFAULT")
        setdef(o, "WALL", e.get("obsWall"))
        setdef(o, "SHAPE", e.get("obsShape"))
        setdef(o, "DIAMETER", e.get("obsDiameter"))
        setdef(o, "RLOCATION", e.get("obsRLocation"))
        self.obsID = o.pop("ID")
        missing = [k for k, v in o.items() if v is None]
        if missing:
            # MATLAB errors when entry.obsWall etc. are not fields of the entry
            raise KeyError(f"Dataset entry has no field(s) for obstruction option(s) {missing}")
        Obstruction.writeInputFile(self.obsFilePath, self.obsID, *self.inputOptions2Cell(o))

        if "Transient" in e:
            raise NotImplementedError("Transient dataset entries are not used by any dataset in this repository")

        op = dict(opts.get("options", {}))
        setdef(op, "ID", "DEFAULT")
        self.optionsID = op.pop("ID")
        Options.writeInputFile(self.optionsFilePath, self.optionsID, *self.inputOptions2Cell(op))

    def runCase(self, solver="Mixture", inputSetOpts=None, saveResultsToFile=True, obsSolver="THREEFIELD"):
        from openstream import InputSet
        from openstream.solvers.four_field import FourFieldSolver
        from openstream.solvers.mixture import MixtureSolver
        from openstream.solvers.obstruction import ObstructionSolver
        from openstream.solvers.three_field import ThreeFieldSolver
        from openstream.solvers.two_fluid import TwoFluidSolver

        if solver not in ("Mixture", "TwoFluid", "ThreeField", "FourField", "Obstruction"):
            raise ValueError(f"Invalid solver {solver}")
        if inputSetOpts is None:
            inputSetOpts = {"overwriteSessionFiles": True, "LOGMODE": "BOTH"}
        if isinstance(inputSetOpts, (list, tuple)):
            inputSetOpts = dict(zip(inputSetOpts[0::2], inputSetOpts[1::2]))
        if self.caseFolderPaths is None:
            self.makeInputFiles()
        kw = dict(inputSetOpts)
        kw.update(modelFilePath=self.modelFilePath, modelID=self.modelID,
                  optionsFilePath=self.optionsFilePath, optionsID=self.optionsID,
                  geometryFilePath=self.geometryFilePath, geometryID=self.geometryID,
                  bcFilePath=self.bcFilePath, sessionParentDir=self.caseFolderPaths["results"])
        if solver == "Obstruction":
            kw.update(obsFilePath=self.obsFilePath, obsIDs=self.obsID)
            inputSet = InputSet(**kw)
            s = ObstructionSolver(inputSet, obsSolver)
        else:
            inputSet = InputSet(**kw)
            cls = {"Mixture": MixtureSolver, "TwoFluid": TwoFluidSolver, "ThreeField": ThreeFieldSolver,
                   "FourField": FourFieldSolver}[solver]
            s = cls(inputSet)
        s.solve()
        if solver == "Obstruction":
            s.solveWallHT()
        if saveResultsToFile:
            sess = s.inputSet.session if not isinstance(s.inputSet, list) else s.originalInputset.session
            if not os.path.isdir(sess.directory):
                sess.makeSessionDirectory()
            s.save(showpath=False)
        self.results = s
        return self

    # ------------------------------------------------------------------
    @staticmethod
    def checkConvergence(data):
        """``data`` is a list of Dataset objects (MATLAB object array)."""
        ok_states = ("INITIALSTEPCONVERGED", "SOLVEDCONVERGED")
        notMix = []
        if data and hasattr(data[0].results, "mixSolver"):
            for i, d in enumerate(data):
                if d.results.mixSolver.STATE.name not in ok_states:
                    notMix.append(i)
            if not notMix:
                print(f"\nAll {len(data)} mixture solver runs converged")
            else:
                print("\nMixture solver not converged for run indexes " + " ".join(str(i + 1) for i in notMix))
        notc = [i for i, d in enumerate(data) if d.results.STATE.name not in ok_states]
        if not notc:
            print(f"\nAll {len(data)} main solver runs converged\n")
        else:
            print("\nMain solver not converged for run indexes " + " ".join(str(i + 1) for i in notc) + "\n")
        return notMix, notc

    def saveResults(self):
        raise NotImplementedError("saveResults is not implemented")

    def plotResults(self, *a, **k):
        raise NotImplementedError("plotResults is not implemented")

    def __getstate__(self):
        return self.__dict__.copy()


def run_parallel(datasets, solver, opts, inputSetOpts=None, saveResultsToFile=False, workers=6, post=None):
    """Equivalent of the ``parfor`` loops in the project scripts.

    ``datasets`` is a list of (DatasetClass, entryID, entryData).  Returns the
    list of solved Dataset objects (failed runs carry ``results=None`` and an
    ``error`` attribute).
    """
    from concurrent.futures import ProcessPoolExecutor

    args = [(cls, eid, ent, solver, opts, inputSetOpts, saveResultsToFile, post) for cls, eid, ent in datasets]
    if workers <= 1:
        return [_run_one(a) for a in args]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        return list(ex.map(_run_one, args))


def _run_one(a):
    cls, eid, ent, solver, opts, inputSetOpts, saveResultsToFile, post = a
    import warnings as _w
    _w.filterwarnings("ignore")
    d = cls(eid, isLightWeight=True, lightWeightEntryData=ent)
    try:
        d.makeInputFiles(opts)
        d.runCase(solver, inputSetOpts=inputSetOpts, saveResultsToFile=saveResultsToFile)
        if post is not None:
            getattr(d, post)()
    except Exception as e:  # noqa: BLE001
        d.error = f"{type(e).__name__}: {e}"
    return d
