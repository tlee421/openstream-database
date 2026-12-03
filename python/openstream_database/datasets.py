"""Dataset packages: Adamsson2006, Farrell2024, Groeneveld2019, Obstruction, Sawai1989, Wurtz1978.

Methods that operate on MATLAB object arrays (``data.plotResults(...)``,
``data.checkConvergence()``) are static/class methods taking a list of
dataset objects here.
"""

from __future__ import annotations

import warnings

import numpy as np

from .dataset import Dataset, Entry
from . import plots as _plots


def _vec(x):
    return np.atleast_1d(np.asarray(x, dtype=float)).ravel()


class Adamsson2006(Dataset):
    NAME = "Adamsson2006"
    XML = "+src/Adamsson2006.xml"

    def postProcessor(self):
        r = self.results
        mix = r.mixSolver.mixture[0]
        film = r.film[0]
        drop = r.drop[0]
        oaf = mix.OAFIDX()
        self.misc = Entry(
            LD=self.entryData["Length"] / self.entryData["Diameter"],
            POWER=self.entryData["Power"],
            X=float(mix.XEQ()[-1, 0]),
            WL=float(np.min(film.WL())) if not np.any(np.isnan(film.WL())) else np.nan,
            OAFIDX=oaf + 1,
            AFL=float(np.asarray(r.Z).ravel()[-1] - mix.OAFZ()),
            ENTDEPR=float(-film.MENT(oaf).ravel()[0] / drop.MDEP(oaf).ravel()[0]),
            E0=float(drop.W[oaf, 0] / mix.liquid.W(oaf)[0, 0]),
            MIXCONV=r.mixSolver.STATE.name == "INITIALSTEPCONVERGED",
            FILMCONV=r.STATE.name == "INITIALSTEPCONVERGED",
            MAXITER=float(np.max(r.filmInit[-1].ITR["N"])),
        )

    @staticmethod
    def plotResults(data, name="", param="film"):
        return _plots.adamsson_plotResults(data, name, param)


class Farrell2024(Dataset):
    NAME = "Farrell2024"
    XML = "+src/Farrell2024.xml"

    @staticmethod
    def plotResults(data, solver=None, rng=None):
        return _plots.farrell_plotResults(data, solver, rng)


class Groeneveld2019(Dataset):
    NAME = "Groeneveld2019"
    XML = "+src/Groeneveld2019.xml"

    def postProcessor(self, misc=None):
        self.misc = [] if misc is None else list(misc)
        r = self.results
        mix = r.mixSolver.mixture[0]
        film = r.film[0]
        drop = r.drop[0]
        oaf = mix.OAFIDX()
        wl = film.WL()
        e = self.entryData
        rec = Entry(
            LD=e["Length"] / e["Diameter"],
            POWER=e["Power"],
            X=float(mix.XEQ()[-1, 0]),
            WL=float(np.min(wl)) if not np.any(np.isnan(wl)) else np.nan,     # min(...,'includenan')
            OAFIDX=oaf + 1,
            AFL=float(np.asarray(r.Z).ravel()[-1] - mix.OAFZ()),
            ENTDEPR=float(-film.MENT(oaf).ravel()[0] / drop.MDEP(oaf).ravel()[0]),
            E0=float(drop.W[oaf, 0] / mix.liquid.W(oaf)[0, 0]),
            MIXCONV=r.mixSolver.STATE.name == "INITIALSTEPCONVERGED",
            FILMCONV=r.STATE.name == "INITIALSTEPCONVERGED",
            MAXITER=float(np.max(r.filmInit[-1].ITR["N"])),
        )
        rec["CPR"] = rec["POWER"] / (self.misc[0]["POWER"] if self.misc else rec["POWER"])
        self.misc.append(rec)

    def runPowerIterations(self, solver, inpopts=None, inputSetOpts=None, saveResultsToFile=False,
                           WLMax=1e-4, maxIter=20):
        inpopts = self.inputOptions() if inpopts is None else inpopts
        inputSetOpts = inputSetOpts or {"overwriteSessionFiles": True, "LOGMODE": "BOTH"}
        entryID = self.entryID
        entryData = self.entryData.copy()
        data = self
        Power, WL = [], []
        k = 0
        for k in range(1, maxIter + 1):
            Power.append(data.misc[k - 1]["POWER"])
            WL.append(data.misc[k - 1]["WL"])
            if abs(WL[-1]) < WLMax:
                break
            if k == 1:
                entryData["Power"] = max(0.0, entryData["Power"] * (1 + WL[-1]))
            else:
                dd = np.diff(WL) / np.diff(Power)
                if np.all(dd < 0):
                    from openstream.mlab import interp1
                    entryData["Power"] = max(0.0, float(interp1(np.array(WL), np.array(Power), np.array([0.0]),
                                                               "linear", "extrap")[0]))
                else:
                    entryData["Power"] = max(0.0, Power[-1] * (1 + 0.5 * WL[-1]))
            misc = data.misc
            data = Groeneveld2019(entryID, isLightWeight=True, lightWeightEntryData=entryData)
            data.makeInputFiles(inpopts)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                data.runCase(solver, inputSetOpts=inputSetOpts, saveResultsToFile=saveResultsToFile)
            data.postProcessor(misc)
        if k == maxIter:
            print("Power iterations to film dryout: not converged")
        return data

    @staticmethod
    def plotResults(data, solver, rng):
        return _plots.groeneveld_plotResults(data, solver, rng)


class Obstruction(Dataset):
    NAME = "Obstruction"
    XML = "+src/Obstruction.xml"

    plotPreObsThickness = staticmethod(lambda data, solver=None, rng=None: _plots.plotObsThickness(data, "pre", rng))
    plotPostObsThickness = staticmethod(lambda data, solver=None, rng=None: _plots.plotObsThickness(data, "post", rng))
    plotDryoutLocation = staticmethod(lambda data, solver=None, rng=None: _plots.plotDryoutLocation(data, rng))
    plotWallTempParity = staticmethod(lambda data, solver=None, rng=None, FilterOutliers=False:
                                      _plots.plotWallTempParity(data, rng, FilterOutliers))
    plotDryWakeWidthParity = staticmethod(lambda data, solver=None, rng=None, FilterOutliers=True:
                                          _plots.plotDryWakeWidthParity(data, rng, FilterOutliers))

    @staticmethod
    def filterBy(data, param, cutoff, setBoolean="equal"):
        names = list(data[0].entryData.keys())
        match = [n for n in names if n.lower() == param.lower()]
        if not match:
            raise KeyError(f'Parameter "{param}" not found in entryData. Available: {", ".join(names)}')
        f = match[0]
        vals = np.array([d.entryData[f] for d in data], dtype=float)
        sb = setBoolean.lower()
        if sb == "equal":
            keep = vals == cutoff
        elif sb == "greaterthan":
            keep = vals > cutoff
        elif sb == "lessthan":
            keep = vals < cutoff
        else:
            raise ValueError("setBoolean must be 'equal', 'greaterThan', or 'lessThan'.")
        return [d for d, k in zip(data, keep) if k]

    @staticmethod
    def plotFiltered(data, solver, param, cutoff, setBoolean="equal"):
        sub = Obstruction.filterBy(data, param, cutoff, setBoolean)
        if sub:
            print(f"Plotting {len(sub)} of {len(data)} cases where {param} {setBoolean} {cutoff:g}.")
            Obstruction.plotPreObsThickness(sub, solver)
            Obstruction.plotPostObsThickness(sub, solver)
        else:
            print(f"No cases found where {param} {setBoolean} {cutoff:g}.")
        return sub


class Sawai1989(Dataset):
    NAME = "Sawai1989"
    XML = "+src/Sawai1989.xml"

    @staticmethod
    def plotResults(data, solver):
        return _plots.sawai_plotResults(data, solver)


class Wurtz1978(Dataset):
    NAME = "Wurtz1978"
    XML = "+src/Wurtz1978.xml"

    @staticmethod
    def plotResults(data, param, solver):
        return _plots.wurtz_plotResults(data, param, solver)


ALL = {c.NAME: c for c in (Adamsson2006, Farrell2024, Groeneveld2019, Obstruction, Sawai1989, Wurtz1978)}
