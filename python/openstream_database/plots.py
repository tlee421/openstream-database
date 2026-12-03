"""Result plots of the database (ports of the dataset plotResults and Obstruction parity plots)."""

from __future__ import annotations

import math
import warnings

import numpy as np
import pandas as pd

from openstream.mlab import interp1


def newfig(name, **kw):
    """MATLAB ``figure('Name', name)``: always a new figure (matplotlib reuses figures by label)."""
    import matplotlib.pyplot as plt
    fig = plt.figure(**kw)
    fig.set_label(name)
    try:
        fig.canvas.manager.set_window_title(name)
    except Exception:  # noqa: BLE001
        pass
    return fig


def _plt():
    import matplotlib.pyplot as plt
    return plt


def _sel(data, rng):
    if rng is None or len(rng) == 0:
        return list(data)
    return [data[i - 1] for i in np.atleast_1d(rng)]


def _num(v):
    try:
        if isinstance(v, str):
            return float(v)
        a = np.atleast_1d(np.asarray(v, dtype=float))
        return a
    except (TypeError, ValueError):
        return np.nan


# ---------------------------------------------------------------------------
# Obstruction helpers (private functions of @Obstruction)
# ---------------------------------------------------------------------------

def obstructionCenter(obsSolver, Z):
    try:
        b = obsSolver.axialBounds
        return (b[1] + b[2]) / 2
    except Exception:  # noqa: BLE001
        return float(np.asarray(Z).ravel()[0])


def entryValue(e, name):
    if name not in e:
        return np.nan
    x = e[name]
    if isinstance(x, str):
        try:
            return float(x)
        except ValueError:
            return np.nan
    a = np.atleast_1d(np.asarray(x, dtype=float))
    return float(a[0]) if a.size else np.nan


def filmThicknessAt(dataItem, where):
    """Predicted film thickness (model and Henstock-Hanratty) at the measurement location."""
    if dataItem.results is None:
        return np.nan, np.nan, np.nan
    s = dataItem.results
    e = dataItem.entryData
    wall = entryValue(e, "obsWall")
    if not np.isfinite(wall):
        wall = 1
    wall = int(wall) - 1
    if where == "pre":
        seg = s.solutionSets[0].solver
        field = "PreObsFTZLocation"
    else:
        seg = s.solutionSets[2].solver
        wall = wall + 1
        field = "PostObsFTZLocation"
    film = seg.film[-1]
    th = film.THICK()
    try:
        thHH = film.THICKHH()
    except Exception:  # noqa: BLE001
        thHH = np.full(th.shape, np.nan)
    Zs = np.asarray(seg.Z).ravel()
    z = Zs - obstructionCenter(s, Zs)
    zMeas = entryValue(e, field)
    if np.isfinite(zMeas):
        thick = float(interp1(z, th[:, wall], np.array([zMeas]), "linear", np.nan)[0])
        thickHH = float(interp1(z, thHH[:, wall], np.array([zMeas]), "linear", np.nan)[0])
        if np.isnan(thick):
            warnings.warn(f"{e.get('TestName')}: {field} = {zMeas:.4g} m is outside the solved segment "
                          f"[{z.min():.4g}, {z.max():.4g}] m.")
        return thick, thickHH, zMeas
    warnings.warn(f"No {field} in the dataset entry; using the previous fixed node.")
    k = z.size - 1 if where == "pre" else min(3, z.size) - 1
    return float(th[k, wall]), float(thHH[k, wall]), float(z[k])


def _parity(meas, pred, predHH, title):
    plt = _plt()
    fig = newfig("Predicted vs Measured Film Thickness")
    ax = fig.add_subplot(111)
    ax.scatter(meas, pred, s=50, color="#0072BD", label="Three Field Model")
    ax.scatter(meas, predHH, s=50, facecolors="none", edgecolors="#0072BD", label="Henstock and Hanratty")
    xmax = max(np.nanmax(np.concatenate([meas, pred])) * 1.1, 1)
    ax.plot([0, xmax], [0, xmax], "k--", lw=1.2)
    ax.set_xlim(0, xmax)
    ax.set_ylim(0, xmax)
    ax.set_aspect("equal")
    ax.grid(True)
    ax.set_xlabel("Measured film thickness [µm]")
    ax.set_ylabel("Predicted film thickness [µm]")
    ax.legend()
    ax.set_title(title)
    return fig


def plotObsThickness(data, where, rng=None):
    data = _sel(data, rng)
    key = "PreObsFilmThickness" if where == "pre" else "PostObsFilmThickness"
    meas = np.array([entryValue(d.entryData, key) for d in data])
    res = [filmThicknessAt(d, where) for d in data]
    pred = np.array([r[0] for r in res])
    predHH = np.array([r[1] for r in res])
    valid = np.isfinite(meas) & np.isfinite(pred)
    if not np.any(valid):
        warnings.warn("No valid measured/predicted film thickness pairs found to plot.")
        return None
    lbl = "Pre" if where == "pre" else "Post"
    return _parity(meas[valid] * 1e6, pred[valid] * 1e6, predHH[valid] * 1e6,
                   f" {lbl} Obstruction Film Thickness (N={np.count_nonzero(valid)})")


def getPredictedDryoutLocation(d):
    if d.results is None:
        return np.nan
    s = d.results
    try:
        dww = np.asarray(s.DRYWAKEW()).ravel()
        Z = np.asarray(s.solutionSets[2].solver.Z).ravel()
    except Exception as err:  # noqa: BLE001
        warnings.warn(f"Could not get predicted dryout for {d.entryData.get('TestName')} (treated as no dryout): {err}")
        return np.nan
    idx = np.flatnonzero(dww > 0)
    if idx.size:
        return float(Z[idx[0]] - obstructionCenter(s, Z))
    return np.nan


def plotDryoutLocation(data, rng=None):
    """Parity plot of predicted vs measured dryout onset; returns the summary table."""
    plt = _plt()
    data = _sel(data, rng)
    n = len(data)
    name = np.array([str(d.entryData["TestName"]) for d in data])
    zL = np.array([entryValue(d.entryData, "DryoutZLower") for d in data])
    zU = np.array([entryValue(d.entryData, "DryoutZUpper") for d in data])
    zLast = np.array([np.nanmax(_num(d.entryData["MeasurementZLocation"])) for d in data])
    zP = np.array([getPredictedDryoutLocation(d) for d in data])
    measDry = np.isfinite(zU)
    predDry = np.isfinite(zP)
    both = measDry & predDry
    inInt = both & (zP >= zL) & (zP <= zU)
    predOnlyIn = ~measDry & predDry & (zP <= zLast)
    predOnlyBeyond = ~measDry & predDry & (zP > zLast)
    measOnly = measDry & ~predDry
    neither = ~measDry & ~predDry
    zMax = np.nanmax(np.concatenate([zU, zP, zLast]))
    zNone, zSplit, axMax = zMax * 1.2, zMax * 1.1, zMax * 1.28
    x = (zL + zU) / 2
    x[~measDry] = zNone
    y = zP.copy()
    y[~predDry] = zNone
    fig = newfig("Predicted vs Measured Dryout Location")
    ax = fig.add_subplot(111)
    if np.any(measDry):
        ax.errorbar(x[measDry], y[measDry], xerr=[x[measDry] - zL[measDry], zU[measDry] - x[measDry]],
                    fmt="none", ecolor="#0072BD", lw=1.5, capsize=4, label="Two-Track Solver (measured interval)")
    if np.any(~measDry):
        ax.scatter(x[~measDry], y[~measDry], s=50, color="#0072BD", label="Two-Track Solver (no measured dryout)")
    ax.plot([0, zSplit], [0, zSplit], "k--", lw=1.2)
    ax.axvline(zSplit, ls=":", color="0.5")
    ax.axhline(zSplit, ls=":", color="0.5")
    steps = [0.005, 0.01, 0.02, 0.025, 0.05, 0.1, 0.2, 0.5, 1]
    step = next(s for s in steps if zSplit / s <= 6)
    ticks = np.arange(0, zSplit, step)
    ticks = ticks[ticks < zSplit]
    ax.set_xticks(list(ticks) + [zNone])
    ax.set_yticks(list(ticks) + [zNone])
    ax.set_xticklabels([f"{t:g}" for t in ticks] + ["None"])
    ax.set_yticklabels([f"{t:g}" for t in ticks] + ["None"])
    ax.set_xlim(0, axMax)
    ax.set_ylim(0, axMax)
    ax.set_aspect("equal")
    ax.grid(True)
    # multiplicity labels
    pos = np.round(np.column_stack([x, y]) * 1e6) / 1e6
    uniq, inv, counts = np.unique(pos, axis=0, return_inverse=True, return_counts=True)
    for g, c in enumerate(counts):
        if c > 1:
            ax.text(uniq[g, 0] + 0.015 * axMax, uniq[g, 1], f"×{c}", fontsize=9, va="center",
                    bbox=dict(facecolor="w", edgecolor="none", pad=0.5))
    ax.set_xlabel("Measured dryout location z [m]")
    ax.set_ylabel("Predicted dryout location z [m]")
    ax.legend(loc="lower right")
    ax.set_title(f" Dryout Location (N={n})")
    cat = np.array(["both"] * n, dtype=object)
    cat[measOnly] = "measured only"
    cat[predOnlyIn] = "predicted only"
    cat[predOnlyBeyond] = "predicted past last TC"
    cat[neither] = "neither"
    summary = pd.DataFrame({"TestName": name, "MeasuredZLower": zL, "MeasuredZUpper": zU, "PredictedZ": zP,
                            "WithinInterval": inInt, "Category": cat})
    print(f"\nDryout location ({n} runs):")
    print(f"  Dryout measured and predicted:           {both.sum()} ({inInt.sum()} inside the measured interval)")
    print(f"  Measured only (no predicted dryout):     {measOnly.sum()}")
    print(f"  Predicted only (at or before last TC):   {predOnlyIn.sum()}")
    print(f"  Predicted past last TC, none measured:   {predOnlyBeyond.sum()}")
    print(f"  No dryout in either:                     {neither.sum()}\n")
    return summary


_FULL_EXCLUDE = ["PARAM_07_03", "PARAM_07_04", "PARAM_08_02", "PARAM_10_02", "PARAM_15_02", "PARAM_13_02",
                 "PARAM_11_04", "PARAM_12_03", "PARAM_06_04"]
_TC_EXCLUDE = [("PARAM_05_04", [5]), ("PARAM_03_03", [2]), ("PARAM_09_02", [1, 2]), ("PARAM_12_04", [1, 2, 3])]


def _norm(s):
    return str(s).replace("_", "").upper()


def tcKeep(name, nTC):
    keep = np.ones(nTC, dtype=bool)
    if any(_norm(f) == _norm(name) for f in _FULL_EXCLUDE):
        keep[:] = False
    for n, idx in _TC_EXCLUDE:
        if _norm(n) == _norm(name):
            for i in idx:
                if i <= nTC:
                    keep[i - 1] = False
    return keep


def tcParityData(data, quantity, filterOutliers):
    rows = []
    for d in data:
        e = d.entryData
        name = str(e["TestName"])
        zTC = _num(e["MeasurementZLocation"])
        meas = _num(e["Temps"]) if quantity == "temperature" else _num(e["DryWakeWidth"])
        meas = np.array(meas, dtype=float, copy=True)
        nTC = zTC.size
        pred = np.full(nTC, np.nan)
        try:
            s = d.results
            zN = np.asarray(s.solutionSets[2].solver.Z).ravel()
            zN = zN - obstructionCenter(s, zN)
            if quantity == "temperature":
                if not s.htSolution or "centerTemp" not in s.htSolution:
                    raise RuntimeError("Wall heat transfer solution not found (run solveWallHT).")
                vals = np.asarray(s.htSolution["centerTemp"]).ravel()
            else:
                vals = np.asarray(s.DRYWAKEW()).ravel()
            pred = interp1(zN, vals, zTC, "linear", np.nan)
        except Exception as err:  # noqa: BLE001
            warnings.warn(f"Could not get simulated {quantity} for {name}: {err}")
        if filterOutliers:
            keep = tcKeep(name, nTC)
            meas[~keep] = np.nan
            pred = np.array(pred, copy=True)
            pred[~keep] = np.nan
        for k in range(nTC):
            rows.append((name, k + 1, zTC[k], meas[k], pred[k]))
    return pd.DataFrame(rows, columns=["TestName", "TC", "Z", "Measured", "Predicted"])


def _tc_parity_plot(T, title, xlabel, ylabel, figname, zero_origin):
    plt = _plt()
    v = T.dropna(subset=["Measured", "Predicted"])
    if v.empty:
        warnings.warn("No valid measured/simulated pairs found to plot.")
        return None
    fig = newfig(figname, figsize=(6.5, 5.5))
    ax = fig.add_subplot(111)
    allv = np.concatenate([v["Measured"], v["Predicted"]])
    lims = [0, allv.max() * 1.1 or 0.02] if zero_origin else [allv.min() - 2, allv.max() + 2]
    ax.plot(lims, lims, "k--", lw=1.5, label="1:1 Agreement (y=x)")
    colors = ["#0072BD", "#D95319", "#EDB120", "#7E2F8E", "#77AC30"]
    for i, tc in enumerate(sorted(v["TC"].unique())):
        s = v[v["TC"] == tc]
        ax.scatter(s["Measured"], s["Predicted"], s=36, color=colors[i % 5], label=f"TC {tc}")
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.set_aspect("equal")
    ax.grid(True)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title)
    ax.legend(fontsize=9)
    return fig


def plotWallTempParity(data, rng=None, FilterOutliers=False):
    T = tcParityData(_sel(data, rng), "temperature", FilterOutliers)
    _tc_parity_plot(T, "", "Measured Temperature (°C)", "Calculated Temperature (°C)",
                    "Wall Temperature Parity Analysis", False)
    v = T.dropna(subset=["Measured", "Predicted"])
    if not v.empty:
        err = v["Predicted"] - v["Measured"]
        print(f"\nWall temperature parity ({len(err)} TC points): RMSE {np.sqrt(np.mean(err**2)):.2f} C | "
              f"MAE {np.mean(np.abs(err)):.2f} C | MBE {np.mean(err):.2f} C\n")
    return T


def plotDryWakeWidthParity(data, rng=None, FilterOutliers=True):
    T = tcParityData(_sel(data, rng), "wakewidth", FilterOutliers)
    _tc_parity_plot(T, "Parity Plot: Dry Wake Width", "Measured Dry Wake Width (m)",
                    "Simulated Dry Wake Width (m)", "Wake Width Parity Analysis", True)
    return T


# ---------------------------------------------------------------------------
# Other datasets
# ---------------------------------------------------------------------------

def farrell_plotResults(data, solver=None, rng=None):
    data = _sel(data, rng)
    meas = np.array([entryValue(d.entryData, "MeasuredFilmThickness") for d in data])
    pred = np.array([float(d.results.film[-1].THICK()[-1, 0]) if d.results is not None else np.nan for d in data])
    predHH = np.array([float(d.results.film[-1].THICKHH()[-1, 0]) if d.results is not None else np.nan for d in data])
    valid = np.isfinite(meas) & np.isfinite(pred)
    if not np.any(valid):
        warnings.warn("No valid measured/predicted film thickness pairs found to plot.")
        return None
    # NOTE: MATLAB does not filter the Henstock-Hanratty values with `valid`
    # (a size mismatch when some runs are invalid); they are filtered here.
    return _parity(meas[valid] * 1e6, pred[valid] * 1e6, predHH[valid] * 1e6,
                   f" Three Field Model Pre Obstruction Film Thickness (N={np.count_nonzero(valid)})")


def sawai_plotResults(data, solver):
    plt = _plt()
    if solver.lower() != "fourfield":
        return None
    fig1 = newfig("Wave time period", figsize=(12, 8))
    fig2 = newfig("Wave velocity", figsize=(12, 8))
    lines = ["-", "--"]
    markers = ["*", "p"]
    nrow = math.ceil(len(data) / 2)
    ncol = math.ceil(math.sqrt(nrow)) or 1
    nr = math.ceil(nrow / ncol)
    for i, d in enumerate(data):
        e = d.entryData
        mix = d.results.mixSolver.mixture[0]
        film = d.results.film[0]
        HL = float(np.sum((_num(e["WallPower"]) > 0) * _num(e["WallMesh"])))
        oaf = mix.OAFIDX()
        xout = float(mix.XEQ()[-1, 0])
        mflux = float(mix.MFLUX(0)[0, 0])
        z = (np.asarray(film.Z).ravel() - HL) / e["Diameter"]
        uw = film.wave.U[:, 0]
        tw = film.wave.PERIOD()[:, 0]
        twEq = film.wave.EQPERIOD()[:, 0]
        zM = (_num(e["Elevation"]) - HL) / e["Diameter"]
        j, k = i // 2, i % 2
        ax = fig1.add_subplot(nr, ncol, j + 1)
        ax.set_title(f"x_out = {xout:.2f}")
        ax.plot(z[oaf:], tw[oaf:] * 1e3, "k" + lines[k], lw=2, label=f"Model ({mflux:.0f} [kg/m^2/s])")
        ax.plot(z[oaf:], twEq[oaf:] * 1e3, "r" + lines[k], lw=2)
        ax.plot(zM, _num(e["WaveTimePeriod"]), "k" + markers[k], label=f"Data ({mflux:.0f} [kg/m^2/s])")
        ax.set_xlabel("z/d_H [-]")
        ax.set_xlim(-150, 230)
        ax.set_ylabel("Wave time period [ms]")
        ax.axvline(0, color="k", ls="--")
        ax.grid(True)
        ax.legend(loc="upper left", fontsize=8)
        bx = fig2.add_subplot(nr, ncol, j + 1)
        bx.set_title(f"x_out = {xout:.2f}")
        bx.plot(z[oaf:], uw[oaf:], "k" + lines[k], lw=2, label=f"Model ({mflux:.0f} [kg/m^2/s])")
        bx.plot(zM, _num(e["WaveVelocity"]), "k" + markers[k], label=f"Data ({mflux:.0f} [kg/m^2/s])")
        bx.set_xlabel("z/d_H [-]")
        bx.set_xlim(-150, 230)
        bx.set_ylabel("Wave velocity [m/s]")
        bx.set_ylim(0, 9)
        bx.axvline(0, color="k", ls="--")
        bx.grid(True)
        bx.legend(loc="upper left", fontsize=8)
    return fig1, fig2


def _uniquetol(v, tol):
    """MATLAB uniquetol (relative to max(abs(v)))."""
    v = np.asarray(v, dtype=float)
    scale = tol * np.max(np.abs(v)) if v.size else 0
    order = np.argsort(v)
    reps = []
    ids = np.empty(v.size, dtype=int)
    for i in order:
        if reps and abs(v[i] - reps[-1]) <= scale:
            ids[i] = len(reps) - 1
        else:
            reps.append(v[i])
            ids[i] = len(reps) - 1
    return np.array(reps), ids


def _plotparam(ax, data, px, pys, labelx, labely, diag=True, leg=True, markers=("*", ".")):
    m1, i1 = _uniquetol([d.entryData["MassFlux"] for d in data], 0.04)
    m2, i2 = _uniquetol([d.entryData["Pressure"] for d in data], 0.11)
    colors = ["#0072BD", "#D95319", "#EDB120", "#7E2F8E", "#77AC30", "#4DBEEE", "#A2142F"]
    for k, py in enumerate(pys):
        c = 0
        for n2 in range(len(m2)):
            for n1 in range(len(m1)):
                sel = (i1 == n1) & (i2 == n2)
                if not np.any(sel):
                    c += 1
                    continue
                ax.plot(np.asarray(px)[sel], np.asarray(py)[sel], markers[k], color=colors[c % 7], ms=8, lw=2,
                        label=f"{m2[n2]/1e6:g} [MPa] - {m1[n1]:g} [kg/m^2/s]" if k == 0 else "_nolegend_")
                c += 1
    if diag:
        r = [0, max(ax.get_xlim()[1], ax.get_ylim()[1])]
        ax.plot(r, r, "k-")
        ax.plot(np.array(r) / 1.2, r, "k:")
        ax.plot(r, np.array(r) / 1.2, "k:")
        ax.set_xlim(r)
        ax.set_ylim(r)
    ax.set_xlabel(labelx)
    ax.set_ylabel(labely)
    ax.set_xlim(0, ax.get_xlim()[1])
    ax.set_ylim(0, ax.get_ylim()[1])
    ax.grid(True)
    if leg:
        ax.legend(fontsize=8)


def wurtz_plotResults(data, param, solver):
    plt = _plt()
    NZ = data[0].results.NZ
    z = NZ - 1
    ev = lambda k: np.array([d.entryData[k] for d in data], dtype=float)  # noqa: E731
    name = str(data[0].entryData["TestName"])
    p = param.lower()
    s = solver.lower()
    fig = newfig(f"{name} - {param}", figsize=(12, 5))
    Rev = lambda: np.array([float(d.results.mixSolver.mixture[0].vapor.RE()[-1, 0]) for d in data])  # noqa: E731
    if p == "quality":
        if s == "mixture":
            calc = [float(d.results.mixture[0].XEQ()[z, 0]) for d in data]
        else:
            calc = [float(d.results.mixSolver.mixture[0].XEQ()[z, 0]) for d in data]
        _plotparam(fig.add_subplot(111), data, ev("Xout"), [calc], "Experimental outlet quality [-]", "Calculated outlet quality [-]")
    elif p == "filmflow":
        calc = [float(d.results.film[0].W[z, 0]) for d in data]
        _plotparam(fig.add_subplot(111), data, ev("FilmFlow"), [calc], "Measured film flow [kg/s]", "Calculated film flow [kg/s]")
    elif s == "fourfield":
        wave = lambda d: d.results.film[0].wave  # noqa: E731
        if p == "basethickness":
            calc = np.array([float(d.results.film[0].base.THICK(z).ravel()[0]) for d in data])
            dH = np.array([d.results.inputSet.geometry.HDIAM for d in data])
            perim = np.array([d.results.inputSet.geometry.PERIM[0] for d in data])
            muf = np.array([d.results.fluid[0].MUF for d in data])
            Ref = 4 * ev("FilmFlow") / (perim * muf)
            lec = 5.37e-5 * Rev() ** -0.64 * Ref ** 1.21 * dH
            _plotparam(fig.add_subplot(121), data, Rev(), [ev("BaseThickness") * 1e3, lec * 1e3, calc * 1e3],
                       "Vapor Reynolds number [-]", "Base film thickness [mm]", False, False, ("o", "*-", ".--"))
            _plotparam(fig.add_subplot(122), data, ev("BaseThickness") * 1e3, [lec * 1e3, calc * 1e3],
                       "Measured base film thickness [mm]", "Calculated base film thickness [mm]")
        else:
            spec = {
                "wavestrouhal": None,
                "wavevelocity": (lambda d: wave(d).U[z, 0], ev("WaveVelocity"), 1, "Wave velocity [m/s]"),
                "waveperiod": (lambda d: wave(d).PERIOD(z).ravel()[0], 1 / ev("WaveFrequency"), 1e3, "Wave time period [ms]"),
                "wavenumberdensity": (lambda d: wave(d).N(z).ravel()[0], ev("WaveNumberDensity"), 1, "Wave number density [m^-1]"),
                "waveamplitude": (lambda d: wave(d).AMPLITUDE(z).ravel()[0], ev("WaveAmplitude"), 1e3, "Wave amplitude [mm]"),
                "wavespacing": (lambda d: wave(d).SPACING(z).ravel()[0], ev("WaveSpacing"), 1e3, "Wave spacing [mm]"),
            }
            if p == "wavestrouhal":
                calc = np.array([float(wave(d).EQSTROUHAL(z).ravel()[0]) for d in data])
                dH = np.array([d.results.inputSet.geometry.HDIAM for d in data])
                Uv = np.array([float(d.results.mixSolver.mixture[0].vapor.U()[-1, 0]) for d in data])
                meas = ev("WaveFrequency") * dH / Uv
                lec = 1.1236e-4 * Rev() ** 0.5
                _plotparam(fig.add_subplot(121), data, Rev(), [meas, lec, calc], "Vapor Reynolds number [-]",
                           "Wave Strouhal number [-]", False, False, ("o", "*-", ".--"))
                _plotparam(fig.add_subplot(122), data, meas, [lec, calc], "Measured wave Strouhal number [-]",
                           "Calculated wave Strouhal number [-]")
            elif p == "waveshape":
                calc = np.array([float(wave(d).SHAPEFACTOR(z).ravel()[0]) for d in data])
                perim = np.array([d.results.inputSet.geometry.PERIM[0] for d in data])
                muf = np.array([d.results.fluid[0].MUF for d in data])
                Ww = ev("FilmFlow") * np.array([wave(d).W[z, 0] / d.results.film[0].W[z, 0] for d in data])
                Rew = 4 * Ww / perim / muf
                _plotparam(fig.add_subplot(111), data, Rew, [(Rew / 1.325e5) ** 2, calc], "Wave Reynolds number [-]",
                           "Wave shape factor [-]", False, False, ("*-", ".--"))
            elif p == "wavedrag":
                calc = np.array([float(wave(d).DRAGCOEF(z).ravel()[0]) for d in data])
                Revw = np.array([float(wave(d).REV()[-1, 0]) for d in data])
                _plotparam(fig.add_subplot(111), data, Revw, [(1.35e5 / Revw) ** 2 + 0.437, calc],
                           "Vapor (wrt waves, d = 0.02) Reynolds number [-]", "Wave Strouhal number [-]",
                           False, False, ("*-", ".--"))
            elif p in spec:
                fn, meas, sc, lab = spec[p]
                calc = np.array([float(fn(d)) for d in data])
                _plotparam(fig.add_subplot(121), data, Rev(), [meas * sc, calc * sc], "Vapor Reynolds number [-]",
                           lab, False, False, ("o", ".--"))
                _plotparam(fig.add_subplot(122), data, meas * sc, [calc * sc], "Measured " + lab[0].lower() + lab[1:],
                           "Calculated " + lab[0].lower() + lab[1:], True, True, (".",))
    return fig


def groeneveld_plotResults(data, solver, rng):
    plt = _plt()
    bc = lambda k: np.array([d.entryData[k] for d in data], dtype=float)  # noqa: E731
    fig = newfig("Check outlet quality")
    ax = fig.add_subplot(111)
    ax.plot(bc("XOUT"), [d.misc[0]["X"] for d in data], ".")
    ax.set_xlabel("Reported outlet quality [-]")
    ax.set_ylabel("Predicted outlet quality [-]")
    ax.set_xlim(rng["XOUT"])
    ax.set_ylim(rng["XOUT"])
    ax.plot(rng["XOUT"], rng["XOUT"], "k--")
    ax.grid(True)
    figs = [fig]
    if solver == "ThreeField":
        for yp in ("WL", "CPR"):
            figs.append(_groeneveld_scatter(data, yp, rng))
        WL0 = np.array([d.misc[0]["WL"] for d in data])
        CPR = np.array([d.misc[-1]["CPR"] for d in data])
        CHFm = bc("HeatFlux")
        CHFc = CHFm * CPR
        f = newfig("Histograms & CPR vs MFF", figsize=(10, 8))
        a = f.add_subplot(221); a.hist(WL0, bins=np.arange(-1, 1.01, 0.1)); a.set_xlabel("Min film flow [kg/s/m]")
        a = f.add_subplot(222); a.hist(CPR, bins=np.arange(0, 2.01, 0.1)); a.set_xlabel("P/M critical power")
        a = f.add_subplot(223); a.plot(WL0, CPR, "."); a.set_xlim(-1, 1); a.set_ylim(0, 2)
        a.plot([-1, 1], [0, 2], "k--"); a.set_xlabel("Min film flow [kg/s/m]"); a.set_ylabel("P/M critical Power Ratio")
        a = f.add_subplot(224); a.plot(CHFm / 1e3, CHFc / 1e3, ".")
        r = [0, max(a.get_xlim()[1], a.get_ylim()[1])]
        a.plot(r, r, "k--"); a.set_xlabel("Measured CHF [kW/m^2]"); a.set_ylabel("Predicted CHF [kW/m^2]")
        figs.append(f)
    return figs


def _groeneveld_scatter(data, yparam, rng):
    plt = _plt()
    if yparam == "WL":
        y = np.array([d.misc[0]["WL"] for d in data]); yname, yunit, yr, yref = "Min film flow", "[kg/s/m]", (-1, 1), 0
    else:
        y = np.array([d.misc[-1]["CPR"] for d in data]); yname, yunit, yr, yref = "P/M critical power", "[-]", (0, 2), 1
    params = ["Pressure", "MassFlux", "X", "InletSubcooling", "Diameter", "Length", "LD", "AFL", "E0"]
    names = ["Pressure", "Mass Flux", "X outlet", "Inlet subcooling", "Diameter", "Length", "L/D", "Annular flow length", "E0"]
    units = ["Pa", "kg/s/m^2", "-", "J/kg", "m", "m", "-", "m", "-"]
    fig = newfig(f"{yname} scatter plots", figsize=(12, 10))
    for k, pn in enumerate(params):
        ax = fig.add_subplot(3, 3, k + 1)
        try:
            x = np.array([d.entryData[pn] for d in data], dtype=float)
        except KeyError:
            x = np.array([d.misc[0][pn] for d in data], dtype=float)
        ax.plot(x, y, ".")
        xr = rng[pn] if pn in rng else (0, ax.get_xlim()[1])
        ax.set_xlim(xr)
        ax.plot(xr, [yref, yref], "k--")
        ax.set_xlabel(f"{names[k]} [{units[k]}]")
        ax.set_ylabel(f"{yname} {yunit}")
        ax.set_ylim(yr)
        ax.grid(True)
    return fig


def adamsson_plotResults(data, name="", param="film"):
    plt = _plt()
    n = len(data)
    nc = math.ceil(math.sqrt(n))
    nr = math.ceil(n / nc)
    fig = newfig(name or "Adamsson2006", figsize=(4 * nc, 3.2 * nr))
    for i, d in enumerate(data):
        e = d.entryData
        r = d.results
        mix = r.mixSolver.mixture[0]
        film = r.film[0]
        drop = r.drop[0]
        z = np.asarray(r.Z).ravel()
        af = np.arange(mix.OAFIDX(), r.NZ)
        ax = fig.add_subplot(nr, nc, i + 1)
        ax.set_title(str(e["TestName"]).replace("_", " "))
        if param.lower() == "film":
            ax.plot(z[af], mix.vapor.W(af).ravel(), ".-", label="Vapor")
            ax.plot(z[af], film.W.reshape(-1, order="F")[af], ".-", label="Film (pred.)")
            ax.plot(z[af], drop.W.ravel()[af], ".-", label="Drop (pred.)")
            ax.plot(_num(e["Elevation"]), _num(e["FilmFlow"]), "ks", label="Film (meas.)")
            dropFlow = interp1(z, mix.liquid.W().ravel(), _num(e["Elevation"])) - _num(e["FilmFlow"])
            ax.plot(_num(e["Elevation"]), dropFlow, "ko", label="Drop (meas.)")
            ax.set_xlabel("Elevation [m]"); ax.set_xlim(0, 4); ax.set_ylabel("Mass flow rate [kg/s]")
            ax.legend(loc="upper left", fontsize=7)
        else:
            ax.plot(z, mix.HFLUX[:, 0] / 1e3, ".-")
            ax.set_ylabel("Heat flux [kW/m^2]"); ax.set_ylim(200, 1800)
            ax2 = ax.twinx(); ax2.plot(z, mix.XEQ().ravel(), ".-", color="#D95319")
            ax2.set_ylabel("Equilibrium quality [-]"); ax2.set_ylim(-0.1, 0.8)
            ax.set_xlabel("Elevation [m]"); ax.set_xlim(0, 4)
        ax.grid(True)
    fig.tight_layout()
    return fig
