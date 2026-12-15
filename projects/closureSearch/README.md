# Closure search for wake dryout (obstructed annular flow)

Tools to find the combination of available openstream closure relations that
best predicts dryout onset behind the obstruction, using the 60
large-obstruction runs (`*_L`) of `+Obstruction`
(`Obstructed_Annular_Flow_Data.xlsx`, sheet "Joes Data", 4-wall MFVAL
geometry: heated 36 mm walls 1 and 3, unheated 12 mm walls 2 and 4). The
driver is `projects/ClosureSearch.m` (`obsSize` selects the obstruction size);
this folder holds the functions it uses.

Every stage runs the full `ObstructionSolver.solve`, the same solver as
`projects/Obstruction.m`. There is no separate pre-obstruction (Farrell2024)
or upstream-only solve any more, so changes to the obstruction solver are
always part of the search.

## 1. How a two-track solve is put together (what the search relies on)

`ObstructionSolver.solve` does, in order:

1. **Mixture solve on the whole, unobstructed channel** (`MixtureSolver`, once).
   Every segment then uses a subset of this one solution. The obstruction
   never feeds back into the mixture: pressure drop, wall shear `TAUW`, vapor
   velocity and void are the same with or without obstruction closures.
2. **Segment 1, inlet to obstruction leading edge**: three-field solve on the
   mixture subset. No obstruction closure has been used yet.
3. **Segment 2, along the obstruction**: three-field solve continuing from segment 1.
4. **Split into two tracks** (`InputSet.SplitBySpanPosition`): wake width from
   `WAKEWIDTH`. `LARGEOBS` uses the film Reynolds number and the vapor shear on
   the film (`FVAPOR`, which depends on `VAPORFRIC` and the mixture vapor
   velocity) at the end of segment 1.
5. **Film mass split** (`AbstractField.copyFlowProperties`, "continue" mode):
   `OBSWSPLIT` (`COEFFICIENT`: `OBSWSPLITCOEF`; `BASEFILM`: base film fraction
   from `BASEYPLUS` and `VELPROFILE`) sets the wake track's inlet film flow.
6. **Segment 3, wake**: three-field solve on each track. Entrainment,
   deposition, evaporation, film friction and `FILMCROSSFLOW` act here again.
7. **Post-processing, not fed back**: `DRYWAKEW` (`DRYWAKEWIDTH`, `WLDRY`) and
   `solveWallHT` (`KWALL`, `BASEYPLUS` through `HTCWAKE`/`HTC`, wall geometry).

Under `MOMENTFILM = ALGEBRAIC` the film velocity is
`sqrt(2 TAUW / (rho_f Cw))`, so the film thickness `WL / (rho_f U)` depends on
the mixture wall shear, the thin-film friction factor and the film flow. The
film flow depends on the inlet entrained fraction and on entrainment,
deposition and evaporation.

## 2. Which closures can affect which measurement

| Measurement | Closures that can change it | Cannot change it |
|---|---|---|
| Pre-obstruction FT | Mixture: `TPFM`, `SPMTM`/`FRICTION`, `VOID`*, `OAFTRANSITION`. Three-field: `OAFENTRAINED`/`OAFDROPRATIO`, `ENTRAINMENT`, `DEPOSITION`, `MOMENTFILM`, `THINFILMFRIC` (+`RETRANSITION`, `FWLAM`), `VAPORFRIC`*, `MOMENTDROP` | Every obstruction closure (structural: segment 1 is solved first) |
| Post-obstruction FT | All of the above, plus `WAKEWIDTH`, `OBSWSPLIT` (+`OBSWSPLITCOEF`, `VELPROFILE`, `BASEYPLUS`) | `DRYWAKEWIDTH`, `WLDRY`, wall HT inputs |
| Dryout onset, `EMPIRICAL` | Initial wake film flow and wake width (everything above), heat flux | Wake film evolution: entrainment, deposition, crossflow inside the wake |
| Dryout onset, `TWOTRACK` | Wake film evolution (`ENTRAINMENT`, `DEPOSITION`, `FILMCROSSFLOW`, evaporation), `WLDRY` | |
| Dry wake width | `DRYWAKEWIDTH` and everything upstream of it | |
| Wall temperature | Dry wake width, `BASEYPLUS` (HTC), `KWALL`, wall geometry | |

\* With `TPFM = HOMOGENEOUS` and `MOMENTFILM = ALGEBRAIC`, `VOID` and
`VAPORFRIC` do not enter the pre-obstruction film at all: `TAUW` does not use
void, and `FVAPOR` is not used by the algebraic film velocity. Both still
enter the `LARGEOBS` wake width through `FVAPOR`. A factor can be inert for one
measurement and active for the next. That is why the search re-screens such
factors downstream instead of fixing them.

The rows marked "structural" follow from the solution order and hold for any
closure choice. The other rows are read from the code and are checked
empirically by the screening step in every stage.

## 3. The algorithm

**Principle.** Calibrate in the order information flows: each measurement is
used to choose only the closures that can affect it, and closures chosen
upstream are held fixed downstream. This keeps the number of simulations
manageable and stops downstream closures from compensating for upstream errors.

**Stage loop.** Each stage has the same four steps.

1. **Screen** (`csOAT` + `csScreen`): change one factor at a time from the
   current best closure set and record the largest per-run change in this
   stage's measurement. Factors below the tolerance are inert *for this
   measurement*.
2. **Factorial** (`csStageFactors` + `csExpand`): all combinations of the
   influential factors, around every closure set carried forward from the
   previous stage. Conditional sub-options are expanded as one factor
   (`csBundle`/`csUnion`), e.g. `OBSWSPLITCOEF` only with `COEFFICIENT`.
3. **Rank** (`csRank`):
   - drop closure sets that converge on fewer than 95 % of runs;
   - score the rest only on the runs they *all* converged on (common
     support), so a closure set cannot look better by failing on hard runs.
     `Obstruction.m` drops non-converged runs per closure set, which biases
     comparisons between closure sets;
   - apply constraints so a downstream choice cannot degrade an upstream
     measurement by more than a set margin;
   - sort on the primary metric, break ties on a secondary metric.
4. **Carry a beam** of the best K (plus anything within the tie tolerance),
   not a single winner. Film thickness alone does not determine film flow:
   the same thickness can come from more film flowing slowly or less film
   flowing fast. Only film flow matters for dryout. Closure sets that are
   indistinguishable on thickness are passed downstream so the
   post-obstruction and dryout data can tell them apart. `csRunTable` shows
   entrained fraction, film flow and velocity for that check.

**Stages.**

| Stage | Solver mode | Varies | Ranked on | Constraint |
|---|---|---|---|---|
| 0 Numerics | full | `NNODES`/`NNODESWAKE`, `ERRORWF`, `RELAXUF` | effects must be below tolerances | |
| 1a/1b Adiabatic upstream | full | mixture + three-field closures, unheated runs | `FTpre_rmse_um` | |
| 1c Heated upstream | full | closure sets within 2 ties of the adiabatic best, all pre-obstruction runs | `FTpre_rmse_um` | adiabatic score within 2 ties |
| 2 Split/wake | full | `OBSWSPLIT` (`COEFFICIENT` 0.53, or `BASEFILM` × `VELPROFILE` × `BASEYPLUS` grid), `WAKEWIDTH`, re-opened `VAPORFRIC`/`VOID` | `FTpost_rmse_um` | FTpre within 2 tie widths of the best stage-2 FTpre (full solve) |
| 3 Dryout | full | `DRYWAKEWIDTH`, `FILMCROSSFLOW` (with `TWOTRACK`) | `DO_mae_mm` | FTpre and FTpost within 2 tie widths |
| 4 Validation | full + wall HT | finalists only | reports DWW and wall temperature | |

**Fixed by the experiment, not searched.**
- `OAFENTRAINED = EQUILIBRIUM`. A 175 D adiabatic development section
  upstream of the test section lets the annular flow develop, so
  entrainment and deposition are in equilibrium at the inlet. The inlet
  drop fraction then follows from whichever entrainment/deposition pair is
  being tested.
- No coefficient tuning, except `BASEYPLUS` with `OBSWSPLIT = BASEFILM`
  (base film thickness in wall units is not known). Each closure is used
  at its own coefficients: `COEFFICIENT` at 0.53, `TWOTRACK` at the default
  `WLDRY`. `csProfile` shows whether the `BASEYPLUS` optimum is clear, flat
  or at the grid edge.
- Dryout location from the thermocouple rise (`detectDryout`, 0.5 °C
  above the most upstream wet TC; `riseThreshold` in `ClosureSearch.m`,
  which recomputes the measured interval at that threshold).

**Measurement locations.** Film thickness is compared where it was measured.
Every dataset entry carries `PreObsFTMeasZLocation` and
`PostObsFTMeasZLocation`, absolute positions from the channel inlet (0.403 m
and 0.4375 m for the large obstruction; obstruction center
`ObstructionZLocation` = 0.42 m). `plotPreObsThickness`,
`plotPostObsThickness` and `csErrors` interpolate the predicted profile to
these locations (`csErrors` works relative to the obstruction center). The
private helper `filmThicknessAt` does it for the plots. Datasets without the
fields fall back to the old fixed nodes.

**Tolerances**, from the measurement uncertainty.
- Film thickness: u = 8.6 µm. Screening counts a factor as influential if
  it moves any run by more than u/2. Ranking treats RMSE differences
  below u/√N (about 1.1 µm for 60 runs) as ties: that is the standard
  error that random measurement error alone puts on an RMSE over N runs.
- Dryout onset: no uncertainty is listed. The 10 mm thermocouple spacing
  is already in the interval error, so the tolerance is about one wake node
  (2 mm), the model's own resolution.

**Metrics** (`csErrors`, `csScore`).
- Film thickness, primary: absolute RMSE in µm (`_rmse_um`), with bias,
  RMSE/u (`_nrmse`, about 1 means errors at the measurement uncertainty)
  and the fraction within ±u. The uncertainty is absolute, so an absolute
  metric weights runs by how well they are measured. Downstream films
  (8–55 µm) carry 16–110 % relative uncertainty and would dominate a
  relative metric. Log-ratio metrics (`_rmsLog`, MAPE, within ±25 %) are
  still reported. Unheated and heated runs are reported separately. The
  unheated runs have no evaporation, so they isolate entrainment,
  deposition and friction.
- Dryout onset: the measurement is an interval between the last wet and the
  first dry thermocouple, or "no dryout up to the last TC". The error is zero
  inside the interval and otherwise the distance to it. Predicting no dryout
  when dryout was measured costs the distance from the interval to the end of
  the wake domain. Predicting dryout when none was measured costs the distance
  to the last TC. Hit rate and classification counts are reported alongside.

**Overfitting check** (`csCrossValidate`). Leave one test condition (PARAMxx,
four heat fluxes) out, choose the best closure set on the other 14, score it on
the held-out condition. No new simulations are needed. A large gap between
in-sample and cross-validated error, or an unstable choice across folds, means
the winner is tuned to particular conditions. This matters most for continuous
coefficients (`OBSWSPLITCOEF`, `BASEYPLUS`, `WLDRY`, `OKAWACOEFS`).

## 4. Using the tool

Run `projects/ClosureSearch.m` section by section and review each stage's
tables before starting the next. Set `SMOKE = true` first for a quick
end-to-end check on 3 runs.

| Function | Purpose |
|---|---|
| `csBaseline` | Reference closure set (copy of `Obstruction.m`) |
| `csLevels`, `csBundle`, `csUnion` | Define factor levels, conditional groups, alternatives |
| `csOAT`, `csExpand` | Screening set, factorial around parents |
| `csRun` | Run or load from cache, in parallel, resumable |
| `csErrors`, `csScore` | Per-run errors, per-closure-set metrics |
| `csScreen`, `csStageFactors` | Influence summary, factors for the factorial |
| `csRank`, `csCrossValidate` | Ranking with beam, leave-one-condition-out check |
| `csRunTable` | Per-run comparison and internal state for one closure set |
| `csProfile` | Metric versus one coefficient (e.g. `BASEYPLUS`) per combination of the rest |
| `csVersion` | Record version; bump after changing extraction or the solver |
| `csRebuild` | Re-run one closure set as `Obstruction` objects for the existing plots |
| `csPlotScreen`, `csPlotRanking` | Charts |

**Cost.** One case takes 5–10 s for the full solve on one worker. With 6
workers, a closure set costs roughly 80 s for all 60 runs (stage 1 uses
the 14 adiabatic or 55 pre-obstruction runs). A 250-member factorial on all
60 runs is then about 6 h. Wall HT adds about 1 s per case and is only run
in stage 4.

**Cache.** `results/cache_v3/<md5>.mat` per closure set, keyed on every model
and options value. A changed baseline value gives new keys, so stale results
are never reused. Neither a solver code change nor a dataset change alters
the key: bump `csVersion` (older records are then re-run) or use a new
folder. A cached record is also only reused for the same `TestName` as the
dataset row. The older folders `results/cache` and `results/cache_pre` hold
records of the previous (single-wall, Farrell2024) setup and are not read.
Input files for the parallel workers go to `tempdir/closureSearch`, one
folder per process, so a closure set's cases never share a folder.

## 5. Things found in the code that affect the search

- **`BASEFILM` split above 1 (fixed).** `eta = baseThick/thick` was not
  limited to 1, so the Nusselt-profile fraction `(3 eta^2 - eta^3)/2` could
  exceed 1. It reached 2.3 on PARAM05_04 with `UNIFORM` and `BASEYPLUS = 12`,
  meaning the wake received more film than was incident on the obstruction
  width. `AbstractField` now uses `eta = min(eta, 1)`. The split ratio alone
  does not guarantee a wake deficit: wake film per unit width also depends on
  the wake width relative to the obstruction diameter. `csScore` reports
  `wakeWLratio_max` (wake/free-stream film flow per unit width at the first
  wake node), which should stay below 1 given the observed deficit.
- **`BASEYPLUS` has two roles.** It sets the `BASEFILM` split (stage 2) and the
  wet-wall HTC (stage 4). Choosing it in stage 2 fixes the HTC.
- **`EMPIRICAL` distance reference (fixed, Dec 2026).** The wake boiling
  number now uses the distance from the obstruction center, the same
  reference as the measured dryout interval (`csErrors` shifts the absolute
  dataset locations by `ObstructionZLocation`).
- **`EMPIRICAL` onset.** Dryout starts where the wake boiling number reaches
  its fitted threshold, so the onset scales with the initial wake film flow
  per unit width divided by the heat flux. Matching post-obstruction film
  flow largely fixes the onset for this model.
- **`VAPORFRIC = CONSTANT` (fixed, Dec 2026).** `CONSTANT`, `WALLIS` and
  `WALLISTHICK` use `VAPORFRICCST` (0.005) again; the Haaland-based Wallis
  forms are `WALLISSMOOTH` / `WALLISTHICKSMOOTH`. `CONSTANT` can now be
  screened.
- **Errors are caught per case.** `csRunOne` (and `Dataset.runCase`, since
  Dec 2026) catch errors per run, so one failure does not stop a batch.
- **Stage 1 uses the full obstruction solve (changed Dec 2026).** Earlier
  versions ran stage 1 on the Farrell2024 pre-obstruction dataset (a
  three-field solve of a channel ending at the upstream measurement) or in
  an "upstream" mode that copied the first lines of `ObstructionSolver.solve`.
  Both could drift from the obstruction solver, so both were removed. The
  segment-1 film of the full solve is interpolated to
  `PreObsFTMeasZLocation` (0.403 m). Stage 1 now costs about twice as much
  per case.
- **Runs with suspect upstream film.** PARAM01_01_L to _04_L and
  PARAM07_03_L were filtered by the experimenter (reason not recorded), so
  their upstream film is treated as suspect. They are not run in stage 1,
  and `csErrors` leaves their upstream film out of the score by default
  (`excludeFTpre`). Their wake and dryout data are still used.
- **Upstream film bias (found with the old single-wall setup).** With the
  baseline closures and the old single 0.096 m wall, unheated runs were
  about 25 um thin on average, up to 40 % at high inlet quality. This
  predates the 4-wall geometry (the heated walls now get the measured heat
  flux, about 33 % more than the single-wall average) and the corrected
  pressure/Tsat data, so it needs to be checked again.
- **`FILMCROSSFLOW = FTPOTENTIAL` has a placeholder coefficient.**
  `AbstractFilm.CROSSFLOWW` hardcodes `C = 0.5` kg/(s m^2), chosen only to
  demonstrate the model. For a 20 um thickness difference it moves several
  hundred times less liquid than the heated wall evaporates, so it behaves
  like `NONE`, upstream and in the wake. Screening it in stage 3 at this
  value is not informative. Once the adiabatic film agrees, the plan is
  to expose `C`, sweep it on the 4-wall geometry, and see which crossflow
  form between the heated and unheated walls best predicts the heated
  upstream film.
