% CLOSURESEARCH Staged search for the closure set that best predicts wake dryout.
%
% Runs the large-obstruction (*_L) obstructed annular flow cases (same
% dataset, 4-wall MFVAL geometry and solver as projects/Obstruction.m) over
% many closure sets, working downstream. Every stage uses the full
% ObstructionSolver.solve, so solver changes are always included:
%
%   Stage 0  numerics         results must not depend on mesh/tolerance
%   Stage 1  upstream film    mixture + three-field closures  -> pre-obstruction FT
%   Stage 2  obstruction split/wake width closures            -> post-obstruction FT
%   Stage 3  wake dryout closures                             -> dryout onset location
%   Stage 4  validation       dry wake width, wall temperature
%
% Each stage: one-at-a-time screening (which factors move this observable
% at all) -> factorial over the influential factors, around every closure
% set carried forward from the previous stage -> rank -> carry a beam of
% the best K forward. See closureSearch/README.md for the reasoning.
%
% Choices fixed by the experiment (not searched):
%   - OAFENTRAINED = EQUILIBRIUM: 175 D adiabatic development section
%     upstream of the test section, so entrainment/deposition equilibrium
%     at the inlet.
%   - Available closures are compared at their own coefficients. The only
%     tuned coefficient is BASEYPLUS (with OBSWSPLIT = BASEFILM).
%   - Dryout location from the thermocouple rise (detectDryout, recomputed
%     below with riseThreshold = 0.5 C above the most upstream wet TC).
%   - Film thickness compared at PreObsFTMeasZLocation / PostObsFTMeasZLocation
%     from the dataset (absolute z: 0.403 m / 0.4375 m for the large
%     obstruction, center at 0.42 m).
%
% Results are cached per closure set in closureSearch/results/cache_v3, so
% re-running a section only simulates what is new. Run section by section
% (Ctrl+Enter) and review each stage before starting the next.
%
% openstream and openstream-database must be on the MATLAB path.

clear variables

%% Setup
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'closureSearch'));
if strcmp(which('Inputs.Input'), '')
    error('openstream is not on the MATLAB path.');
end

SMOKE = getenv("CS_SMOKE") == "1";   % true: 3 runs, 1 level per factor, quick end-to-end check (set CS_SMOKE=1)

obsSize       = "L";              % obstruction size: "L" = large (2.5 mm, *_L runs), "S" = small (*_S)
riseThreshold = 0.5;              % [C] TC rise above the most upstream wet TC that counts as dry

alldata = Obstruction.Obstruction();
names   = string(alldata.dataset.TestName);
runs    = find(endsWith(names, "_" + obsSize)).';
if SMOKE
    runs = find(ismember(names, ["PARAM03_01" "PARAM05_04" "PARAM13_03"] + "_" + obsSize)).';   % unheated, early dryout, late dryout
end
fprintf("Closure search on %d runs (obstruction size %s)\n", numel(runs), obsSize);

% Measured dryout interval at the chosen threshold (overrides the values
% stored in Obstruction.xml, so the threshold is explicit here).
dryRes = Obstruction.data.detectDryout(RiseThreshold=riseThreshold, WriteXml=false, ReportPath="", Verbose=false);
[found, iRes] = ismember(names, [dryRes.TestName]);
assert(all(found), 'detectDryout did not return every dataset run.');
alldata.dataset.DryoutTCIndex    = [dryRes(iRes).DryoutTCIndex].';
alldata.dataset.DryoutZLower     = [dryRes(iRes).DryoutZLower].';
alldata.dataset.DryoutZUpper     = [dryRes(iRes).DryoutZUpper].';
alldata.dataset.WakeDryoutZLower = [dryRes(iRes).WakeDryoutZLower].';
alldata.dataset.WakeDryoutZUpper = [dryRes(iRes).WakeDryoutZUpper].';

% Measurement uncertainty and tolerances
ftU      = 8.6e-6;                 % [m] film thickness measurement uncertainty
ftScreen = ftU / 2;                % [m] screening: a factor matters if it moves any run's FT by more than this
ftTie    = ftU / sqrt(numel(runs)) * 1e6;  % [um] ranking: RMSE differences below this are not resolvable
                                   %      (standard error of random measurement error over all runs)
zTol     = 0.002;                  % [m] dryout onset: ~ one wake node (51 nodes over ~0.104 m).
                                   %      The measured interval (10 mm TC spacing) is handled by the error definition.
K        = 5;                      % beam size carried between stages

% cache_v3: records of the current dataset (csVersion 3). The older cache
% folders (cache, cache_pre) hold results of the previous dataset.
runOpts = {'cacheDir',    fullfile(here, 'closureSearch', 'results', 'cache_v3'), ...
           'workDir',     fullfile(tempdir, 'closureSearch'), ...
           'nWorkers',    6};
scoreOpts = {'ftUncertainty', ftU, ...
             'dryoutSource',  "temperature"};

base = csConfig(csBaseline(), struct(), "baseline");

% Stage checkpoints (scores, rankings, configs) and figures go here.
% Set CS_OUTDIR to choose the folder, e.g. for an unattended batch run.
outDir = string(getenv("CS_OUTDIR"));
if outDir == "", outDir = string(fullfile(here, "closureSearch", "results", "run_" + string(datetime("now", "Format", "yyyyMMdd_HHmm")))); end
if ~isfolder(outDir), mkdir(outDir); end
fprintf("Checkpoints and figures: %s\n", outDir);

%% Stage 0 - numerical sensitivity
% Closure rankings are only meaningful if numerics are converged. Compare
% the baseline with a refined mesh and tighter iteration settings on all
% three observables. Effects should be well below the tolerances above.
% (Smoke test on 3 runs: at the measurement locations, doubling the mesh
% changed FT by < 0.2 um, but moved dryout onset by up to 2.5 mm, about
% one wake node. Check this on all runs first.)
num.MESH    = {struct('NNODES', 210, 'NNODESWAKE', 101)};
num.WAKE    = {struct('NNODESWAKE', 101)};
num.ERRORWF = csLevels('OPT_ERRORWF', 1e-9);
num.RELAXUF = csLevels('OPT_RELAXUF', 0.05);
cfg0 = csOAT(base, num);
R0 = csRun(cfg0, runs, alldata, runOpts{:}, 'mode', "full");
E0 = csErrors(R0, cfg0, runs, alldata, scoreOpts{:});
csScreen(E0, cfg0, "FTpre",  "FTpre_rmse_um",  ftScreen);
csScreen(E0, cfg0, "FTpost", "FTpost_rmse_um", ftScreen);
csScreen(E0, cfg0, "zDry",   "DO_mae_mm",      zTol);
% If the mesh matters, update NNODES/NNODESWAKE in csBaseline.m and re-run.
checkpoint(outDir, "stage0", who);

%% Stage 1 setup - pre-obstruction film from the full obstruction solve
% Stage 1 runs the same full ObstructionSolver.solve as every other stage
% and compares the segment-1 film at PreObsFTMeasZLocation. Only the
% upstream film is scored here, but the full solve keeps stage 1 consistent
% with the obstruction solver (and its cached records are reused by later
% stages when a closure set recurs).
%
% Runs whose upstream film the experimenter filtered as suspect
% (PARAM01_xx_L, PARAM07_03_L; csErrors option excludeFTpre) are not run
% here, and csErrors leaves their upstream film out of the score in the
% later stages.
%
% Order: adiabatic runs first (inlet equilibrium is exact, no evaporation,
% so only entrainment/deposition and film/vapor momentum act), then the
% heated runs with the adiabatic-best closure sets.
ftPreSuspect = ["PARAM01_01" "PARAM01_02" "PARAM01_03" "PARAM01_04" "PARAM07_03"] + "_L";   % = csErrors excludeFTpre default
preRuns = runs(~ismember(names(runs), ftPreSuspect));
adRuns  = preRuns(alldata.dataset.Power(preRuns) == 0);
htRuns  = preRuns(alldata.dataset.Power(preRuns) > 0);
preOpts = [runOpts, {'mode', "full"}];
ftTieAd = ftU / sqrt(numel(adRuns)) * 1e6;   % [um] ranking tie on the adiabatic runs
ftTiePre= ftU / sqrt(numel(preRuns)) * 1e6;  % [um] ranking tie on all pre-obstruction runs

%% Stage 1a - screen upstream closures on ADIABATIC pre-obstruction film
% Every available option of each mixture and three-field closure, one at a
% time from the baseline (Obstruction.m) closure set. OKAWAGEN is left
% out (needs user coefficients). VAPORFRIC = CONSTANT works again since the
% Dec 2026 fix but is not in the level list (see README).
s1 = struct();
s1.ENTRAINMENT  = csLevels('ENTRAINMENT',  ["GOVAN" "OKAWA2003" "OKAWA2004" "OKAWA2004MOD" "OKAWACT" "OKAWAMFVAL" "OKAWARD"]);   % the baseline level is dropped by csOAT
s1.DEPOSITION   = csLevels('DEPOSITION',   "GOVAN");
s1.THINFILMFRIC = csLevels('THINFILMFRIC', ["LAMINAR" "TURBULENT" "TRANSITION"]);
s1.MOMENTFILM   = csLevels('MOMENTFILM',   ["EQUILIBRIUMS" "EQUILIBRIUM" "FULL"]);
s1.VAPORFRIC    = csLevels('VAPORFRIC',    ["WALLIS" "SMOOTH"]);
s1.TPFM         = csLevels('TPFM',         ["SLIP" "EPRI"]);
s1.VOID         = csLevels('VOID',         ["HOMOGENEOUS" "BESTION" "EPRI"]);
s1.MOMENTDROP   = csLevels('MOMENTDROP',   ["ALGEBRAIC" "EQUILIBRIUM" "EQUILIBRIUMS" "FULL"]);
s1.OAFTRANSITION= csLevels('OAFTRANSITION', {[0.1 0], [0.1 -0.3]});
if SMOKE, s1 = firstLevels(s1); end

cfg1a = csOAT(base, s1);
R1a = csRun(cfg1a, adRuns, alldata, preOpts{:});
E1a = csErrors(R1a, cfg1a, adRuns, alldata, scoreOpts{:});
[F1, L1] = csScreen(E1a, cfg1a, "FTpre", "FTpre_rmse_um", ftScreen);
csPlotScreen(F1, "FTpre", ftScreen);
% Note: TPFM = SLIP equals HOMOGENEOUS while VOID gives homogeneous void
% (SLIP = 1). One-at-a-time screening cannot see that interaction; add
% TPFM to "include" below if VOID turns out influential anywhere.

% Diagnostic bound, not a candidate: all liquid in the film. If even this
% is too thin on a run, no entrainment/deposition choice can fix that run
% and the film velocity (wall/interfacial shear, film friction) is wrong.
% The OAF split must also be overridden, otherwise the onset-of-annular-flow
% entrained fraction (~0.5) stays frozen in the drops with E/D = NONE.
chB = struct('ENTRAINMENT', "NONE", 'DEPOSITION', "NONE", 'OAFENTRAINED', "RATIO", 'OAFDROPRATIO', 1e-6);
noEnt = csConfig(csApplyLevel(base.opts, chB), chB, "bound: all liquid in film");
Rb = csRun([base noEnt], adRuns, alldata, preOpts{:});
Eb = csErrors(Rb, [base noEnt], adRuns, alldata, scoreOpts{:});
disp(csRunTable(Eb, 1)); disp(csRunTable(Eb, 2));
checkpoint(outDir, "stage1a", who);

%% Stage 1b - factorial on influential closures, rank on ADIABATIC film
f1 = csStageFactors(F1, s1, base.opts, include=strings(1,0), maxConfigs=400);
% Unattended guard: if the factorial is very large, drop the least
% influential factors (they stay at the baseline level) until it fits.
maxCfg1 = 1500;
while prod(cellfun(@numel, f1)) > maxCfg1 && numel(f1) > 1
    infl = F1(F1.influential, :);
    [~, j] = min(infl.maxEffect);
    fprintf("Stage 1b: dropping %s (effect %.2f um) to keep the factorial below %d.\n", infl.factor(j), 1e6*infl.maxEffect(j), maxCfg1);
    F1.influential(F1.factor == infl.factor(j)) = false;
    f1 = csStageFactors(F1, s1, base.opts, include=strings(1,0), maxConfigs=maxCfg1);
end
cfg1 = csExpand(base, f1);
R1ad = csRun(cfg1, adRuns, alldata, preOpts{:});
E1ad = csErrors(R1ad, cfg1, adRuns, alldata, scoreOpts{:});
[T1ad, beam1ad] = csRank(E1ad, "FTpre_rmse_um", K=K, tieTol=ftTieAd, tieBreak="FTpre_withinU");
csPlotRanking(T1ad, "FTpre_rmse_um", 25);
csCrossValidate(E1ad, "FTpre_rmse_um");
% Film thickness alone does not fix the film flow: compare the entrained
% fraction and the bias of the beam members (and the bound above).
disp(T1ad(T1ad.inBeam, ["rank" "FTpre_rmse_um" "FTpre_bias_um" "Epre_mean" "label"]));
checkpoint(outDir, "stage1b", who);

%% Stage 1c - heated pre-obstruction film, adiabatic-qualified closure sets
% Only closure sets within 2 ties of the adiabatic best are run on the
% heated runs. They are ranked on all pre-obstruction runs, subject to not
% degrading the adiabatic score.
okAd = T1ad.cfg(T1ad.eligible & T1ad.FTpre_rmse_um <= T1ad.FTpre_rmse_um(1) + 2*ftTieAd);
cfg1c = cfg1(okAd);
R1 = csRun(cfg1c, preRuns, alldata, preOpts{:});          % adiabatic runs come from the cache
E1 = csErrors(R1, cfg1c, preRuns, alldata, scoreOpts{:});
[T1, beam1] = csRank(E1, "FTpre_rmse_um", K=K, tieTol=ftTiePre, tieBreak="FTpre_withinU");
csPlotRanking(T1, "FTpre_rmse_um", 25);
csCrossValidate(E1, "FTpre_rmse_um");
disp(T1(T1.inBeam, ["rank" "FTpre_rmse_um" "FTpre_bias_um" "FTpre_rmsLogAd" "FTpre_rmsLogHt" "Epre_mean" "label"]));
% If the heated runs stay biased low for every adiabatic-qualified set,
% the gap is heating-specific (evaporation partition, heat distribution
% over the walls, wall-to-wall film communication), not a closure choice.
cfg1 = cfg1c;                                             % stage 2 builds on these
checkpoint(outDir, "stage1c", who);

%% Stage 2a - screen obstruction split / wake width closures on post-obstruction FT
best1 = cfg1(beam1(1));
s2 = struct();
s2.OBSWSPLIT  = csBundle(csLevels('OBSWSPLIT', "COEFFICIENT"), csLevels('OBSWSPLITCOEF', 0.53));
s2.VELPROFILE = csLevels('VELPROFILE', ["LINEAR" "UNIFORM"]);
s2.BASEYPLUS  = csLevels('BASEYPLUS',  [3 8 12]);
s2.WAKEWIDTH  = csLevels('WAKEWIDTH',  "OBSWIDTH");
s2.VAPORFRIC  = csLevels('VAPORFRIC',  ["WALLIS" "SMOOTH"]);          % re-opened: LARGEOBS uses vapor shear
s2.VOID       = csLevels('VOID',       ["HOMOGENEOUS" "BESTION" "EPRI"]);   % re-opened: vapor velocity
if SMOKE, s2 = firstLevels(s2); end

cfg2a = csOAT(best1, s2);
R2a = csRun(cfg2a, runs, alldata, runOpts{:}, 'mode', "full");
E2a = csErrors(R2a, cfg2a, runs, alldata, scoreOpts{:});
[F2, L2] = csScreen(E2a, cfg2a, "FTpost", "FTpost_rmse_um", ftScreen);
csPlotScreen(F2, "FTpost", ftScreen);
checkpoint(outDir, "stage2a", who);

%% Stage 2b - split grid on the best stage-1 closure sets, rank on FTpost
% The split is one conditional factor: COEFFICIENT at its default 0.53, or
% BASEFILM with each velocity profile over a BASEYPLUS grid (the one
% coefficient tuned here, since the base film thickness in wall units is
% not known). Run on the top nParent2 stage-1 sets only; the full solve
% costs ~8 s per case, so every parent adds ~2 h on 60 runs.
nParent2  = 3;
yplusGrid = [2 3 4 5 6 8 10 12 15 20];
split = csUnion( ...
    csBundle(csLevels('OBSWSPLIT', "COEFFICIENT"), csLevels('OBSWSPLITCOEF', 0.53)), ...
    csBundle(csLevels('OBSWSPLIT', "BASEFILM"), csLevels('VELPROFILE', ["NUSSELT" "LINEAR" "UNIFORM"]), ...
             csLevels('BASEYPLUS', yplusGrid)));
if SMOKE, split = split([1 end]); end
parents2 = beam1(1:min(nParent2, numel(beam1)));
cfg2b = csExpand(cfg1(parents2), {split});
R2b = csRun(cfg2b, runs, alldata, runOpts{:}, 'mode', "full");
E2b = csErrors(R2b, cfg2b, runs, alldata, scoreOpts{:});
[T2b, beam2b] = csRank(E2b, "FTpost_rmse_um", K=K, tieTol=ftTie, tieBreak="FTpost_withinU");
csPlotRanking(T2b, "FTpost_rmse_um", 25);
disp(T2b(T2b.inBeam, ["rank" "FTpost_rmse_um" "FTpost_bias_um" "massSplit_mean" "wakeWLratio_mean" "wakeWLratio_max" "label"]));
% BASEYPLUS: is there a clear optimum, a flat valley, or an edge minimum?
fromBest1 = find([cfg2b.parentKey] == best1.key);
csProfile(E2b, cfg2b, "BASEYPLUS", "FTpost_rmse_um", fromBest1);
checkpoint(outDir, "stage2b", who);

%% Stage 2c - influential non-split factors around the best split choices
% WAKEWIDTH and the re-opened VAPORFRIC/VOID (if influential in 2a) are
% varied around the stage-2b beam. VAPORFRIC/VOID also change the upstream
% film, so the upstream score is constrained.
f2 = csStageFactors(F2, s2, best1.opts, exclude=["OBSWSPLIT" "VELPROFILE" "BASEYPLUS"], maxConfigs=400);
if isempty(f2)
    cfg2 = cfg2b; E2 = E2b;
else
    cfg2c = csExpand(cfg2b(beam2b), f2);
    cfg2  = reshape([reshape(cfg2b(beam2b), 1, []), reshape(cfg2c, 1, [])], 1, []);                       % keep the 2b beam itself
    [~, iu] = unique([cfg2.key], 'stable'); cfg2 = cfg2(iu);
    R2 = csRun(cfg2, runs, alldata, runOpts{:}, 'mode', "full");
    E2 = csErrors(R2, cfg2, runs, alldata, scoreOpts{:});
end
% Upstream reference: best FTpre among the stage-2 sets (VAPORFRIC/VOID
% may have changed it), scored on all runs of this stage.
S2 = csScore(E2);
ftPreBest = min(S2.FTpre_rmse_um(S2.convFrac >= 0.95));
[T2, beam2] = csRank(E2, "FTpost_rmse_um", K=K, tieTol=ftTie, tieBreak="FTpost_withinU", ...
                     constraints={"FTpre_rmse_um", ftPreBest + 2*ftTie});
csPlotRanking(T2, "FTpost_rmse_um", 25);
csCrossValidate(E2, "FTpost_rmse_um");
disp(T2(T2.inBeam, ["rank" "FTpost_rmse_um" "FTpost_bias_um" "massSplit_mean" "wakeWLratio_mean" "wakeWLratio_max" "label"]));
checkpoint(outDir, "stage2", who);

%% Stage 3a - screen dryout closures on dryout onset location
best2 = cfg2(beam2(1));
s3 = struct();
s3.DRYWAKEWIDTH  = csLevels('DRYWAKEWIDTH', ["EMPIRICAL" "TWOTRACK"]);   % TWOTRACK at its default WLDRY
s3.FILMCROSSFLOW = csLevels('FILMCROSSFLOW', "FTPOTENTIAL");   % placeholder C = 0.5, effectively NONE (see README)
if SMOKE, s3 = firstLevels(s3); end

cfg3a = csOAT(best2, s3);
R3a = csRun(cfg3a, runs, alldata, runOpts{:}, 'mode', "full");
E3a = csErrors(R3a, cfg3a, runs, alldata, scoreOpts{:});
[F3, L3] = csScreen(E3a, cfg3a, "zDry", "DO_mae_mm", zTol);
csPlotScreen(F3, "zDry", zTol);

%% Stage 3b - factorial around every stage-2 beam member, rank on dryout location
% EMPIRICAL dryout depends only on the initial wake film flow, wake width
% and heat flux, so FILMCROSSFLOW can only matter with TWOTRACK. A
% conditional factor avoids redundant EMPIRICAL runs.
dry = csUnion( ...
    csLevels('DRYWAKEWIDTH', "EMPIRICAL"), ...
    csBundle(csLevels('DRYWAKEWIDTH', "TWOTRACK"), csLevels('FILMCROSSFLOW', ["NONE" "FTPOTENTIAL"])));
if SMOKE, dry = dry([1 end]); end
cfg3 = csExpand(cfg2(beam2), {dry});
R3 = csRun(cfg3, runs, alldata, runOpts{:}, 'mode', "full");
E3 = csErrors(R3, cfg3, runs, alldata, scoreOpts{:});
ftPostBest = T2.FTpost_rmse_um(1);
[T3, beam3] = csRank(E3, "DO_mae_mm", K=K, tieTol=zTol*1e3/2, tieBreak="DO_hit", ...
                     constraints={"FTpre_rmse_um", ftPreBest + 2*ftTie; "FTpost_rmse_um", ftPostBest + 2*ftTie});
csPlotRanking(T3, "DO_mae_mm", 25);
[CV3, cv3] = csCrossValidate(E3, "DO_mae_mm");
disp(T3(T3.inBeam, ["rank" "DO_mae_mm" "DO_hit" "DO_classAcc" "DO_missed" "DO_false" "FTpre_rmse_um" "FTpost_rmse_um"]));
checkpoint(outDir, "stage3", who);

%% Stage 4 - validation on finalists: dry wake width and wall temperature
cfg4 = cfg3(beam3);
R4 = csRun(cfg4, runs, alldata, runOpts{:}, 'mode', "fullHT");
E4 = csErrors(R4, cfg4, runs, alldata, scoreOpts{:});
T4 = csRank(E4, "DO_mae_mm", K=numel(cfg4), minConvFrac=0);
disp(T4(:, ["rank" "DO_mae_mm" "DO_hit" "FTpre_rmse_um" "FTpost_rmse_um" "DWW_rmse_mm" "TW_rmse_C"]));
% Same finalists with every dry wake width scored (no image-review
% exclusions from the previous dataset; filterDWW only affects DWW).
E4all = csErrors(R4, cfg4, runs, alldata, scoreOpts{:}, 'filterDWW', false);
T4all = csRank(E4all, "DO_mae_mm", K=numel(cfg4), minConvFrac=0);
disp(T4all(:, ["rank" "DO_mae_mm" "DO_hit" "FTpre_rmse_um" "FTpost_rmse_um" "DWW_rmse_mm" "TW_rmse_C"]));
% BASEYPLUS also sets the wet-wall HTC, so TW_rmse_C is affected by the
% value chosen in stage 2.

% Full chain of changes for the winner, relative to the baseline
winner = cfg4(T4.cfg(1));
disp(winner.changes);
perRun = csRunTable(E4, T4.cfg(1));
disp(perRun);
checkpoint(outDir, "stage4", who);

%% Winner with the existing Obstruction plots
[dataBest, failedBest] = csRebuild(winner, runs, alldata);
dataBest.plotPreObsThickness('Obstruction');
dataBest.plotPostObsThickness('Obstruction');
dataBest.plotDryoutLocation('Obstruction');
dataBest.plotDryWakeWidthParity('Obstruction');
dataBest.plotWallTempParity('Obstruction');
checkpoint(outDir, "winner", who);

%% Local functions
function s = firstLevels(s)
% SMOKE mode: keep one level per factor.
f = fieldnames(s);
for k = 1:numel(f)
    s.(f{k}) = s.(f{k})(1);
end
end

function checkpoint(outDir, name, vars) %#ok<INUSD>
% Save scores, rankings and configurations of the caller (not the raw
% records, which are in the cache) and export open figures.
keep = vars(~startsWith(vars, "R") & ~ismember(vars, ["alldata" "dataBest"]));
evalin('caller', sprintf('save(''%s'', %s);', fullfile(outDir, name + ".mat"), ...
    strjoin("'" + string(keep) + "'", ", ")));
figs = findall(groot, 'Type', 'figure');
used = strings(0, 1);
for k = 1:numel(figs)
    fn = matlab.lang.makeValidName(string(figs(k).Name));
    if fn == "x", fn = "fig" + k; end
    if any(used == fn), fn = fn + "_" + k; end                   % figures with the same name
    used(end+1) = fn; %#ok<AGROW>
    try
        exportgraphics(figs(k), fullfile(outDir, name + "_" + fn + ".png"), 'Resolution', 150);
    catch
    end
    if isvalid(figs(k)), close(figs(k)); end                     % a figure may already be gone
end
fprintf('[%s] checkpoint %s saved\n', string(datetime("now", "Format", "HH:mm")), name);
end
