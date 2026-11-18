function E = csErrors(R, configs, runIdx, alldata, sp)
%CSERRORS Per-run prediction errors for every configuration.
%   E = csErrors(R, configs, runIdx, alldata)
%   E = csErrors(..., postFTNode=3, dryoutSource="temperature")
%
%   R comes from csRun (nConfig x nRun). E holds nConfig x nRun matrices
%   (and 1 x nRun measured values) used by csScore, csRank, csScreen and
%   csCrossValidate.
%
%   Film thickness is compared at the measurement locations stored in the
%   dataset, PreObsFTZLocation and PostObsFTZLocation (signed distance from
%   the obstruction center), by linear interpolation of the predicted
%   profile: obstructed wall upstream, wake track downstream. This is the
%   same definition as plotPre/PostObsThickness. Runs without these fields
%   fall back to the end of the pre-obstruction segment and wake node
%   postFTNode.
%
%   Name-value options
%     ftUncertainty film thickness measurement uncertainty [m]       (8.6e-6)
%     postFTNode    fallback wake node when PostObsFTZLocation is absent (3)
%     dryoutSource  "temperature": DryoutZLower/DryoutZUpper (TC rise)
%                   "wake":        WakeDryoutZLower/WakeDryoutZUpper  ("temperature")
%     filterDWW     drop the image-review outliers used by
%                   plotDryWakeWidthParity (same lists)                (true)
%     excludeFTpre  runs whose upstream film thickness is not scored.
%                   Default: the runs left out of the Farrell2024
%                   pre-obstruction dataset (filtered by the experimenter,
%                   suspected measurement error). Other metrics still use
%                   these runs. Pass strings(1,0) to score all.
%
%   Film thickness errors:
%     X_abs = predicted - measured [m]
%     X_err = log(predicted / measured), so +0.1 is ~10 % high
%
%   Dryout-location error [m], interval censored:
%     measured dry in [zL, zU]:
%         predicted inside      -> 0
%         predicted outside     -> distance to the nearest bound
%         no predicted dryout   -> (last wake node z) - zU
%     no measured dryout up to the last TC (zLastTC):
%         none predicted, or predicted beyond zLastTC -> 0
%         predicted at zP <= zLastTC                  -> zLastTC - zP
%   Unheated runs are scored like any other run with no measured dryout.

arguments
    R struct
    configs struct
    runIdx (1,:) double
    alldata
    sp.ftUncertainty (1,1) double = 8.6e-6
    sp.postFTNode (1,1) double = 3
    sp.dryoutSource (1,1) string {mustBeMember(sp.dryoutSource, ["temperature" "wake"])} = "temperature"
    sp.filterDWW (1,1) logical = true
    sp.excludeFTpre (1,:) string = ["PARAM01_01" "PARAM01_02" "PARAM01_03" "PARAM01_04" "PARAM07_03"]
end

[nC, nR] = size(R);
T = alldata.dataset;

E.labels  = [configs.label].';
E.keys    = [configs.key].';
E.runIdx  = runIdx;
E.spec    = sp;

% ---- measured values
E.TestName   = strings(1, nR);
E.group      = strings(1, nR);
E.heatFlux   = nan(1, nR);
E.massFlux   = nan(1, nR);
E.quality    = nan(1, nR);
E.FTpre_meas = nan(1, nR);
E.FTpost_meas= nan(1, nR);
E.zL = nan(1, nR); E.zU = nan(1, nR); E.zLastTC = nan(1, nR);
E.zFTpre  = nan(1, nR);                                                    % measurement locations [m]
E.zFTpost = nan(1, nR);
E.ftU     = sp.ftUncertainty;
zTC = cell(1, nR); dwwMeas = cell(1, nR); twMeas = cell(1, nR);
for r = 1:nR
    i = runIdx(r);
    E.TestName(r)    = string(getv(T, i, 'TestName'));
    E.group(r)       = extractBefore(E.TestName(r) + "_", "_");
    E.heatFlux(r)    = num(getv(T, i, 'HeatFlux'));
    E.massFlux(r)    = num(getv(T, i, 'MassFlux'));
    E.quality(r)     = num(getv(T, i, 'InletQuality'));
    E.FTpre_meas(r)  = num(getv(T, i, 'PreObsFilmThickness'));
    if ismember(E.TestName(r), sp.excludeFTpre), E.FTpre_meas(r) = NaN; end
    E.FTpost_meas(r) = num(getv(T, i, 'PostObsFilmThickness'));
    if ismember('PreObsFTZLocation', T.Properties.VariableNames)
        E.zFTpre(r)  = num(getv(T, i, 'PreObsFTZLocation'));
    end
    if ismember('PostObsFTZLocation', T.Properties.VariableNames)
        E.zFTpost(r) = num(getv(T, i, 'PostObsFTZLocation'));
    end
    if sp.dryoutSource == "temperature"
        E.zL(r) = num(getv(T, i, 'DryoutZLower'));
        E.zU(r) = num(getv(T, i, 'DryoutZUpper'));
    else
        E.zL(r) = num(getv(T, i, 'WakeDryoutZLower'));
        E.zU(r) = num(getv(T, i, 'WakeDryoutZUpper'));
    end
    zTC{r}     = num(getv(T, i, 'MeasurementZLocation'));
    dwwMeas{r} = num(getv(T, i, 'DryWakeWidth'));
    twMeas{r}  = num(getv(T, i, 'Temps'));
    E.zLastTC(r) = max(zTC{r});
    if sp.filterDWW
        keep = dwwKeep(E.TestName(r), numel(zTC{r}));
        dwwMeas{r}(~keep) = NaN;
    end
end
E.isAdiabatic = E.heatFlux == 0;
E.measDry     = isfinite(E.zU);

% ---- predictions
E.status      = strings(nC, nR);
E.ok          = false(nC, nR);
E.FTpre_pred  = nan(nC, nR);
E.FTpost_pred = nan(nC, nR);
E.zPred       = nan(nC, nR);
E.zEnd        = nan(nC, nR);
E.massSplit   = nan(nC, nR);
E.wakeWLratio = nan(nC, nR);
E.Epre        = nan(nC, nR);
E.WLpre       = nan(nC, nR);
E.Upre        = nan(nC, nR);
E.wakeWidth   = nan(nC, nR);
E.DWW_sse     = nan(nC, nR); E.DWW_n = zeros(nC, nR);
E.TW_sse      = nan(nC, nR); E.TW_n  = zeros(nC, nR);
for c = 1:nC
    for r = 1:nR
        rec = R(c, r);
        E.status(c, r)    = rec.status;
        E.ok(c, r)        = rec.status == "ok";
        if isfinite(E.zFTpre(r)) && ~isempty(rec.zPre)
            E.FTpre_pred(c,r) = interp1(rec.zPre, rec.thickPre, E.zFTpre(r), 'linear', NaN);
        else
            E.FTpre_pred(c,r) = rec.FTpre;                                 % fallback: leading edge
        end
        E.Epre(c, r)      = rec.Epre;
        E.WLpre(c, r)     = rec.WLpre;
        E.Upre(c, r)      = rec.Upre;
        E.massSplit(c, r) = rec.massSplit;
        E.wakeWLratio(c, r) = rec.wakeWLratio;
        E.wakeWidth(c, r) = rec.wakeWidth;
        if isempty(rec.zWake), continue; end
        z = rec.zWake;
        if isfinite(E.zFTpost(r))
            E.FTpost_pred(c, r) = interp1(z, rec.thickWake, E.zFTpost(r), 'linear', NaN);
        else
            k = min(sp.postFTNode, numel(z));
            E.FTpost_pred(c, r) = rec.thickWake(k);
        end
        E.zPred(c, r) = rec.zDry;
        E.zEnd(c, r)  = z(end);
        if ~isempty(rec.dryW)
            p = interp1(z, rec.dryW, zTC{r}, 'linear', NaN);
            d = p - dwwMeas{r};
            v = isfinite(d);
            E.DWW_sse(c, r) = sum(d(v).^2);  E.DWW_n(c, r) = nnz(v);
        end
        if ~isempty(rec.Tcenter)
            p = interp1(z, rec.Tcenter, zTC{r}, 'linear', NaN);
            d = p - twMeas{r};
            v = isfinite(d);
            E.TW_sse(c, r) = sum(d(v).^2);  E.TW_n(c, r) = nnz(v);
        end
    end
end

% ---- errors
E.FTpre_err  = log(E.FTpre_pred  ./ E.FTpre_meas);
E.FTpost_err = log(E.FTpost_pred ./ E.FTpost_meas);
E.FTpre_abs  = E.FTpre_pred  - E.FTpre_meas;
E.FTpost_abs = E.FTpost_pred - E.FTpost_meas;

zP = E.zPred;
predDryInRange = isfinite(zP) & zP <= E.zLastTC;
E.predDry = predDryInRange;
E.DO_err  = nan(nC, nR);
E.DO_hit  = false(nC, nR);
for r = 1:nR
    if E.measDry(r)
        zEff = zP(:, r);
        none = ~isfinite(zEff);
        zEff(none) = E.zEnd(none, r);
        E.DO_err(:, r) = max(0, max(E.zL(r) - zEff, zEff - E.zU(r)));
        E.DO_hit(:, r) = ~none & zEff >= E.zL(r) & zEff <= E.zU(r);
    else
        e = zeros(nC, 1);
        e(predDryInRange(:, r)) = E.zLastTC(r) - zP(predDryInRange(:, r), r);
        E.DO_err(:, r) = e;
    end
end
E.DO_err(isnan(E.zEnd)) = NaN;                                             % no wake solution
end

% ------------------------------------------------------------------------
function v = getv(T, i, name)
v = T.(name)(i, :);
if iscell(v), v = v{1}; end
end

function x = num(v)
if isstring(v) || ischar(v) || iscell(v)
    x = str2double(string(v));
else
    x = double(v);
end
x = x(:).';
end

function keep = dwwKeep(name, nTC)
% Image-review exclusions, same lists as the private tcParityData.m.
fullExclude = ["PARAM_07_03" "PARAM_07_04" "PARAM_08_02" "PARAM_10_02" ...
               "PARAM_15_02" "PARAM_13_02" "PARAM_11_04" "PARAM_12_03" "PARAM_06_04"];
tcExclude = {'PARAM_05_04', 5; 'PARAM_03_03', 2; 'PARAM_09_02', [1 2]; 'PARAM_12_04', [1 2 3]};
norm = @(s) upper(erase(string(s), "_"));
keep = true(1, nTC);
if any(norm(fullExclude) == norm(name))
    keep(:) = false;
end
for k = 1:size(tcExclude, 1)
    if norm(tcExclude{k, 1}) == norm(name)
        idx = tcExclude{k, 2};
        keep(idx(idx <= nTC)) = false;
    end
end
end
