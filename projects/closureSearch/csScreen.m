function [F, L] = csScreen(E, configs, observable, metric, tol)
%CSSCREEN Summarize a one-at-a-time screening (configs from csOAT).
%   [F, L] = csScreen(E, configs, "FTpre", "FTpre_rmse_um", 4.3e-6)
%
%   observable  quantity whose change measures a factor's influence:
%               "FTpre" | "FTpost"  -> |FT_level - FT_baseline| [m]
%               "zDry"              -> |zDry_level - zDry_baseline| [m]
%                                      (no dryout counts as the last wake node)
%   metric      score column from csScore reported for each level
%   tol         a factor is "influential" if its largest per-run effect
%               exceeds tol [m] (e.g. half the FT uncertainty, or 0.002 m)
%
%   F  one row per factor: largest effect over its levels, best level,
%      metric range, influential flag. Sorted by effect.
%   L  one row per level.
%
%   Effects are computed on runs where both the level and the baseline
%   converged. A factor that is inert for one observable can still matter
%   downstream (e.g. VAPORFRIC sets the vapor shear in the LARGEOBS wake
%   width). Carry inert factors forward as free factors, do not fix them.

arguments
    E struct
    configs struct
    observable (1,1) string {mustBeMember(observable, ["FTpre" "FTpost" "zDry"])}
    metric (1,1) string
    tol (1,1) double
end

factor = [configs.factor].';
b = find(factor == "baseline", 1);
if isempty(b)
    error('csScreen:noBaseline', 'configs must come from csOAT (needs a baseline entry).');
end

switch observable
    case "zDry"
        val = E.zPred;
        none = ~isfinite(val);
        val(none) = E.zEnd(none);
    otherwise
        val = E.(observable + "_pred");
end

nC = numel(configs);
S = csScore(E);
L = table();
L.cfg        = (1:nC).';
L.factor     = factor;
L.level      = [configs.level].';
L.maxEffect  = nan(nC, 1);
L.meanEffect = nan(nC, 1);
L.metric     = S.(metric);
L.dMetric    = S.(metric) - S.(metric)(b);
L.convFrac   = S.convFrac;
for c = 1:nC
    use = E.ok(c, :) & E.ok(b, :) & isfinite(val(c, :)) & isfinite(val(b, :));
    if ~any(use), continue; end
    d = abs(val(c, use) - val(b, use));
    L.maxEffect(c)  = max(d);
    L.meanEffect(c) = mean(d);
end

names = unique(factor(factor ~= "baseline"), 'stable');
F = table();
F.factor = names;
nF = numel(names);
F.nLevels     = zeros(nF, 1);
F.maxEffect   = nan(nF, 1);
F.meanEffect  = nan(nF, 1);
F.bestLevel   = strings(nF, 1);
F.bestMetric  = nan(nF, 1);
F.worstMetric = nan(nF, 1);
F.minConvFrac = nan(nF, 1);
for k = 1:nF
    rows = find(L.factor == names(k));
    F.nLevels(k)     = numel(rows);
    F.maxEffect(k)   = max(L.maxEffect(rows), [], 'omitnan');
    F.meanEffect(k)  = max(L.meanEffect(rows), [], 'omitnan');
    m = L.metric(rows);
    if contains(metric, ["_hit" "_classAcc" "_within"]), m = -m; end
    [~, i] = min(m);
    F.bestLevel(k)   = L.level(rows(i));
    F.bestMetric(k)  = L.metric(rows(i));
    F.worstMetric(k) = max(L.metric(rows), [], 'omitnan');
    F.minConvFrac(k) = min(L.convFrac(rows));
end
F.influential = F.maxEffect > tol;
F = sortrows(F, 'maxEffect', 'descend');

fprintf('\nScreening on %s (baseline %s = %.4g, tolerance %.3g)\n', ...
    observable, metric, S.(metric)(b), tol);
disp(F);
end
