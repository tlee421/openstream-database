function S = csScore(E, mask, cIdx, band)
%CSSCORE Aggregate per-run errors into one row of metrics per configuration.
%   S = csScore(E)                 all runs, all configurations
%   S = csScore(E, mask)           only runs where mask (1 x nRun) is true
%   S = csScore(E, mask, cIdx)     only configurations cIdx
%   S = csScore(E, mask, cIdx, band) band for the "within" metrics (0.25)
%
%   Only converged runs (E.ok) enter the error metrics. convFrac is
%   computed over the masked runs regardless of convergence.
%
%   Film thickness (X = FTpre or FTpost), absolute, with u = E.ftU:
%     X_rmse_um   RMS of (pred - meas) [um]      primary accuracy metric
%     X_bias_um   mean of (pred - meas) [um]     over (+) / under (-) prediction
%     X_nrmse     X_rmse / u                     ~1 means errors at the measurement uncertainty
%     X_withinU   fraction with |pred - meas| <= u
%   Film thickness, relative, from e = log(pred/meas):
%     X_rmsLog    sqrt(mean(e.^2))
%     X_bias      exp(mean(e)) - 1
%     X_mape      mean(|pred/meas - 1|)
%     X_within    fraction with |pred/meas - 1| <= band
%     X_rmsLogAd  X_rmsLog over unheated runs only
%     X_rmsLogHt  X_rmsLog over heated runs only
%   Dryout location (see csErrors):
%     DO_mae_mm   mean interval-censored error [mm]
%     DO_hit      fraction of measured-dry runs predicted inside the interval
%     DO_classAcc fraction where "dry at or before the last TC" agrees
%     DO_missed   measured dry, predicted wet up to the last TC (count)
%     DO_false    measured wet, predicted dry before the last TC (count)
%   Wake width and wall temperature:
%     DWW_rmse_mm, TW_rmse_C   pooled over all TC points
%   Diagnostics (over converged runs):
%     Epre_mean, massSplit_mean, massSplit_max,
%     wakeWLratio_mean, wakeWLratio_max  (WL_wake/WL_free at the first wake
%     node; above 1 means more film per unit width in the wake than in the
%     free stream)

[nC, nR] = size(E.ok);
if nargin < 2 || isempty(mask), mask = true(1, nR); end
if nargin < 3 || isempty(cIdx), cIdx = 1:nC; end
if nargin < 4 || isempty(band), band = 0.25; end
mask = logical(mask(:).');

n = numel(cIdx);
S = table();
S.cfg      = cIdx(:);
S.label    = E.labels(cIdx);
S.nRun     = repmat(nnz(mask), n, 1);
S.nOK      = sum(E.ok(cIdx, :) & mask, 2);
S.convFrac = S.nOK ./ max(S.nRun, 1);

ad = E.isAdiabatic;
u  = E.ftU;
for X = ["FTpre" "FTpost"]
    err  = E.(X + "_err")(cIdx, :);
    ab   = E.(X + "_abs")(cIdx, :);
    rat  = E.(X + "_pred")(cIdx, :) ./ E.(X + "_meas");
    use  = E.ok(cIdx, :) & mask & isfinite(err);
    S.(X + "_rmse_um")  = rowAgg(ab.^2, use, @(v) sqrt(mean(v))) * 1e6;
    S.(X + "_bias_um")  = rowAgg(ab, use, @mean) * 1e6;
    S.(X + "_nrmse")    = S.(X + "_rmse_um") / (u * 1e6);
    S.(X + "_withinU")  = rowAgg(abs(ab) <= u, use, @mean);
    S.(X + "_rmsLog")   = rowAgg(err.^2, use, @(v) sqrt(mean(v)));
    S.(X + "_bias")     = rowAgg(err, use, @(v) exp(mean(v)) - 1);
    S.(X + "_mape")     = rowAgg(abs(rat - 1), use, @mean);
    S.(X + "_within")   = rowAgg(abs(rat - 1) <= band, use, @mean);
    S.(X + "_rmsLogAd") = rowAgg(err.^2, use & ad,  @(v) sqrt(mean(v)));
    S.(X + "_rmsLogHt") = rowAgg(err.^2, use & ~ad, @(v) sqrt(mean(v)));
end

doErr = E.DO_err(cIdx, :);
use   = E.ok(cIdx, :) & mask & isfinite(doErr);
S.DO_mae_mm   = rowAgg(doErr * 1e3, use, @mean);
measDry       = repmat(E.measDry, n, 1);
S.DO_hit      = rowAgg(E.DO_hit(cIdx, :), use & measDry, @mean);
agree         = E.predDry(cIdx, :) == measDry;
S.DO_classAcc = rowAgg(agree, use, @mean);
S.DO_missed   = sum(use & measDry & ~E.predDry(cIdx, :), 2);
S.DO_false    = sum(use & ~measDry & E.predDry(cIdx, :), 2);

for X = ["DWW" "TW"]
    sse = E.(X + "_sse")(cIdx, :);
    cnt = E.(X + "_n")(cIdx, :);
    use = E.ok(cIdx, :) & mask & isfinite(sse);
    sse(~use) = 0; cnt(~use) = 0;
    v = sqrt(sum(sse, 2) ./ sum(cnt, 2));
    v(sum(cnt, 2) == 0) = NaN;
    if X == "DWW"
        S.DWW_rmse_mm = v * 1e3;
    else
        S.TW_rmse_C = v;
    end
end

use = E.ok(cIdx, :) & mask;
S.Epre_mean      = rowAgg(E.Epre(cIdx, :), use & isfinite(E.Epre(cIdx, :)), @mean);
S.massSplit_mean = rowAgg(E.massSplit(cIdx, :), use & isfinite(E.massSplit(cIdx, :)), @mean);
S.massSplit_max  = rowAgg(E.massSplit(cIdx, :), use & isfinite(E.massSplit(cIdx, :)), @max);
S.wakeWLratio_mean = rowAgg(E.wakeWLratio(cIdx, :), use & isfinite(E.wakeWLratio(cIdx, :)), @mean);
S.wakeWLratio_max  = rowAgg(E.wakeWLratio(cIdx, :), use & isfinite(E.wakeWLratio(cIdx, :)), @max);
S.key = E.keys(cIdx);
end

function v = rowAgg(X, use, fn)
v = nan(size(X, 1), 1);
X = double(X);
for i = 1:size(X, 1)
    u = use(i, :);
    if any(u)
        v(i) = fn(X(i, u));
    end
end
end
