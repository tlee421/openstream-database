function [CV, summary] = csCrossValidate(E, primary, cIdx, mask, minConvFrac)
%CSCROSSVALIDATE Leave-one-group-out check of a selection step.
%   [CV, summary] = csCrossValidate(E, "DO_mae_mm")
%   [CV, summary] = csCrossValidate(E, "DO_mae_mm", cIdx, mask)
%
%   Groups are the test conditions (PARAMxx: one mass flux and inlet
%   quality, four heat fluxes). For each group, the configuration with the
%   best primary metric on the other groups is selected and then scored on
%   the held-out group. No new simulations are needed; everything comes
%   from E.
%
%   Read the result as follows:
%     - cvMetric close to inSample: the selection generalizes across
%       conditions.
%     - cvMetric much worse: the winner is tuned to particular conditions.
%       Prefer a simpler or more physically based option, or fewer free
%       coefficients.
%     - selection frequency: a stable winner is picked for most folds.
%
%   cIdx         candidate configurations (default: all)
%   mask         runs to use (default: all)
%   minConvFrac  candidates must converge on this fraction of the
%                training runs (0.95)

[nC, nR] = size(E.ok);
if nargin < 3 || isempty(cIdx), cIdx = 1:nC; end
if nargin < 4 || isempty(mask), mask = true(1, nR); end
if nargin < 5 || isempty(minConvFrac), minConvFrac = 0.95; end
hib = contains(primary, ["_hit" "_classAcc" "_within"]);

groups = unique(E.group(mask), 'stable');
nG = numel(groups);
CV = table();
CV.group      = groups(:);
CV.selected   = zeros(nG, 1);
CV.label      = strings(nG, 1);
CV.trainScore = nan(nG, 1);
CV.testScore  = nan(nG, 1);
CV.bestTest   = nan(nG, 1);
for g = 1:nG
    test  = mask & E.group == groups(g);
    train = mask & ~test;
    St = csScore(E, train, cIdx);
    v = St.(primary);
    if hib, v = -v; end
    v(St.convFrac < minConvFrac | isnan(v)) = Inf;
    [~, i] = min(v);
    sel = cIdx(i);
    Sv = csScore(E, test, cIdx);
    CV.selected(g)   = sel;
    CV.label(g)      = E.labels(sel);
    CV.trainScore(g) = St.(primary)(i);
    CV.testScore(g)  = Sv.(primary)(i);
    tv = Sv.(primary);
    if hib, CV.bestTest(g) = max(tv); else, CV.bestTest(g) = min(tv); end
end

Sall = csScore(E, mask, cIdx);
v = Sall.(primary); if hib, v = -v; end
v(Sall.convFrac < minConvFrac | isnan(v)) = Inf;
[~, iBest] = min(v);

[u, ~, j] = unique(CV.selected);
freq = accumarray(j, 1);
[freq, o] = sort(freq, 'descend');
summary.inSampleBest   = cIdx(iBest);
summary.inSampleLabel  = E.labels(cIdx(iBest));
summary.inSample       = Sall.(primary)(iBest);
summary.cvMetric       = mean(CV.testScore, 'omitnan');
summary.selection      = table(u(o), E.labels(u(o)), freq, ...
                               'VariableNames', {'cfg', 'label', 'nFolds'});

fprintf('\nLeave-one-group-out on %s: in-sample best %.4g, cross-validated %.4g (%d folds)\n', ...
    primary, summary.inSample, summary.cvMetric, nG);
disp(summary.selection);
end
