function [T, beam, common] = csRank(E, primary, ro)
%CSRANK Rank configurations on one metric and pick the beam carried forward.
%   [T, beam] = csRank(E, "FTpre_rmsLog")
%   [T, beam, commonMask] = csRank(E, "DO_mae_mm", K=5, minConvFrac=0.95, ...
%                                  constraints={"FTpost_rmsLog", 0.35})
%
%   Steps
%     1. Configurations that converge on fewer than minConvFrac of the
%        runs are ineligible.
%     2. Common support: metrics are recomputed only over the runs that
%        every remaining configuration converged on, so no configuration
%        looks better by failing on the hard runs. convFrac is still
%        reported over all runs.
%     3. Constraints {metric, maxValue; ...} (or {metric, ">=", value})
%        make violating configurations ineligible.
%     4. Eligible configurations are sorted on primary, then tieBreak.
%     5. beam = indices into E (and configs) of the best K eligible
%        configurations, plus any others within tieTol of the best, up to
%        maxBeam. Configurations closer than tieTol are not
%        distinguishable at the measurement uncertainty you set, so they
%        are all carried forward.
%
%   Name-value options
%     K              beam size                                       (5)
%     tieTol         absolute tolerance on primary for ties          (0)
%     maxBeam        hard cap on beam size                           (3*K)
%     minConvFrac    minimum convergence fraction                    (0.95)
%     commonSupport  score on runs converged for all eligible        (true)
%     constraints    cell array, see above                           ({})
%     tieBreak       secondary metric                                ("")
%     higherIsBetter override sort direction of primary              (auto)
%     mask           1 x nRun logical; runs to score on              (all)
%     show           rows printed to the command window              (15)

arguments
    E struct
    primary (1,1) string
    ro.K (1,1) double = 5
    ro.tieTol (1,1) double = 0
    ro.maxBeam (1,1) double = NaN
    ro.minConvFrac (1,1) double = 0.95
    ro.commonSupport (1,1) logical = true
    ro.constraints cell = {}
    ro.tieBreak (1,1) string = ""
    ro.higherIsBetter = []
    ro.mask = []
    ro.show (1,1) double = 15
end

nR = size(E.ok, 2);
mask = ro.mask;
if isempty(mask), mask = true(1, nR); end
if isnan(ro.maxBeam), ro.maxBeam = 3 * ro.K; end
hib = ro.higherIsBetter;
if isempty(hib)
    hib = contains(primary, ["_hit" "_classAcc" "_within"]);
end

% 1. convergence
S0 = csScore(E, mask);
elig = S0.convFrac >= ro.minConvFrac;
if ~any(elig)
    warning('csRank:noneConverged', ...
        'No configuration reaches minConvFrac = %.2f; ranking all configurations.', ro.minConvFrac);
    elig(:) = true;
end

% 2. common support
common = mask;
if ro.commonSupport
    common = mask & all(E.ok(elig, :), 1);
    if nnz(common) < 0.5 * nnz(mask)
        warning('csRank:smallSupport', ...
            'Common support has only %d of %d runs. Consider raising minConvFrac.', nnz(common), nnz(mask));
    end
end
T = csScore(E, common);
T.convFrac = S0.convFrac;                                                  % report over all masked runs
T.nOK = S0.nOK;

% 3. constraints
for k = 1:size(ro.constraints, 1)
    row = ro.constraints(k, :);
    m = string(row{1});
    if numel(row) == 2
        ok = T.(m) <= row{2};
    else
        switch string(row{2})
            case "<=", ok = T.(m) <= row{3};
            case ">=", ok = T.(m) >= row{3};
            otherwise, error('csRank:badConstraint', 'Use "<=" or ">=".');
        end
    end
    elig = elig & ok;
end
T.eligible = elig;

% 4. sort
p = T.(primary);
if hib, p = -p; end
p(isnan(p)) = Inf;
keys = [double(~elig), p];
if ro.tieBreak ~= ""
    tb = T.(ro.tieBreak);
    if contains(ro.tieBreak, ["_hit" "_classAcc" "_within"]), tb = -tb; end
    tb(isnan(tb)) = Inf;
    keys = [keys, tb];
end
[~, order] = sortrows(keys);
T = T(order, :);
T.rank = (1:height(T)).';
T = movevars(T, ["rank" "eligible"], 'Before', 1);

% 5. beam
eligRows = find(T.eligible);
beamRows = eligRows(1:min(ro.K, numel(eligRows)));
if ro.tieTol > 0 && ~isempty(eligRows)
    best = T.(primary)(eligRows(1));
    ties = eligRows(abs(T.(primary)(eligRows) - best) <= ro.tieTol);
    beamRows = unique([beamRows; ties], 'stable');
end
beamRows = beamRows(1:min(ro.maxBeam, numel(beamRows)));
beam = T.cfg(beamRows).';
T.inBeam = ismember(T.cfg, beam);

if ro.show > 0
    fprintf('\nRanking on %s (%d configs, %d eligible, scored on %d common runs of %d)\n', ...
        primary, height(T), nnz(T.eligible), nnz(common), nnz(mask));
    cols = unique(["rank" "eligible" "inBeam" primary ro.tieBreak "convFrac" "label"], 'stable');
    cols = cols(cols ~= "");
    disp(T(1:min(ro.show, height(T)), cols));
end
end
