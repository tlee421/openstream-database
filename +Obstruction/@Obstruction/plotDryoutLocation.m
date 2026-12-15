function summary = plotDryoutLocation(data, solver, range)
%PLOTDRYOUTLOCATION Parity plot of predicted vs measured dryout onset location.
%   Compares where the obstruction solver predicts the wake first dries out
%   with where the wall thermocouples show dryout began.
%
%   Predicted onset: first axial node after the obstruction where the dry
%   wake width from ObstructionSolver.DRYWAKEW is non-zero, as an absolute
%   position from the channel inlet (the same reference as the thermocouple
%   locations, TempMeasZLocation). The axes start at the obstruction
%   center (ObstructionZLocation).
%
%   Measured onset: the interval [DryoutZLower, DryoutZUpper] from
%   Obstruction.data.detectDryout, i.e. between the last wet and the first
%   dry thermocouple. It is drawn as a horizontal bar with the marker at
%   the interval midpoint. A prediction "agrees" when it falls inside the
%   measured interval.
%
%   Every run is plotted. Runs with no predicted dryout are placed in a
%   "None" row at the top and runs with no measured dryout in a "None"
%   column at the right; stacked markers are labelled with their count.
%   The breakdown is also printed and returned in the summary table.
%
%   The optional range input selects a subset of the data.
%   summary = data.plotDryoutLocation(...) also returns a per-run table.

arguments
    data
    solver
    range = []
end

if ~isempty(range)
    data = data(range);
end

n = numel(data);
testName = strings(n, 1);
zLower = nan(n, 1);
zUpper = nan(n, 1);
zPred = nan(n, 1);
zLastTC = nan(n, 1);
zObs = nan(n, 1);
for k = 1:n
    e = data(k).entryData;
    testName(k) = string(e.TestName);
    zLower(k) = e.DryoutZLower;
    zUpper(k) = e.DryoutZUpper;
    zMeas = e.TempMeasZLocation;                                           % [m] absolute TC positions
    if any(strcmp(fieldnames(e), 'ObstructionZLocation'))
        zObs(k) = e.ObstructionZLocation;                                  % [m] obstruction center
    end
    zLastTC(k) = max(zMeas(:));
    zPred(k) = getPredictedDryoutLocation(data(k));
end

measuredDry = isfinite(zUpper);
predictedDry = isfinite(zPred);
both = measuredDry & predictedDry;
inInterval = both & zPred >= zLower & zPred <= zUpper;

% One-sided cases. A prediction beyond the last thermocouple with no
% measured dryout is consistent: dryout may occur past the last TC.
predOnlyInRange = ~measuredDry & predictedDry & zPred <= zLastTC;
predOnlyBeyond = ~measuredDry & predictedDry & zPred > zLastTC;
measOnly = measuredDry & ~predictedDry;
neither = ~measuredDry & ~predictedDry;

% ------------------------------------------------------------- figure
% Same layout as plotPre/PostObsThickness: measured on x, predicted on y [m].
% Every run is plotted. A run with measured dryout is drawn as a
% horizontal band spanning its measured interval, at the run's predicted
% value (no marker: the measurement is the band). Runs with no measured
% dryout have no band and are drawn as markers in a "None" column at the
% right. Runs with no predicted dryout sit in a "None" row at the top.
zMax = max([zUpper; zPred; zLastTC], [], 'omitnan');                       % largest real z on either axis
zMin = min([zObs; zLower; zPred], [], 'omitnan');                         % axes start at the obstruction
if isempty(zMin) || ~isfinite(zMin), zMin = 0; end
span = zMax - zMin;
zNone = zMax + 0.2 * span;                                                 % position of the "None" row/column
zSplit = zMax + 0.1 * span;                                                % dotted line separating "None"
axMax = zMax + 0.28 * span;

xPlot = (zLower + zUpper) / 2;
xPlot(~measuredDry) = zNone;
yPlot = zPred;
yPlot(~predictedDry) = zNone;
bandNeg = zeros(n, 1);
bandPos = zeros(n, 1);
bandNeg(measuredDry) = xPlot(measuredDry) - zLower(measuredDry);
bandPos(measuredDry) = zUpper(measuredDry) - xPlot(measuredDry);

figure('Name','Predicted vs Measured Dryout Location');
cla;
hold on
handles = gobjects(0);
labels = {};
if any(measuredDry)
    p2 = errorbar(xPlot(measuredDry), yPlot(measuredDry), [], [], ...
        bandNeg(measuredDry), bandPos(measuredDry), ...
        'LineStyle', 'none', 'Marker', 'none', 'LineWidth', 1.5, ...
        'Color', [0 0.4470 0.7410], 'CapSize', 8);
    addDataTips(p2, testName(measuredDry));
    handles(end+1) = p2;
    labels{end+1} = 'Two-Track Solver (measured interval)';
end
if any(~measuredDry)
    p1 = scatter(xPlot(~measuredDry), yPlot(~measuredDry), 50, ...
        'MarkerFaceColor', [0 0.4470 0.7410], 'MarkerEdgeColor', [0 0.4470 0.7410]);
    addDataTips(p1, testName(~measuredDry));
    handles(end+1) = p1;
    labels{end+1} = 'Two-Track Solver (no measured dryout)';
end
grid on;
axis equal;

xlabel('Measured dryout location z [m]');
ylabel('Predicted dryout location z [m]');

xlim([zMin axMax]);
ylim([zMin axMax]);
plot([zMin zSplit], [zMin zSplit], 'k--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
xline(zSplit, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1, 'HandleVisibility', 'off');
yline(zSplit, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1, 'HandleVisibility', 'off');

% Numeric ticks for real z values, plus a "None" tick on each axis
ax = gca;
steps = [0.005 0.01 0.02 0.025 0.05 0.1 0.2 0.5 1];
step = steps(find((zSplit - zMin) ./ steps <= 6, 1));                      % at most ~6 numeric ticks
ticks = ceil(zMin / step - 1e-9) * step : step : zSplit;
ticks = ticks(ticks < zSplit);
ax.XTick = [ticks zNone];
ax.YTick = [ticks zNone];
ax.XTickLabel = [string(ticks) "None"];
ax.YTickLabel = [string(ticks) "None"];

% Label stacked bands/markers with how many runs share the position.
% Bands are labelled inline at the middle of the band ("--x4--"): the
% label stays at the band's own height and away from the band ends, where
% neighbouring bands join. When two labelled bands over the same interval
% are too close vertically for their labels, the labels are staggered
% left/right of the band middle. Markers ("None" column) are labelled to
% their right, clear of the marker. A white background keeps labels
% readable over lines.
[pos, ~, grp] = unique(round([xPlot yPlot] * 1e6) / 1e6, 'rows');
counts = accumarray(grp, 1);
isBand = accumarray(grp, measuredDry, [], @any);
halfWidth = accumarray(grp, bandPos, [], @max);                            % [m] half-width of each band
labelStyle = {'FontSize', 9, 'BackgroundColor', 'w', 'Margin', 0.5};
minLabelGap = 0.03 * (axMax - zMin);                                               % [m] closer than this, labels collide

labelled = find(counts > 1);
bandLabels = labelled(isBand(labelled));
markerLabels = labelled(~isBand(labelled));

% Band labels: stagger within each interval (same band middle)
[~, order] = sortrows(pos(bandLabels, :), [1 2]);
bandLabels = bandLabels(order);
side = 0;                                                                  % 0 = middle, -1 = left, +1 = right
for k = 1:numel(bandLabels)
    g = bandLabels(k);
    if k > 1
        prev = bandLabels(k-1);
        sameInterval = abs(pos(g, 1) - pos(prev, 1)) < 1e-9;
        tooClose = sameInterval && (pos(g, 2) - pos(prev, 2)) < minLabelGap;
    else
        tooClose = false;
    end
    if tooClose
        if side == 0, side = -1; end                                       % move the previous label left...
        side = -side;                                                      % ...and alternate from there
        if k > 1 && isgraphics(lastLabel) && lastSide == 0
            lastLabel.Position(1) = pos(prev, 1) - halfWidth(prev)/2;
        end
    else
        side = 0;
    end
    x = pos(g, 1) + side * halfWidth(g)/2;
    lastLabel = text(x, pos(g, 2), sprintf('\\times%d', counts(g)), labelStyle{:}, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'Color', [0 0.4470 0.7410]);
    lastSide = side;
end

% Marker labels: to the right of the marker, clear of it
markerGap = 0.015 * (axMax - zMin);                                                % [m] gap between marker and label
for g = markerLabels.'
    text(pos(g, 1) + markerGap, pos(g, 2), sprintf('\\times%d', counts(g)), labelStyle{:}, ...
         'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
end

legend(handles, labels, 'Location', 'southeast')
hold off;
set(gca, 'FontSize', 14);

title(sprintf(' Dryout Location (N=%d)', n), 'FontSize', 16);

% ------------------------------------------------------------- summary
category = repmat("both", n, 1);
category(measOnly) = "measured only";
category(predOnlyInRange) = "predicted only";
category(predOnlyBeyond) = "predicted past last TC";
category(neither) = "neither";
summary = table(testName, zLower, zUpper, zPred, inInterval, category, ...
    'VariableNames', {'TestName', 'MeasuredZLower', 'MeasuredZUpper', ...
                      'PredictedZ', 'WithinInterval', 'Category'});

fprintf('\nDryout location (%d runs):\n', n);
fprintf('  Dryout measured and predicted:           %d (%d inside the measured interval)\n', ...
        nnz(both), nnz(inInterval));
fprintf('  Measured only (no predicted dryout):     %d\n', nnz(measOnly));
fprintf('  Predicted only (at or before last TC):   %d\n', nnz(predOnlyInRange));
fprintf('  Predicted past last TC, none measured:   %d\n', nnz(predOnlyBeyond));
fprintf('  No dryout in either:                     %d\n\n', nnz(neither));
if nargout == 0
    clear summary
end

end

function z = getPredictedDryoutLocation(dataItem)
%GETPREDICTEDDRYOUTLOCATION Absolute position [m] of the first post-obstruction
%   node with a non-zero dry wake width (NaN if the wake never dries).

z = NaN;
hasResults = (isobject(dataItem) && isprop(dataItem, 'results')) || (isstruct(dataItem) && isfield(dataItem, 'results'));
if ~hasResults || isempty(dataItem.results)
    return
end

obsSolver = dataItem.results;
try
    dryWakeWidth = obsSolver.DRYWAKEW;                                    % [m] dry wake width at each node behind obs
    Z = obsSolver.solutionSets(3).solver.Z;                                % [m] axial nodes behind obs
catch err
    warning('plotDryoutLocation:noPrediction', ...
            'Could not get predicted dryout for %s (treated as no dryout): %s', ...
            string(dataItem.entryData.TestName), err.message);
    return
end

idx = find(dryWakeWidth(:) > 0, 1, 'first');
if ~isempty(idx)
    z = Z(idx);                                                            % [m] absolute position
end

end

function addDataTips(p, names)
if isempty(names)
    return
end
p.DataTipTemplate.DataTipRows(1).Label = 'Measured [m]';
p.DataTipTemplate.DataTipRows(2).Label = 'Predicted [m]';
p.DataTipTemplate.DataTipRows(end+1) = dataTipTextRow('Run', names);
end
