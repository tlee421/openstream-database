function T = plotDryWakeWidthParity(data, solver, range, opts)
%PLOTDRYWAKEWIDTHPARITY Parity plot of simulated vs measured dry wake width.
%   Same plot as plotWakeWidthParity in HTModelEvalFull.m, but using the
%   openstream-database simulation results: the dry wake width from
%   ObstructionSolver.DRYWAKEW is interpolated to each thermocouple
%   location and compared with the hand-measured dry wake widths
%   (entryData.DryWakeWidth). Points are colored by thermocouple.
%
%   data.plotDryWakeWidthParity(solver)
%   data.plotDryWakeWidthParity(solver, range)
%   data.plotDryWakeWidthParity(solver, [], FilterOutliers=false)
%   T = data.plotDryWakeWidthParity(...) also returns a per-TC table.
%
%   FilterOutliers removes the runs/TCs excluded after image review of the
%   dry wakes (default true). Points with a measured width of zero are
%   always kept. The optional range input selects a subset of the data.

arguments
    data
    solver
    range = []
    opts.FilterOutliers (1,1) logical = true
end

if ~isempty(range)
    data = data(range);
end

T = tcParityData(data, "wakewidth", opts.FilterOutliers);

valid = ~isnan(T.Measured) & ~isnan(T.Predicted);
meas_all = T.Measured(valid);
calc_all = T.Predicted(valid);
tc_labels = T.TC(valid);
if isempty(meas_all)
    warning('No valid measured/simulated dry wake width pairs found to plot.');
    return
end

figure('Name', 'Wake Width Parity Analysis', 'Color', 'w', 'Position', [300, 300, 650, 550]);
hold on;

% Axes start at zero so runs with no dry wake (width 0) stay visible
lims = [0, max([meas_all; calc_all]) * 1.1];
if lims(2) == 0; lims = [0, 0.02]; end

h_parity = plot(lims, lims, 'k--', 'LineWidth', 1.5);

colors    = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.93 0.69 0.13; 0.49 0.18 0.56; 0.47 0.67 0.19];
h_scatter = gscatter(meas_all, calc_all, tc_labels, colors, 'o', 6, 'on');
for i = 1:numel(h_scatter)
    h_scatter(i).MarkerFaceColor = h_scatter(i).Color;
end

xlabel('Measured Dry Wake Width, $W_{\mathrm{meas}}$ (m)', 'Interpreter', 'latex', 'FontSize', 12);
ylabel('Simulated Dry Wake Width, $W_{\mathrm{calc}}$ (m)', 'Interpreter', 'latex', 'FontSize', 12);
title('\textbf{Parity Plot: Dry Wake Width}', 'Interpreter', 'latex', 'FontSize', 13);
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 11);

tcPresent = unique(tc_labels);
legendLabels = [{'1:1 Agreement ($y=x$)'}, arrayfun(@(t) sprintf('TC %d', t), tcPresent.', 'UniformOutput', false)];
legend([h_parity, h_scatter'], legendLabels, 'Location', 'northwest', 'Interpreter', 'latex', 'FontSize', 9);

grid on; axis equal; xlim(lims); ylim(lims);

if nargout == 0
    clear T
end
end
