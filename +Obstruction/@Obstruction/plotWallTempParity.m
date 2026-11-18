function T = plotWallTempParity(data, solver, range, opts)
%PLOTWALLTEMPPARITY Parity plot of simulated vs measured centerline wall temperature.
%   Same plot as plotParity in HTModelEvalFull.m, but using the
%   openstream-database simulation results: the centerline wall temperature
%   from ObstructionSolver.solveWallHT (htSolution.centerTemp, run by
%   runCase) is interpolated to each thermocouple location and compared
%   with the measured TC temperatures (entryData.Temps). Points are
%   colored by thermocouple.
%
%   data.plotWallTempParity(solver)
%   data.plotWallTempParity(solver, range)
%   data.plotWallTempParity(solver, [], FilterOutliers=true)
%   T = data.plotWallTempParity(...) also returns a per-TC table.
%
%   FilterOutliers removes the runs/TCs excluded after image review of the
%   dry wakes (default false; the TC temperatures do not depend on the
%   wake images). The optional range input selects a subset of the data.

arguments
    data
    solver
    range = []
    opts.FilterOutliers (1,1) logical = false
end

if ~isempty(range)
    data = data(range);
end

T = tcParityData(data, "temperature", opts.FilterOutliers);

% Omit NaNs resulting from outlier filtering or missing predictions
valid = ~isnan(T.Measured) & ~isnan(T.Predicted);
T_meas = T.Measured(valid);
T_calc = T.Predicted(valid);
TC_labels = T.TC(valid);
if isempty(T_meas)
    warning('No valid measured/simulated wall temperature pairs found to plot.');
    return
end

figure('Name', 'Wall Temperature Parity Analysis', 'Color', 'w', 'Position', [100, 100, 650, 550]);
hold on;

lims = [min([T_meas; T_calc]) - 2, max([T_meas; T_calc]) + 2];
h_parity = plot(lims, lims, 'k--', 'LineWidth', 1.5);

colors = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.93 0.69 0.13; 0.49 0.18 0.56; 0.47 0.67 0.19];
h_scatter = gscatter(T_meas, T_calc, TC_labels, colors, 'o', 6, 'on');

for i = 1:numel(h_scatter)
    h_scatter(i).MarkerFaceColor = h_scatter(i).Color;
end

xlabel('Measured Temperature ($^{\circ}\mathrm{C}$)', 'Interpreter', 'latex', 'FontSize', 12);
ylabel('Calculated Temperature ($^{\circ}\mathrm{C}$)', 'Interpreter', 'latex', 'FontSize', 12);
set(gca, 'TickLabelInterpreter', 'latex', 'FontSize', 11);

tcPresent = unique(TC_labels);
legendLabels = [{'1:1 Agreement ($y=x$)'}, arrayfun(@(t) sprintf('TC %d', t), tcPresent.', 'UniformOutput', false)];
legend([h_parity, h_scatter'], legendLabels, 'Location', 'southeast', 'Interpreter', 'latex', 'FontSize', 9);
grid on; axis equal; xlim(lims); ylim(lims);

% Error statistics
err = T_calc - T_meas;
fprintf('\nWall temperature parity (%d TC points): RMSE %.2f C | MAE %.2f C | MBE %.2f C\n\n', ...
        numel(err), sqrt(mean(err.^2)), mean(abs(err)), mean(err));

if nargout == 0
    clear T
end
end
