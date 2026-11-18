function plotPostObsThickness(data, solver, range)
%PLOTPOSTOBSTHICKNESS Predicted vs measured post-obstruction film thickness.
%   The prediction is the wake-track film thickness at the measurement
%   location given in the dataset (PostObsFTZLocation, signed distance
%   from the obstruction center), see private/filmThicknessAt.m.
%   The optional range input selects a subset of the data.

arguments
    data
    solver
    range = []
end

if ~isempty(range)
    data = data(range);
end

measuredThickness = arrayfun(@(x) x.entryData.PostObsFilmThickness, data);
[predictedThickness, predictedThicknessHH] = arrayfun(@(x) filmThicknessAt(x, "post"), data);

valid = isfinite(measuredThickness) & isfinite(predictedThickness);
if ~any(valid)
    warning('No valid measured/predicted film thickness pairs found to plot.');
    return
end

measuredThickness = measuredThickness(valid) .* 1e6;
predictedThickness = predictedThickness(valid) .* 1e6;
predictedThicknessHH = predictedThicknessHH(valid) .* 1e6;

figure('Name','Predicted vs Measured Film Thickness');
cla;
p1 = scatter(measuredThickness, predictedThickness, 50, ...
    'MarkerFaceColor', [0 0.4470 0.7410]);
hold on
p2 = scatter(measuredThickness, predictedThicknessHH, 50, ...
    'MarkerFaceColor', 'none');
grid on;
axis equal;

xlabel('Measured film thickness [\mum]');
ylabel('Predicted film thickness [\mum]');

links = max([measuredThickness(:); predictedThickness(:)]);
xmax = max(links * 1.1, 1);
xlim([0 xmax]);
ylim([0 xmax]);
hold on;
plot([0 xmax], [0 xmax], 'k--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
legend([p1, p2], {'Three Field Model', 'Henstock and Hanratty'})
hold off;
set(gca, 'FontSize', 14);

nPoints = numel(measuredThickness);
title(sprintf(' Post Obstruction Film Thickness (N=%d)', nPoints), 'FontSize', 16);

end
