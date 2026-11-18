function csPlotScreen(F, observable, tol)
%CSPLOTSCREEN Bar chart of the largest per-run effect of each screened factor.
%   csPlotScreen(F, "FTpre", 4.3e-6) with F from csScreen (tol in m).
%   The dashed line is the influence tolerance. Bars left of it are inert
%   for this observable.

F = sortrows(F, 'maxEffect', 'ascend');
eff = F.maxEffect;
if observable == "zDry"
    eff = eff * 1e3; tolPlot = tol * 1e3; unit = 'largest change in dryout onset [mm]';
else
    eff = eff * 1e6; tolPlot = tol * 1e6; unit = 'largest change in film thickness [\mum]';
end

figure('Name', "Screening: " + observable, 'Color', 'w');
barh(eff, 0.6, 'FaceColor', [0.16 0.44 0.70], 'EdgeColor', 'none');
hold on
xline(tolPlot, '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.2, ...
      'Label', 'tolerance', 'LabelVerticalAlignment', 'bottom');
hold off
yticks(1:height(F));
yticklabels(F.factor);
set(gca, 'TickLabelInterpreter', 'none', 'FontSize', 11, 'Box', 'off', ...
         'XGrid', 'on', 'GridColor', [0.85 0.85 0.85], 'GridAlpha', 1);
xlabel(unit);
title("One-at-a-time screening: " + observable, 'FontWeight', 'normal');
end
