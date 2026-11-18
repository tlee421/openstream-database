function csPlotRanking(T, metric, topN)
%CSPLOTRANKING Horizontal bars of the best configurations on one metric.
%   csPlotRanking(T, "FTpre_rmsLog", 20) with T from csRank.
%   Only eligible configurations are shown, best at the top. Beam members
%   are marked with an asterisk in the label. The dashed line is the best value.

if nargin < 3, topN = 20; end
T = T(T.eligible, :);
T = T(1:min(topN, height(T)), :);
lab = T.label;
lab(T.inBeam) = "* " + lab(T.inBeam);
v = T.(metric);

figure('Name', "Ranking: " + metric, 'Color', 'w');
barh(flipud(v), 0.6, 'FaceColor', [0.16 0.44 0.70], 'EdgeColor', 'none');
hold on
xline(v(1), '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.2);
hold off
yticks(1:height(T));
yticklabels(flipud(lab));
set(gca, 'TickLabelInterpreter', 'none', 'FontSize', 9, 'Box', 'off', ...
         'XGrid', 'on', 'GridColor', [0.85 0.85 0.85], 'GridAlpha', 1);
xlabel(metric, 'Interpreter', 'none');
title(sprintf('Top %d of eligible configurations (* = carried forward)', height(T)), ...
      'FontWeight', 'normal');
end
