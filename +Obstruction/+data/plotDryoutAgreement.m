function plotDryoutAgreement(sel)
%PLOTDRYOUTAGREEMENT Plot agreement between TC temperature rise and dry wake width.
%
%   Obstruction.data.plotDryoutAgreement()
%   Obstruction.data.plotDryoutAgreement(Size="L")   % large obstruction only
%
%   Edit the settings below and call it as above. (It is a function rather
%   than a script because MATLAB cannot run scripts inside a +package folder.)
%
%   Size   "all" (default), "L" (large, 2.5 mm, *_L runs) or "S" (small,
%          1.25 mm, *_S runs). Offsets still come from each group's own
%          unheated run; only the plotted runs are selected.
%
%   Uses the same offset correction and dry/wet classification as
%   detectDryout (it is called with WriteXml=false, so the XML is not
%   modified). Four figures are displayed (nothing is saved to disk):
%
%     Rise vs. wake         Temperature rise above the most upstream wet
%                           TC vs. dry wake width, for every TC that can be
%                           cross-checked (TC2..N with a wet TC upstream).
%     Run profiles          One panel per heated run: offset-corrected wall
%                           superheat (T - T_unheated) along z. Filled
%                           markers = wake width > 0 at that TC, hollow = no
%                           wake. The shaded band is the dryout onset interval.
%     Wetted-TC variation   Histogram of the rise at every wetted TC (no wake
%                           measured), against the dry threshold.
%     HTC vs. wake          Effective wall HTC, q / (T - T_sat), vs. dry wake
%                           width for every TC of every heated run. T is
%                           offset-corrected; T_sat is the run's saturation
%                           temperature plus the group bias (unheated-run
%                           wall temperature minus its saturation temperature).
%
arguments
    sel.Size (1,1) string {mustBeMember(sel.Size, ["all" "L" "S"])} = "all"
end

%% ---------------------------------------------------------------- settings
% Path to the test-matrix XML
xmlPath = fullfile(fileparts(fileparts(mfilename('fullpath'))), '+src', 'Obstruction.xml');

% Dry threshold passed to detectDryout [C]
opts.RiseThreshold = 0.5;

% Runs excluded after image review (underscores are ignored: 'PARAM07_03_L' = 'PARAM0703L').
% Made for the large-obstruction runs (_L) of the old dataset.
opts.FullExclude = {'PARAM07_03_L', 'PARAM07_04_L', 'PARAM08_02_L', 'PARAM10_02_L', ...
                    'PARAM15_02_L', 'PARAM13_02_L', 'PARAM11_04_L', 'PARAM12_03_L', ...
                    'PARAM06_04_L'};

% {run, [TC indices]} rows excluded after image review
opts.TCExclude = {'PARAM05_04_L', 5; ...
                  'PARAM03_03_L', 2; ...
                  'PARAM09_02_L', [1, 2]; ...
                  'PARAM12_04_L', [1, 2, 3]};

%% ------------------------------------------------------------------- run
results = Obstruction.data.detectDryout(xmlPath, RiseThreshold=opts.RiseThreshold, ...
    WriteXml=false, ReportPath="", Verbose=false);
results = addEffectiveHtc(results, xmlPath);
heated = results([results.Valid] & [results.HeatFlux] > 0);
if sel.Size ~= "all"
    heated = heated(endsWith([heated.TestName], "_" + sel.Size));
end
if isempty(heated)
    error('plotDryoutAgreement:noRuns', 'No heated runs with Size = "%s".', sel.Size);
end
for k = 1:numel(heated)
    heated(k).Excluded = excludedTCs(heated(k).TestName, numel(heated(k).Temps), opts);
end

c = colors();

figsBefore = findall(groot, 'Type', 'figure');
plotRiseVsWake(heated, opts, c);
plotRunProfiles(heated, c);
plotWetTcVariation(heated, opts, c);
plotHtcVsWake(heated, c);

% Label the new figures with the selected obstruction size
if sel.Size ~= "all"
    label = struct('L', 'large obstruction', 'S', 'small obstruction').(sel.Size);
    for fig = setdiff(findall(groot, 'Type', 'figure'), figsBefore).'
        fig.Name = sprintf('%s (%s)', fig.Name, label);
        axs = findall(fig, 'Type', 'axes');
        if isscalar(axs)
            axs.Title.String = sprintf('%s, %s', axs.Title.String, label);
        else
            tl = findall(fig, 'Type', 'tiledlayout');
            if ~isempty(tl), title(tl(1), label); end
        end
    end
end
end


%% ------------------------------------------------------------------ setup
function c = colors()
% MATLAB default color order: agree = first color (blue), disagree = second (orange)
order = lines(2);
c.agree     = order(1, :);
c.disagree  = order(2, :);
c.excluded  = [0.5 0.5 0.5];
c.band      = [0.5 0.5 0.5];
c.bandAlpha = 0.2;
end

function ex = excludedTCs(name, n, opts)
%EXCLUDEDTCS Logical mask of TCs excluded after image review.
key = @(s) erase(string(s), '_');
ex = false(1, n);
if any(key(opts.FullExclude) == key(name))
    ex(:) = true;
    return
end
for r = 1:size(opts.TCExclude, 1)
    if key(opts.TCExclude{r, 1}) == key(name)
        idx = opts.TCExclude{r, 2};
        ex(idx(idx <= n)) = true;
    end
end
end

function fig = newFigure(widthIn, heightIn, name)
fig = figure('Name', name, 'NumberTitle', 'off', 'Color', 'w', 'Units', 'inches', ...
             'Position', [0.5 0.5 widthIn heightIn]);
end

function styleAxes(ax)
% Standard MATLAB axes: full box, default ticks, fonts and colors
box(ax, 'on');
hold(ax, 'on');
end


%% ---------------------------------------------------- 1. rise vs. wake width
function plotRiseVsWake(heated, opts, c)
% Symmetric-log y axis: linear below 1 C, logarithmic above (1 C spans linScale decades)
linScale = 1.2;
sl = @(y) (abs(y) <= 1) .* y * linScale + ...
          (abs(y) > 1) .* sign(y) .* (linScale + log10(max(abs(y), 1)));

pts = struct('w', {}, 'r', {}, 'cls', {}, 'label', {});
for k = 1:numel(heated)
    h = heated(k);
    for i = find(~isnan(h.Rise))
        if h.Excluded(i)
            cls = "excluded";
        elseif h.Agree(i)
            cls = "agree";
        else
            cls = "disagree";
        end
        pts(end+1) = struct('w', h.WakeWidth(i) * 1e3, 'r', h.Rise(i), 'cls', cls, ...
            'label', sprintf('%s TC%d', strrep(h.TestName, 'PARAM', 'P'), i)); %#ok<AGROW>
    end
end
cls = [pts.cls];

fig = newFigure(7.5, 5.2, 'Rise vs. wake width');
ax = axes(fig, 'Position', [0.11 0.16 0.86 0.75]);
styleAxes(ax);

yline(ax, sl(opts.RiseThreshold), 'k--', sprintf('%g °C dry threshold', opts.RiseThreshold), ...
      'LabelHorizontalAlignment', 'right', 'HandleVisibility', 'off');

sel = cls == "excluded";
hEx = scatter(ax, [pts(sel).w], sl([pts(sel).r]), 42, c.excluded, 'x');
sel = cls == "agree";
hAg = scatter(ax, [pts(sel).w], sl([pts(sel).r]), 36, c.agree, 'filled');
sel = cls == "disagree";
hDi = scatter(ax, [pts(sel).w], sl([pts(sel).r]), 40, c.disagree, '^', 'filled');

ticks = [-0.5 0 0.5 1 2 5 10 20];
ax.YLim = sl([min([pts.r, -0.5]) - 0.1, max([pts.r, 1]) * 1.25]);
ax.YTick = sl(ticks);
ax.YTickLabel = string(ticks);
ax.XLim = [-0.4, max([pts.w, 1]) * 1.08];
xlabel(ax, 'Dry wake width at TC [mm]');
ylabel(ax, 'TC_{\itn} − TC_{1} [°C]');
title(ax, 'Temperature rise vs. measured dry wake width (TC2–TC5)');
legend(ax, [hAg hDi hEx], {sprintf('Agree (%d)', nnz(cls == "agree")), ...
       sprintf('Disagree (%d)', nnz(cls == "disagree")), ...
       sprintf('Excluded after image review (%d)', nnz(cls == "excluded"))}, ...
       'Location', 'northwest');
annotation(fig, 'textbox', [ax.Position(1) 0 ax.Position(3) 0.04], 'String', ...
    'TC_{1} and TCs with no wet TC_{1} have no rise to compare and are not shown. Symmetric-log y axis (linear below 1 °C).', ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end


%% ------------------------------------------------------ 2. per-run profiles
function plotRunProfiles(heated, c)
minYSpan = 4;   % minimum y-range per panel [C] so wet-wall noise reads as flat
groups = unique([heated.Group]);
ncols = max(arrayfun(@(g) nnz([heated.Group] == g), groups));

fig = newFigure(3.0 * ncols, 1.9 * numel(groups) + 0.8, 'Run profiles');
tl = tiledlayout(fig, numel(groups), ncols, 'TileSpacing', 'compact', 'Padding', 'compact');

for row = 1:numel(groups)
    runs = heated([heated.Group] == groups(row));
    [~, order] = sort([runs.HeatFlux]);
    runs = runs(order);
    for col = 1:ncols
        ax = nexttile(tl);
        if col > numel(runs)
            axis(ax, 'off');
            continue
        end
        r = runs(col);
        styleAxes(ax);
        z = r.z * 1e2;
        sh = r.Superheat;

        if ~isnan(r.DryoutZUpper)
            xregion(ax, r.DryoutZLower * 1e2, r.DryoutZUpper * 1e2, ...
                    'FaceColor', c.band, 'FaceAlpha', c.bandAlpha, 'HandleVisibility', 'off');
        end
        plot(ax, z, sh, 'k-');
        for i = 1:numel(z)
            if r.Excluded(i)
                scatter(ax, z(i), sh(i), 36, c.excluded, 'x');
                continue
            end
            if r.Agree(i)
                col_ = c.agree; marker = 'o';
            else
                col_ = c.disagree; marker = '^';
            end
            face = 'none';
            if r.WakeDry(i), face = col_; end
            scatter(ax, z(i), sh(i), 36, marker, 'MarkerEdgeColor', col_, ...
                    'MarkerFaceColor', face);
        end

        ax.XLim = [r.ObstructionZ * 1e2 - 0.3, max(z) + 0.5];               % from the obstruction center
        valid = sh(~isnan(sh));
        if ~isempty(valid)
            lo = min(valid) - 0.5;
            ax.YLim = [lo, max(max(valid) + 0.5, lo + minYSpan)];
        end
        title(ax, sprintf('%s   q = %s W/m²', r.TestName, commaInt(r.HeatFlux)), ...
              'Interpreter', 'none');
        if col == 1
            ylabel(ax, 'ΔT [°C]');
        end
        if row == numel(groups)
            xlabel(ax, 'z [cm]');
        end
    end
end

% Legend built from invisible proxy markers in the first tile
ax1 = nexttile(tl, 1);
h = gobjects(1, 5);
h(1) = scatter(ax1, NaN, NaN, 36, 'o', 'MarkerFaceColor', c.agree, 'MarkerEdgeColor', c.agree);
h(2) = scatter(ax1, NaN, NaN, 36, 'o', 'MarkerFaceColor', 'none', 'MarkerEdgeColor', c.agree);
h(3) = scatter(ax1, NaN, NaN, 36, '^', 'MarkerFaceColor', c.disagree, 'MarkerEdgeColor', c.disagree);
h(4) = scatter(ax1, NaN, NaN, 36, c.excluded, 'x');
h(5) = patch(ax1, NaN, NaN, c.band, 'FaceAlpha', c.bandAlpha, 'EdgeColor', 'none');
lgd = legend(ax1, h, {'Agree, wake present', 'Agree, no wake', 'Disagree, wake present', ...
                      'Excluded after image review', 'Dryout onset interval'}, ...
             'NumColumns', 3);
lgd.Layout.Tile = 'north';
title(tl, 'Wall superheat (T − T_{unheated}, offset-corrected) along z, per heated run');
end

function s = commaInt(v)
s = char(string(round(v)));
s = regexprep(s, '(\d)(?=(\d{3})+$)', '$1,');
end


%% -------------------------------------------------- 3. wetted-TC variation
function plotWetTcVariation(heated, opts, c)
rises = [];
for k = 1:numel(heated)
    h = heated(k);
    sel = ~isnan(h.Rise) & ~h.WakeDry;
    rises = [rises, h.Rise(sel)]; %#ok<AGROW>
end
th0 = opts.RiseThreshold;
n = numel(rises);
maxRise = max(rises);
maxAbs = max(abs(rises));

% Symmetric x axis about zero, extending past the threshold and the data
% to the next multiple of 0.25 C
width = 0.05;
xLim = 0.25 * ceil((max(th0, maxAbs) + 0.1) / 0.25);

fig = newFigure(7.5, 4.2, 'Wetted-TC variation');
ax = axes(fig, 'Position', [0.09 0.19 0.88 0.70]);
styleAxes(ax);

xregion(ax, th0, xLim, 'FaceColor', c.band, 'FaceAlpha', c.bandAlpha);
hh = histogram(ax, rises, 'BinEdges', -xLim:width:xLim, 'FaceColor', c.agree);
xline(ax, th0, 'k--');
xline(ax, 0, 'k-', 'Alpha', 0.3);

ax.XLim = [-xLim, xLim];
% ~25% headroom above the tallest bar, rounded up to the next even count
ymax = 2 * ceil(1.25 * max(hh.Values) / 2);
ax.YLim = [0 ymax];
text(ax, th0 - 0.02, ymax * 0.97, sprintf('%g °C dry threshold', th0), ...
     'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
text(ax, (th0 + xLim) / 2, ymax / 2, 'classified dry', ...
     'Rotation', 90, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
text(ax, 0.02, 0.97, { ...
     sprintf('n = %d wetted TCs', n), ...
     sprintf('mean = %+.2f °C', mean(rises)), ...
     sprintf('std. dev. = %.2f °C', std(rises)), ...
     sprintf('max rise = %.2f °C', maxRise), ...
     sprintf('max |rise| = %.2f °C', maxAbs)}, ...
     'Units', 'normalized', 'VerticalAlignment', 'top');

ax.YAxis.TickValues = 0:2:ceil(ymax);
xlabel(ax, 'TC_{\itn} − TC_{1} [°C]');
ylabel(ax, 'Number of TCs');
title(ax, 'Scatter in wetted-TC temperatures');
annotation(fig, 'textbox', [ax.Position(1) 0 ax.Position(3) 0.05], 'String', ...
    'Wetted = heated run, TC2–TC5, no dry wake measured at the TC. Temperatures are offset-corrected using each group''s unheated run.', ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end


%% ------------------------------------------------------ 4. HTC vs. wake width
function results = addEffectiveHtc(results, xmlPath)
%ADDEFFECTIVEHTC Add per-TC effective wall HTC, Heff = q / (Tcorr - Tsat_eff).
%   Tsat_eff = run saturation temperature + group bias, where the bias is
%   the unheated run's mean wall temperature minus its saturation
%   temperature (the wall TCs read ~1 C above T_sat with no heating).
ds = readstruct(xmlPath).dataset;
if numel(ds) ~= numel(results)
    error('plotDryoutAgreement:mismatch', 'XML has %d datasets but %d results.', ...
          numel(ds), numel(results));
end
Tsat = nan(1, numel(ds));
for k = 1:numel(ds)
    if isfield(ds(k), 'SaturationTemp') && ~all(ismissing(ds(k).SaturationTemp))
        Tsat(k) = double(ds(k).SaturationTemp);
    end
end

bias = containers.Map('KeyType', 'char', 'ValueType', 'double');
for k = 1:numel(results)
    r = results(k);
    if r.Valid && r.HeatFlux == 0 && r.HasReference && ~isKey(bias, char(r.Group))
        bias(char(r.Group)) = r.T0 - Tsat(k);
    end
end

for k = 1:numel(results)
    r = results(k);
    results(k).Heff = nan(1, numel(r.Temps));
    g = char(r.Group);
    if ~r.Valid || r.HeatFlux <= 0 || isnan(Tsat(k)) || ~isKey(bias, g)
        continue
    end
    dT = r.Tcorr - (Tsat(k) + bias(g));
    h = r.HeatFlux ./ dT;
    h(dT <= 0) = NaN;   % at or below T_sat: HTC undefined
    results(k).Heff = h;
end
end

function plotHtcVsWake(heated, c)
pts = struct('w', {}, 'h', {}, 'cls', {});
for k = 1:numel(heated)
    r = heated(k);
    for i = find(~isnan(r.Heff))
        if r.Excluded(i)
            cls = "excluded";
        else
            cls = "tc";
        end
        pts(end+1) = struct('w', r.WakeWidth(i) * 1e3, 'h', r.Heff(i), 'cls', cls); %#ok<AGROW>
    end
end
cls = [pts.cls];

fig = newFigure(7.5, 5.2, 'HTC vs. wake width');
ax = axes(fig, 'Position', [0.11 0.16 0.86 0.75]);
styleAxes(ax);
ax.YScale = 'log';

sel = cls == "excluded";
hEx = scatter(ax, [pts(sel).w], [pts(sel).h], 42, c.excluded, 'x');
sel = cls == "tc";
hN = scatter(ax, [pts(sel).w], [pts(sel).h], 36, c.agree, 'filled');

ticks = [300 500 1000 2000 5000 10000 20000];
hv = [pts.h];
ax.YLim = [0.8 * min(hv), 1.25 * max(hv)];
ax.YTick = ticks(ticks >= ax.YLim(1) & ticks <= ax.YLim(2));
ax.YTickLabel = arrayfun(@commaInt, ax.YTick, 'UniformOutput', false);
ax.YMinorTick = 'on';
ax.XLim = [-0.4, max([pts.w, 1]) * 1.08];
xlabel(ax, 'Dry wake width at TC [mm]');
ylabel(ax, 'h_{eff} = q'''' / (T_w − T_{sat}) [W/m²K]');
title(ax, 'Effective wall HTC vs. measured dry wake width (TC1–TC5)');
legend(ax, [hN hEx], {sprintf('TC1–TC5 (%d)', nnz(cls == "tc")), ...
       sprintf('Excluded after image review (%d)', nnz(cls == "excluded"))}, ...
       'Location', 'northeast');
annotation(fig, 'textbox', [ax.Position(1) 0 ax.Position(3) 0.05], 'String', ...
    ['All TCs of all heated runs. T_w is offset-corrected; T_{sat} is the run''s saturation ' ...
     'temperature plus the group bias (unheated wall temperature minus its T_{sat}). Log y axis.'], ...
    'EdgeColor', 'none', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end
