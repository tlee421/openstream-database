function results = detectDryout(xmlPath, opts)
%DETECTDRYOUT Locate dryout behind the obstruction and add it to Obstruction.xml.
%
%   results = Obstruction.data.detectDryout()
%   results = Obstruction.data.detectDryout(xmlPath)
%   results = Obstruction.data.detectDryout(xmlPath, RiseThreshold=1, WriteXml=false)
%
%   Dryout is located from how the wall thermocouple (TC) temperatures in a
%   run relate to one another: a TC that reads sharply hotter than the wet
%   TCs upstream of it is dry, and dryout began between the last wet TC and
%   the first dry TC. TC1 has no upstream TC to compare against, so the
%   hand-measured dry wake width decides whether dryout began before the
%   first measurement location.
%
%   Method
%     1. Offset correction: within each test group (same PARAM number and
%        obstruction size, e.g. PARAM03_*_L), the
%        unheated run (HeatFlux = 0) should read the same temperature at
%        every TC. Its deviations from the mean are treated as fixed TC
%        offsets and subtracted from every heated run in that group. The
%        unheated run is used only for these offsets.
%     2. TC1: dry if the dry wake width at TC1 is non-zero.
%     3. TC2..N: dry if the corrected temperature exceeds the most upstream
%        wet TC by more than RiseThreshold. If every upstream TC is dry,
%        the TC is assumed dry (the wake does not re-wet downstream).
%
%   Discrepancy check
%     At TC2..N the temperature result is compared with the wake width (dry
%     when the width is > WakeMinWidth). Disagreements are reported, as they
%     often point to errors or gaps in the hand-tabulated wake widths. TC1
%     cannot be cross-checked because the wake width alone determines it.
%
%   Fields added to every <dataset> in the XML (existing values untouched)
%     DryoutTCIndex       1-based index of the first dry TC (0 = no dryout)
%     DryoutZLower        z where dryout may begin [m] (obstruction center if TC1 dry)
%     DryoutZUpper        z of the first dry TC [m]
%     TCDry               repeated 0/1 per TC (TC1 from wake, TC2..N from temperature)
%     WakeDryoutZLower    as DryoutZLower, but from the dry wake widths
%     WakeDryoutZUpper    as DryoutZUpper, but from the dry wake widths
%     DryoutDiscrepancy   1 if temperature and wake width disagree at any TC
%     DryoutNotes         why the run was flagged (empty when no discrepancy)
%   Z values are absolute positions from the channel inlet [m], like
%   TempMeasZLocation, and NaN when no dryout is detected.
%
%   Name-value options
%     RiseThreshold   rise above upstream wet TC that means "dry" [C] (0.75)
%     WakeMinWidth    wake widths above this count as dry [m]          (0)
%     ObstructionZ    lower bound of the interval when TC1 is dry [m]
%                     (NaN = each run's ObstructionZLocation, 0 if absent)
%     WriteXml        add the dryout fields to xmlPath                 (true)
%     ReportPath      CSV report path; "" to skip       (+data/dryout_report.csv)
%     Verbose         print the summary table                          (true)
%
%   The returned struct array has one element per dataset, including the
%   per-TC corrected temperatures (Tcorr), superheat above the unheated
%   run (Superheat) and rise above the most upstream wet TC (Rise).

arguments
    xmlPath {mustBeTextScalar} = defaultXmlPath()
    opts.RiseThreshold (1,1) double = 0.5
    opts.WakeMinWidth (1,1) double = 0
    opts.ObstructionZ (1,1) double = NaN
    opts.WriteXml (1,1) logical = true
    opts.ReportPath {mustBeTextScalar} = defaultReportPath()
    opts.Verbose (1,1) logical = true
end

S = readstruct(xmlPath);
ds = S.dataset;
runs = readRuns(ds);
refs = groupReferences(runs);
results = analyze(runs, refs, opts);

if opts.WriteXml
    writeDryoutFields(xmlPath, results);
end
if strlength(opts.ReportPath) > 0
    writeReport(results, opts.ReportPath);
end
if opts.Verbose
    printSummary(results);
    if opts.WriteXml
        fprintf('\nAdded dryout fields to %s\n', xmlPath);
    end
    if strlength(opts.ReportPath) > 0
        fprintf('Wrote discrepancy report to %s\n', opts.ReportPath);
    end
end
end


%% ---------------------------------------------------------------- reading
function p = defaultXmlPath()
p = fullfile(fileparts(fileparts(mfilename('fullpath'))), '+src', 'Obstruction.xml');
end

function p = defaultReportPath()
p = fullfile(fileparts(mfilename('fullpath')), 'dryout_report.csv');
end

function runs = readRuns(ds)
runs = struct('name', {}, 'group', {}, 'q', {}, 'T', {}, 'W', {}, 'z', {}, 'zObs', {});
for k = 1:numel(ds)
    name = string(ds(k).TestName);
    runs(k).name = name;
    % Drop the run number: 'PARAM03_02_L' -> 'PARAM03_L', 'PARAM03_02' -> 'PARAM03'
    runs(k).group = regexprep(name, '_\d+(_[A-Za-z]+)?$', '$1');
    runs(k).q = getNumber(ds(k), 'HeatFlux', 0);
    runs(k).T = getVector(ds(k), 'Temps');
    runs(k).W = getVector(ds(k), 'DryWakeWidth');
    runs(k).z = getVector(ds(k), 'TempMeasZLocation');
    runs(k).zObs = getNumber(ds(k), 'ObstructionZLocation', 0);
end
end

function v = getVector(d, field)
if ~isfield(d, field) || all(ismissing(d.(field)))
    v = zeros(1, 0);
else
    v = double(d.(field));
    v = v(:).';
end
end

function v = getNumber(d, field, default)
v = default;
if isfield(d, field) && ~all(ismissing(d.(field)))
    v = double(d.(field));
end
end

function refs = groupReferences(runs)
%GROUPREFERENCES Per group: unheated mean temperature and per-TC offsets.
refs = containers.Map('KeyType', 'char', 'ValueType', 'any');
for k = 1:numel(runs)
    r = runs(k);
    g = char(r.group);
    if r.q == 0 && ~isempty(r.T) && ~isKey(refs, g)
        T0 = mean(r.T);
        refs(g) = struct('T0', T0, 'offsets', r.T - T0);
    end
end
end


%% --------------------------------------------------------------- analysis
function results = analyze(runs, refs, opts)
results = repmat(emptyResult(), 1, numel(runs));
for k = 1:numel(runs)
    r = runs(k);
    res = emptyResult();
    res.TestName = r.name;
    res.Group = r.group;
    res.HeatFlux = r.q;
    res.z = r.z;
    res.Temps = r.T;
    res.WakeWidth = r.W;
    res.ObstructionZ = r.zObs;

    n = numel(r.T);
    res.Valid = n > 0 && numel(r.z) == n && numel(r.W) == n;
    if ~res.Valid
        res.Notes = "Missing or mismatched Temps/DryWakeWidth/TempMeasZLocation";
        results(k) = res;
        continue
    end

    % Offset correction from the group's unheated run
    g = char(r.group);
    res.HasReference = isKey(refs, g) && numel(refs(g).offsets) == n;
    if res.HasReference
        ref = refs(g);
        res.Tcorr = r.T - ref.offsets;
        res.T0 = ref.T0;
        res.Superheat = res.Tcorr - ref.T0;
    else
        res.Tcorr = r.T;
        res.Superheat = nan(1, n);
    end

    res.WakeDry = r.W > opts.WakeMinWidth;
    [res.TCDry, res.Source, res.Rise] = classify(res.Tcorr, r.q, res.WakeDry, opts.RiseThreshold);

    % Temperature and wake dryout intervals
    zObs = opts.ObstructionZ;
    if isnan(zObs)
        zObs = r.zObs;                                                     % obstruction center of this run
    end
    [idx, res.DryoutZLower, res.DryoutZUpper] = firstDryInterval(res.TCDry, r.z, zObs);
    res.DryoutTCIndex = idx;
    [~, res.WakeDryoutZLower, res.WakeDryoutZUpper] = firstDryInterval(res.WakeDry, r.z, zObs);

    % Discrepancies (TC1 is set by the wake, nothing to cross-check)
    res.Agree = true(1, n);
    notes = strings(1, 0);
    for i = 1:n
        if res.Source(i) == "wake"
            continue
        end
        td = res.TCDry(i);
        wd = res.WakeDry(i);
        zi = fmt(r.z(i));
        if td && ~wd && res.Source(i) == "inferred"
            notes(end+1) = sprintf('TC%d (z=%s) wake width is 0 downstream of a dry TC', i, zi); %#ok<AGROW>
        elseif td && ~wd
            notes(end+1) = sprintf('TC%d (z=%s) dry by temperature but wake width is 0', i, zi); %#ok<AGROW>
        elseif wd && ~td
            notes(end+1) = sprintf('TC%d (z=%s) wet by temperature but wake width is %s m', ...
                                   i, zi, fmt(r.W(i))); %#ok<AGROW>
        end
        res.Agree(i) = td == wd;
    end
    res.Discrepancy = ~isempty(notes);
    res.Notes = strjoin(notes, '; ');
    results(k) = res;
end
end

function res = emptyResult()
res = struct('TestName', "", 'Group', "", 'HeatFlux', NaN, 'z', [], 'Temps', [], ...
    'WakeWidth', [], 'Valid', false, 'ObstructionZ', NaN, 'HasReference', false, 'Tcorr', [], 'T0', NaN, ...
    'Superheat', [], 'Rise', [], 'TCDry', false(1, 0), 'Source', strings(1, 0), ...
    'WakeDry', false(1, 0), 'Agree', true(1, 0), 'DryoutTCIndex', 0, ...
    'DryoutZLower', NaN, 'DryoutZUpper', NaN, 'WakeDryoutZLower', NaN, ...
    'WakeDryoutZUpper', NaN, 'Discrepancy', false, 'Notes', "");
end

function [dry, source, rise] = classify(Tc, q, wakeDry, threshold)
%CLASSIFY Dry/wet per TC. source: "wake" (TC1), "temp", or "inferred".
n = numel(Tc);
dry = false(1, n);
source = repmat("temp", 1, n);
rise = nan(1, n);
if q <= 0
    return
end
dry(1) = wakeDry(1);
source(1) = "wake";
for i = 2:n
    ref = find(~dry(1:i-1), 1);   % most upstream wet TC
    if isempty(ref)
        dry(i) = true;
        source(i) = "inferred";
    else
        rise(i) = Tc(i) - Tc(ref);
        dry(i) = rise(i) > threshold;
    end
end
end

function [idx, zLower, zUpper] = firstDryInterval(dry, z, obstructionZ)
idx = find(dry, 1);
if isempty(idx)
    idx = 0; zLower = NaN; zUpper = NaN;
elseif idx == 1
    zLower = obstructionZ; zUpper = z(1);
else
    zLower = z(idx - 1); zUpper = z(idx);
end
end

function s = fmt(v)
if isnan(v)
    s = 'NaN';
else
    s = sprintf('%g', v);
end
end


%% ---------------------------------------------------------------- writing
function writeDryoutFields(xmlPath, results)
%WRITEDRYOUTFIELDS Replace the dryout elements in each <dataset>.
%   Edits the XML document in place so existing values keep their exact
%   text (writestruct would round them to ~5 significant digits).
tags = ["DryoutTCIndex", "DryoutZLower", "DryoutZUpper", "TCDry", ...
        "WakeDryoutZLower", "WakeDryoutZUpper", "DryoutDiscrepancy", "DryoutNotes"];
indent = sprintf('\n        ');

doc = xmlread(xmlPath);
datasets = doc.getElementsByTagName('dataset');
if datasets.getLength ~= numel(results)
    error('detectDryout:mismatch', 'XML has %d datasets but %d were analysed.', ...
          datasets.getLength, numel(results));
end

for k = 1:numel(results)
    d = datasets.item(k - 1);
    for t = tags
        old = d.getElementsByTagName(char(t));
        while old.getLength > 0
            node = old.item(0);
            prev = node.getPreviousSibling;
            if ~isempty(prev) && prev.getNodeType == prev.TEXT_NODE
                d.removeChild(prev);
            end
            d.removeChild(node);
        end
    end

    res = results(k);
    values = {};
    if res.Valid
        values(end+1, :) = {"DryoutTCIndex", string(res.DryoutTCIndex)};
        values(end+1, :) = {"DryoutZLower", fmt(res.DryoutZLower)};
        values(end+1, :) = {"DryoutZUpper", fmt(res.DryoutZUpper)};
        for i = 1:numel(res.TCDry)
            values(end+1, :) = {"TCDry", string(double(res.TCDry(i)))}; %#ok<AGROW>
        end
    else
        values(end+1, :) = {"DryoutTCIndex", "0"};
        values(end+1, :) = {"DryoutZLower", "NaN"};
        values(end+1, :) = {"DryoutZUpper", "NaN"};
    end
    values(end+1, :) = {"WakeDryoutZLower", fmt(res.WakeDryoutZLower)};
    values(end+1, :) = {"WakeDryoutZUpper", fmt(res.WakeDryoutZUpper)};
    values(end+1, :) = {"DryoutDiscrepancy", string(double(res.Discrepancy))};
    values(end+1, :) = {"DryoutNotes", res.Notes};

    closing = d.getLastChild;   % whitespace before </dataset>
    if isempty(closing) || closing.getNodeType ~= closing.TEXT_NODE
        closing = doc.createTextNode(sprintf('\n    '));
        d.appendChild(closing);
    end
    for v = 1:size(values, 1)
        el = doc.createElement(char(values{v, 1}));
        el.appendChild(doc.createTextNode(char(values{v, 2})));
        d.insertBefore(doc.createTextNode(indent), closing);
        d.insertBefore(el, closing);
    end
end
xmlwrite(xmlPath, doc);
end

function writeReport(results, reportPath)
n = numel(results);
TestName = [results.TestName].';
HeatFlux = [results.HeatFlux].';
TempDryoutZ = strings(n, 1); WakeDryoutZ = strings(n, 1);
TCDryTemp = strings(n, 1); TCDryWake = strings(n, 1);
Discrepancy = zeros(n, 1); Notes = strings(n, 1);
for k = 1:n
    r = results(k);
    Notes(k) = r.Notes;
    if ~r.Valid
        Notes(k) = "invalid data";
        continue
    end
    TempDryoutZ(k) = interval(r.DryoutZLower, r.DryoutZUpper);
    WakeDryoutZ(k) = interval(r.WakeDryoutZLower, r.WakeDryoutZUpper);
    TCDryTemp(k) = flags(r.TCDry);
    TCDryWake(k) = flags(r.WakeDry);
    Discrepancy(k) = r.Discrepancy;
end
tbl = table(TestName, HeatFlux, TempDryoutZ, WakeDryoutZ, TCDryTemp, TCDryWake, Discrepancy, Notes, ...
    'VariableNames', {'TestName', 'HeatFlux [W/m^2]', 'Temp dryout z [m]', 'Wake dryout z [m]', ...
                      'TC dry (temp)', 'TC dry (wake)', 'Discrepancy', 'Notes'});
writetable(tbl, reportPath);
end

function s = interval(lo, hi)
if isnan(hi)
    s = "none";
else
    s = string(fmt(lo)) + "-" + string(fmt(hi));
end
end

function s = flags(b)
s = string(char('0' + double(b)));
end

function printSummary(results)
fprintf('%-12s %9s  %-11s %-11s %-6s %-6s flag\n', 'TestName', 'q [W/m2]', ...
        'temp z [m]', 'wake z [m]', 'temp', 'wake');
for k = 1:numel(results)
    r = results(k);
    if ~r.Valid
        fprintf('%-12s %9s  invalid data\n', r.TestName, '');
        continue
    end
    flag = '';
    if r.Discrepancy, flag = '*'; end
    fprintf('%-12s %9.0f  %-11s %-11s %-6s %-6s %s\n', r.TestName, r.HeatFlux, ...
            interval(r.DryoutZLower, r.DryoutZUpper), ...
            interval(r.WakeDryoutZLower, r.WakeDryoutZUpper), ...
            flags(r.TCDry), flags(r.WakeDry), flag);
end

flagged = results([results.Valid] & [results.Discrepancy]);
fprintf('\n%d of %d runs have temperature/wake discrepancies:\n', numel(flagged), numel(results));
for k = 1:numel(flagged)
    fprintf('  %s:\n', flagged(k).TestName);
    for note = split(flagged(k).Notes, '; ').'
        fprintf('    - %s\n', note);
    end
end

noRef = unique([results([results.Valid] & ~[results.HasReference]).Group]);
if ~isempty(noRef)
    fprintf('\nWarning: no unheated (HeatFlux = 0) run found for groups %s; TC offsets were not corrected there.\n', ...
            strjoin(noRef, ', '));
end
end
