function [P, T] = csProfile(E, configs, field, metric, cIdx)
%CSPROFILE Metric versus one numeric model field, per combination of the rest.
%   [P, T] = csProfile(E, configs, "BASEYPLUS", "FTpost_rmse_um")
%   [P, T] = csProfile(E, configs, "BASEYPLUS", "FTpost_rmse_um", cIdx)
%
%   Groups the configurations that differ only in FIELD and lists METRIC
%   for each value. Use it to see whether a tuned coefficient has a clear
%   optimum, a flat valley (weakly identified by the data), or keeps
%   improving toward the edge of the grid (extend the grid, or the
%   closure is compensating for something else).
%
%   P  wide table: one row per FIELD value, one column per group
%   T  long table: group, value, metric
%   cIdx restricts to some configurations (e.g. one parent).
%   Configurations whose .changes do not include FIELD (i.e. FIELD was
%   only inherited from the baseline) are left out.

if nargin < 5 || isempty(cIdx), cIdx = 1:numel(configs); end
S = csScore(E, [], cIdx);

group = strings(0, 1); value = zeros(0, 1); m = zeros(0, 1);
for k = 1:numel(cIdx)
    cfg = configs(cIdx(k));
    if ~isfield(cfg.changes, field), continue; end                         % only where FIELD was varied
    o = cfg.opts;
    v = o.model.(field);
    o.model.(field) = 0;                                                   % group by everything else
    lab = regexprep(cfg.label, "(^|, )" + field + "=[^,\[]*", "");
    lab = regexprep(strtrim(lab), "^, ", "");
    group(end+1, 1) = lab + " {" + extractBefore(csConfigKey(o), 7) + "}"; %#ok<AGROW>
    value(end+1, 1) = v; %#ok<AGROW>
    m(end+1, 1) = S.(metric)(k); %#ok<AGROW>
end
T = table(group, value, m, 'VariableNames', {'group', char(field), char(metric)});
T = sortrows(T, {'group', char(field)});
if isempty(T)
    P = table();
    return
end
P = unstack(T, char(metric), 'group', 'VariableNamingRule', 'preserve');
P = sortrows(P, char(field));
fprintf('\n%s versus %s (columns: other settings {key prefix})\n', metric, field);
disp(P);
end
