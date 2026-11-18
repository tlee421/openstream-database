function L = csLevels(field, values)
%CSLEVELS Levels of one closure factor.
%   L = csLevels('ENTRAINMENT', ["OKAWACT" "GOVAN"])
%   L = csLevels('OBSWSPLITCOEF', 0.3:0.1:0.7)
%   L = csLevels('OAFTRANSITION', {[0.1 -0.1], [0.05 0]})
%
%   Returns a 1xN cell array; each cell is a struct that sets FIELD to one
%   value. FIELD is a Model property. Prefix it with OPT_ to set an Options
%   property instead (e.g. 'OPT_ERRORWF').
%
%   Scalars in a numeric vector are separate levels. Use a cell array for
%   vector-valued properties (OAFTRANSITION, OKAWACOEFS, ...).
%
%   Combine level lists with csBundle (all combinations, for settings that
%   only make sense together) and csUnion (alternatives).

if ischar(values)
    values = string(values);
end
if iscell(values)
    vals = values;
elseif isstring(values)
    vals = cellstr(values);
    vals = cellfun(@string, vals, 'UniformOutput', false);
else
    vals = num2cell(values);
end

L = cell(1, numel(vals));
for k = 1:numel(vals)
    L{k} = struct(field, {vals{k}});
end
end
