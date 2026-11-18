function L = csWithBaseline(L, opts)
%CSWITHBASELINE Prepend the baseline value to a level list.
%   L = csWithBaseline(L, opts) adds a level holding the values of opts
%   for every field that appears in L, so a factorial built from screening
%   levels (which leave the baseline out) still contains the baseline.
%   Fields the baseline does not set are left out of that level, so the
%   solver default applies.

f = {};
for k = 1:numel(L)
    f = union(f, fieldnames(L{k}), 'stable');
end
b = struct();
for k = 1:numel(f)
    name = f{k};
    if startsWith(name, 'OPT_')
        src = opts.options; fld = name(5:end);
    else
        src = opts.model; fld = name;
    end
    if isfield(src, fld)
        b.(name) = src.(fld);
    end
end
L = [{b}, L];
end
