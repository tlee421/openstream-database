function opts = csApplyLevel(opts, lvl)
%CSAPPLYLEVEL Apply one level struct to an inputOptions structure.
%   Fields prefixed with OPT_ go to opts.options, all others to opts.model.
f = fieldnames(lvl);
for k = 1:numel(f)
    name = f{k};
    if startsWith(name, 'OPT_')
        opts.options.(name(5:end)) = lvl.(name);
    else
        opts.model.(name) = lvl.(name);
    end
end
end
