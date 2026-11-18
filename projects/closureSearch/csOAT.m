function configs = csOAT(base, factors)
%CSOAT One-at-a-time configurations for screening.
%   configs = csOAT(base, factors)
%
%   base     baseline config (csConfig) or inputOptions struct.
%   factors  struct: each field is a factor name and holds a level list,
%            e.g. factors.ENTRAINMENT = csLevels('ENTRAINMENT', [...]).
%
%   Returns the baseline (configs(1), factor "baseline") followed by one
%   configuration per factor level, changing only that factor. Levels equal
%   to the baseline are dropped. configs(k).factor names the factor and
%   configs(k).level describes the level.

if ~isfield(base, 'key')
    base = csConfig(base);
end
base.factor = "baseline";
base.level  = "baseline";
configs = base;
names = fieldnames(factors);
for n = 1:numel(names)
    L = factors.(names{n});
    for k = 1:numel(L)
        opts = csApplyLevel(base.opts, L{k});
        cfg  = csConfig(opts, csMergeStruct(base.changes, L{k}), csDescribe(L{k}), base.key);
        if ismember(cfg.key, [configs.key]), continue; end
        cfg.factor = string(names{n});
        cfg.level  = csDescribe(L{k});
        configs(end+1, 1) = cfg; %#ok<AGROW>
    end
end
end
