function configs = csExpand(parents, factors)
%CSEXPAND Full-factorial expansion of factors around one or more parents.
%   configs = csExpand(parents, factors)
%
%   parents  config array from csConfig / an earlier stage's beam, or a
%            plain inputOptions struct (treated as the baseline).
%   factors  cell array of level lists (from csLevels/csBundle/csUnion).
%
%   Every parent is combined with every combination of factor levels.
%   Duplicate configurations (same key) are removed. The label of each new
%   configuration lists only the settings changed in this stage, followed
%   by [parent p] when there are several parents (p = position in parents,
%   i.e. rank in the previous beam). The cumulative changes relative to the
%   baseline are kept in .changes.

if ~isfield(parents, 'key')
    parents = csConfig(parents);
end
if isempty(factors)
    combos = {struct()};
else
    combos = csBundle(factors{:});
end

configs = repmat(csConfig(parents(1).opts), 0, 1);
keys = strings(0, 1);
for p = 1:numel(parents)
    for c = 1:numel(combos)
        lvl  = combos{c};
        opts = csApplyLevel(parents(p).opts, lvl);
        chg  = csMergeStruct(parents(p).changes, lvl);
        label = csDescribe(lvl);
        if numel(parents) > 1
            label = label + " [parent " + p + "]";                         % p = rank in the previous beam
        end
        cfg  = csConfig(opts, chg, label, parents(p).key);
        if ismember(cfg.key, keys), continue; end
        keys(end+1, 1) = cfg.key; %#ok<AGROW>
        configs(end+1, 1) = cfg; %#ok<AGROW>
    end
end
end
