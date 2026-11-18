function L = csBundle(varargin)
%CSBUNDLE All combinations of several level lists, merged into one factor.
%   L = csBundle(csLevels('OBSWSPLIT',"BASEFILM"), ...
%                csLevels('VELPROFILE',["NUSSELT" "LINEAR"]), ...
%                csLevels('BASEYPLUS',[3 5 8]))
%   gives 6 levels, each setting all three fields.
%
%   Use it for sub-options that only apply under one parent option, so the
%   grid does not contain redundant runs (e.g. OBSWSPLITCOEF only matters
%   when OBSWSPLIT = COEFFICIENT).

L = {struct()};
for a = 1:numel(varargin)
    B = varargin{a};
    out = cell(1, numel(L)*numel(B));
    n = 0;
    for i = 1:numel(L)
        for j = 1:numel(B)
            n = n + 1;
            out{n} = csMergeStruct(L{i}, B{j});
        end
    end
    L = out;
end
end
