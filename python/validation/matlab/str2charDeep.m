function v = str2charDeep(v)
%STR2CHARDEEP Convert MATLAB string objects to char/cellstr (recursively)
%   scipy.io.loadmat cannot read string objects.
if isstring(v)
    if isscalar(v), v = char(v); else, v = cellstr(v); end
elseif isstruct(v)
    for i = 1:numel(v)
        f = fieldnames(v);
        for k = 1:numel(f)
            v(i).(f{k}) = str2charDeep(v(i).(f{k}));
        end
    end
elseif iscell(v)
    for i = 1:numel(v), v{i} = str2charDeep(v{i}); end
end
end
