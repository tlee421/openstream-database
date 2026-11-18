function s = csMergeStruct(s, t)
%CSMERGESTRUCT Copy every field of t into s (t wins).
f = fieldnames(t);
for k = 1:numel(f)
    s.(f{k}) = t.(f{k});
end
end
