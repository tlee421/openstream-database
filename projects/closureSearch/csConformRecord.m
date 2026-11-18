function out = csConformRecord(rec, template)
%CSCONFORMRECORD Copy a record into the current record template.
%   Keeps struct arrays assignable when cached records were written by an
%   older version with more or fewer fields.
if nargin < 2, template = csEmptyRecord(); end
out = template;
f = intersect(fieldnames(template), fieldnames(rec), 'stable');
for k = 1:numel(f)
    out.(f{k}) = rec.(f{k});
end
end
