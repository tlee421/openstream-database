function s = csDescribe(lvl)
%CSDESCRIBE Short text for a level struct, e.g. "ENTRAINMENT=GOVAN, DEPOSITION=OKAWA".
f = fieldnames(lvl);
parts = strings(1, numel(f));
for k = 1:numel(f)
    parts(k) = string(f{k}) + "=" + csValueString(lvl.(f{k}));
end
s = strjoin(parts, ", ");
if s == "", s = "(no change)"; end
end
