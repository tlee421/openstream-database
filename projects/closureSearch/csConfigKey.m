function key = csConfigKey(opts)
%CSCONFIGKEY MD5 hash identifying the model and options of a configuration.
%   Field order does not matter. Two configurations that differ only in
%   whether a default value is written explicitly get different keys.

parts = strings(0, 1);
for grp = ["model" "options"]
    if ~isfield(opts, grp), continue; end
    s = opts.(grp);
    f = sort(string(fieldnames(s)));
    for k = 1:numel(f)
        parts(end+1) = grp + "." + f(k) + "=" + csValueString(s.(f(k))); %#ok<AGROW>
    end
end
txt = char(strjoin(parts, ";"));

md = java.security.MessageDigest.getInstance('MD5');
h  = typecast(md.digest(uint8(txt)), 'uint8');
key = string(lower(reshape(dec2hex(h, 2).', 1, [])));
end
