function s = csValueString(v)
%CSVALUESTRING Canonical text for a property value (used in labels and keys).
if isstring(v) || ischar(v)
    s = upper(strjoin(string(v), " "));
elseif isnumeric(v) || islogical(v)
    if isscalar(v)
        s = string(sprintf('%.10g', v));
    else
        s = "[" + strjoin(arrayfun(@(x) string(sprintf('%.10g', x)), v(:).'), " ") + "]";
    end
elseif isa(v, 'function_handle')
    s = string(func2str(v));
else
    s = string(class(v));
end
end
