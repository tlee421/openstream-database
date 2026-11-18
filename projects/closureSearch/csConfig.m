function cfg = csConfig(opts, changes, label, parentKey)
%CSCONFIG Build one closure-set configuration.
%   cfg = csConfig(opts) wraps a full inputOptions structure.
%   cfg = csConfig(opts, changes, label, parentKey) also records what was
%   changed relative to the baseline (struct), a display label, and the
%   key of the configuration it was derived from.
%
%   Fields: opts, changes, label, key, parentKey, factor, level.

arguments
    opts struct
    changes struct = struct()
    label string = "baseline"
    parentKey string = ""
end

cfg.opts      = opts;
cfg.changes   = changes;
cfg.label     = label;
cfg.key       = csConfigKey(opts);
cfg.parentKey = parentKey;
cfg.factor    = "";
cfg.level     = "";
end
