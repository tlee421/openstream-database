function make_cs_refs()
%MAKE_CS_REFS Closure-search references (keys, records, scores) for the Python port
here = fileparts(mfilename('fullpath'));
dbRoot = fullfile(here, '..', '..', '..');
addpath(fullfile(dbRoot, '..', 'openstream')); addpath(dbRoot);
addpath(fullfile(dbRoot, 'projects', 'closureSearch')); addpath(here);
outDir = fullfile(here, '..', 'refs');
cd(dbRoot); warning('off','all');
alldata = Obstruction.Obstruction();
base = csConfig(csBaseline(), struct(), "baseline");
num.WAKE    = {struct('NNODESWAKE', 101)};
num.RELAXUF = csLevels('OPT_RELAXUF', 0.05);
num.ENT     = csLevels('ENTRAINMENT', ["OKAWA2003" "GOVAN"]);
cfg = csOAT(base, num);
runs = [3 20 41];
cache = fullfile(tempdir, 'cs_refs_cache'); if isfolder(cache), rmdir(cache, 's'); end
R = csRun(cfg, runs, alldata, 'mode', "full", 'cacheDir', cache, 'useParallel', false);
E = csErrors(R, cfg, runs, alldata);
S = table2struct(csScore(E), 'ToScalar', true);
[T, beam] = csRank(E, "FTpost_rmse_um", K=2, tieTol=1.1, tieBreak="FTpost_withinU"); T = table2struct(T, 'ToScalar', true);
F = table2struct(csScreen(E, cfg, "FTpost", "FTpost_rmse_um", 4.3e-6), 'ToScalar', true);
preData = Farrell2024.Farrell2024();
Rp = csRun(cfg(1:2), [20 41], alldata, 'mode', "pre", 'preData', preData, 'cacheDir', [cache '_pre'], 'useParallel', false);
keys = [cfg.key]; labels = [cfg.label];
optsJson = arrayfun(@(c) string(jsonencode(c.opts)), cfg);
R = str2charDeep(R); Rp = str2charDeep(Rp); S = str2charDeep(S); T = str2charDeep(T); F = str2charDeep(F);
keys = cellstr(keys); labels = cellstr(labels); optsJson = cellstr(optsJson);
save(fullfile(outDir, 'cs_refs.mat'), 'R', 'Rp', 'S', 'T', 'beam', 'F', 'keys', 'labels', 'optsJson', '-v7');
fprintf('done\n');
end
