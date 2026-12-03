function make_db_refs(onlyNames)
%MAKE_DB_REFS MATLAB references for the Python port of openstream-database
%   Runs a set of dataset entries with the closure options of the project
%   scripts and exports the solver results and the generated input files.

here = fileparts(mfilename('fullpath'));
dbRoot = fullfile(here, '..', '..', '..');
osRoot = fullfile(dbRoot, '..', 'openstream');
addpath(osRoot); addpath(fullfile(osRoot, 'python', 'validation', 'matlab'));
addpath(dbRoot);
outDir = fullfile(here, '..', 'refs'); if ~isfolder(outDir), mkdir(outDir); end
work = fullfile(tempdir, 'osdb_refs'); if ~isfolder(work), mkdir(work); end
oldDir = cd(dbRoot); c0 = onCleanup(@() cd(oldDir));
warning('off','all');

cases = {};
% Obstruction project (projects/Obstruction.m options)
o = Dataset.inputOptions();
o.model.NNODES = 105; o.model.NNODESWAKE = 51; o.model.VOID = "SLIP"; o.model.SLIP = 1.0;
o.model.TPFM = "SLIP"; o.model.OAFENTRAINED = 'EQUILIBRIUM'; o.model.OAFDROPRATIO = 0.001;
o.model.DEPOSITION = 'OKAWA'; o.model.ENTRAINMENT = 'OKAWAMFVAL'; o.model.MOMENTFILM = 'ALGEBRAIC';
o.model.THINFILMFRIC = 'LAMINAR'; o.model.THINFILMTHICK = 5E-6; o.model.VAPORFRIC = 'WALLISTHICK';
o.model.OAFTRANSITION = [0.1 -0.1]; o.model.FWLAM = 16; o.model.OBSWSPLIT = 'BASEFILM';
o.model.OBSWSPLITCOEF = 0.53; o.model.VELPROFILE = 'UNIFORM'; o.model.WAKEWIDTH = 'LARGEOBS';
o.model.BASEYPLUS = 8; o.model.MNODEHT = 125; o.model.NNODEHT = 125; o.model.FILMCROSSFLOW = 'NONE';
o.model.KWALL = 1.2; o.model.DRYWAKEWIDTH = 'EMPIRICAL'; o.model.WLDRY = 1E-4;
o.options.RELAXUF = 0.1; o.options.ERRORWF = 1E-8;
for r = [1 3 20 41 60]
    cases(end+1,:) = {sprintf('obs_%02d', r), 'Obstruction', r, 'Obstruction', o}; %#ok<AGROW>
end
% Closure-search baseline (csBaseline) on one run, full solve
b = o; b.model.TPFM = "HOMOGENEOUS"; b.model.ENTRAINMENT = "OKAWACT"; b.model.THINFILMFRIC = "TRACE";
b.model.VELPROFILE = "NUSSELT"; b.model.BASEYPLUS = 5;
cases(end+1,:) = {'obs_csbase_20', 'Obstruction', 20, 'Obstruction', b};
% Farrell project (projects/Farrell.m options)
f = Dataset.inputOptions();
f.model.OAFENTRAINED = 'EQUILIBRIUM'; f.model.OAFDROPRATIO = 0.001; f.model.DEPOSITION = 'OKAWA';
f.model.ENTRAINMENT = 'OKAWARD'; f.model.MOMENTFILM = 'FULL'; f.model.THINFILMFRIC = 'TRACE';
f.model.THINFILMTHICK = 5E-9; f.model.VAPORFRIC = 'WALLISTHICK'; f.model.RETRANSITION = 1200;
f.model.VAPORFRICCST = 0.005; f.model.FWLAM = 16; f.model.OAFTRANSITION = [0.1 -0.1];
f.options.RELAXUF = 0.1;
for r = [1 10 30]
    cases(end+1,:) = {sprintf('farrell_%02d', r), 'Farrell2024', r, 'ThreeField', f}; %#ok<AGROW>
end
% Groeneveld tutorial entry
cases(end+1,:) = {'groeneveld_11', 'Groeneveld2019', 11, 'ThreeField', Dataset.inputOptions()};
% Adamsson (Okawa 2003)
a = Dataset.inputOptions(); a.options.AXIALINTERP = 'LINEAR';
a.model.OAFENTRAINED = 'EQUILIBRIUM'; a.model.DEPOSITION = 'OKAWA'; a.model.ENTRAINMENT = 'OKAWA2003';
cases(end+1,:) = {'adamsson_01', 'Adamsson2006', 1, 'ThreeField', a};
% Wurtz (four-field with valid VAPORFRIC)
w = Dataset.inputOptions(); w.model.VOID = 'BESTION'; w.model.OAFENTRAINED = 'EQUILIBRIUM';
w.model.DEPOSITION = 'OKAWA'; w.model.ENTRAINMENT = 'OKAWAGEN'; w.model.OKAWACOEFS = [320 0.111 15.0E-4 1];
w.model.OAFFILMSPLIT = 'EQUILIBRIUM'; w.model.MOMENTBASE = 'FULLNOP'; w.model.MOMENTWAVE = 'FULL';
w.model.VAPORFRIC = 'CONSTANT'; w.model.VAPORFRICCST = 0.005; w.model.WAVEBASEINT = 'VAPORSHEAR';
cases(end+1,:) = {'wurtz_01', 'Wurtz1978', 1, 'FourField', w};

for c = 1:size(cases,1)
    [name, ds, r, solver, opts] = cases{c,:};
    if nargin > 0 && ~any(strcmp(onlyNames, name)), continue; end
    fprintf('=== %s ===\n', name);
    t0 = tic; err = ''; ref = struct(); files = struct();
    try
        alldata = feval([ds '.' ds]);
        entry = alldata.dataset(r,:);
        d = feval([ds '.' ds], r, 'isLightWeight', true, 'lightWeightEntryData', entry);
        cd(work);
        d.makeInputFiles(opts);
        files.model = fileread(d.modelFilePath); files.geom = fileread(d.geometryFilePath);
        files.bc = fileread(d.bcFilePath); files.options = fileread(d.optionsFilePath);
        files.obs = fileread(d.obsFilePath);
        d.runCase(solver, 'inputSetOpts', {'overwriteSessionFiles', true, 'LOGMODE', 'NONE'}, 'saveResultsToFile', false);
        cd(dbRoot);
        ref = osx_export(d.results);
        if isprop(d.results, 'mixSolver'), ref.mix = osx_export(d.results.mixSolver); end
    catch ME
        cd(dbRoot);
        err = ME.message; fprintf('ERROR: %s\n', err);
    end
    elapsed = toc(t0); %#ok<NASGU>
    save(fullfile(outDir, [name '.mat']), 'ref', 'err', 'elapsed', 'files', '-v7');
    fprintf('%s done in %.1f s\n', name, elapsed);
end
end
