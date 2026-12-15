function R = csRun(configs, runIdx, alldata, so)
%CSRUN Run, or load from cache, every configuration on every run.
%   R = csRun(configs, runIdx, alldata, cacheDir=..., mode="full")
%
%   configs   config array (csConfig / csExpand / csOAT)
%   runIdx    dataset row indices to run
%   alldata   Obstruction() object holding the full dataset table
%
%   Name-value options
%     mode         "full" | "fullHT"                         ("full")
%     cacheDir     folder for cached results (required)
%     workDir      folder where input files are written     (tempdir/closureSearch)
%     chunkSize    tasks per parfor batch; the cache is saved after each
%                  batch so an interrupted search resumes   (48)
%     useParallel  use the current/new process pool         (true)
%     nWorkers     pool size if a pool must be created      (6)
%     retryErrors  re-run cached records that errored       (false)
%     verbose      print progress                           (true)
%
%   R is an nConfig x nRun struct array of records (csEmptyRecord).
%   A cached record satisfies a request when it was made with the same or
%   a more complete mode (fullHT > full), with csVersion() or later, and
%   for the same TestName as the dataset row (so a cache made from another
%   version of the dataset is never reused). The cache key covers only the
%   model and options values, not the data: bump csVersion or use a new
%   cacheDir after changing the dataset.
%
%   One cache file per configuration: <cacheDir>/<key>.mat holding the
%   configuration (cfg) and a 1 x nDatasetRows cell of records (recs).

arguments
    configs struct
    runIdx (1,:) double
    alldata
    so.mode (1,1) string {mustBeMember(so.mode, ["full" "fullHT"])} = "full"
    so.cacheDir (1,1) string
    so.workDir (1,1) string = string(fullfile(tempdir, 'closureSearch'))
    so.chunkSize (1,1) double {mustBePositive, mustBeInteger} = 48
    so.useParallel (1,1) logical = true
    so.nWorkers (1,1) double {mustBePositive, mustBeInteger} = 6
    so.retryErrors (1,1) logical = false
    so.verbose (1,1) logical = true
end

modeRank = @(m) max([0, find(m == ["full" "fullHT"], 1)]);
need = modeRank(so.mode);
modeOK = @(m) modeRank(m) >= need;
nRunTotal = height(alldata.dataset);
names = string(alldata.dataset.TestName);

if ~isfolder(so.cacheDir), mkdir(so.cacheDir); end
if ~isfolder(so.workDir),  mkdir(so.workDir);  end

nC = numel(configs);
nR = numel(runIdx);
template = csEmptyRecord();
R = repmat(template, nC, nR);

% ---- load cache, list missing tasks
cache = cell(nC, 1);
tasks = zeros(0, 2);
for c = 1:nC
    cache{c} = loadCache(so.cacheDir, configs(c), nRunTotal);
    for r = 1:nR
        rec = cache{c}{runIdx(r)};
        usable = ~isempty(rec) && isfield(rec, 'version') && rec.version >= csVersion() && ...
                 modeOK(rec.mode) && string(rec.TestName) == names(runIdx(r)) && ...
                 ~(so.retryErrors && rec.status == "error");
        if usable
            R(c, r) = csConformRecord(rec, template);
        else
            tasks(end+1, :) = [c r]; %#ok<AGROW>
        end
    end
end

nTask = size(tasks, 1);
if so.verbose
    fprintf('\ncsRun [%s]: %d configs x %d runs = %d cases, %d cached, %d to run\n', ...
        so.mode, nC, nR, nC*nR, nC*nR - nTask, nTask);
end
if nTask == 0
    return
end

% ---- parallel pool
M = 0;
if so.useParallel
    pool = gcp('nocreate');
    if isempty(pool)
        pool = parpool("Processes", so.nWorkers);
    end
    M = pool.NumWorkers;
end

% ---- run in chunks
mode    = so.mode;
workDir = char(so.workDir);
tStart  = tic;
nDone   = 0;
for c0 = 1:so.chunkSize:nTask
    ch = c0:min(c0 + so.chunkSize - 1, nTask);
    n  = numel(ch);
    optsT = cell(1, n);
    entT  = cell(1, n);
    runT  = zeros(1, n);
    for t = 1:n
        optsT{t} = configs(tasks(ch(t), 1)).opts;
        runT(t)  = runIdx(tasks(ch(t), 2));
        entT{t}  = alldata.dataset(runT(t), :);
    end

    out = cell(1, n);
    parfor (t = 1:n, M)
        out{t} = csRunOne(optsT{t}, entT{t}, runT(t), mode, workDir);
    end

    dirty = false(nC, 1);
    for t = 1:n
        c = tasks(ch(t), 1);
        r = tasks(ch(t), 2);
        R(c, r) = csConformRecord(out{t}, template);
        cache{c}{runIdx(r)} = out{t};
        dirty(c) = true;
    end
    for c = find(dirty).'
        saveCache(so.cacheDir, configs(c), cache{c});
    end

    nDone = nDone + n;
    if so.verbose
        el = toc(tStart);
        st = string(cellfun(@(x) x.status, out, 'UniformOutput', false));
        fprintf('  %4d/%d cases | %s elapsed | ~%s left | this batch: %d ok, %d not converged, %d errors\n', ...
            nDone, nTask, fmtTime(el), fmtTime(el/nDone*(nTask - nDone)), ...
            nnz(st == "ok"), nnz(st == "notconverged"), nnz(st == "error"));
    end
end
end

% ------------------------------------------------------------------------
function recs = loadCache(cacheDir, cfg, nRunTotal)
f = fullfile(cacheDir, cfg.key + ".mat");
recs = cell(1, nRunTotal);
if isfile(f)
    S = load(f, 'recs');
    recs(1:numel(S.recs)) = S.recs;
end
end

function saveCache(cacheDir, cfg, recs) %#ok<INUSD>
f = fullfile(cacheDir, cfg.key + ".mat");
tmp = fullfile(cacheDir, cfg.key + ".tmp.mat");
save(tmp, 'cfg', 'recs');
movefile(tmp, f, 'f');
end

function s = fmtTime(sec)
if ~isfinite(sec), s = "?"; return; end
s = string(duration(0, 0, round(sec), 'Format', 'hh:mm:ss'));
end

