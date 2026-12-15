function [data, failed] = csRebuild(cfg, runIdx, alldata, workDir)
%CSREBUILD Re-run one configuration as Obstruction objects with full results.
%   [data, failed] = csRebuild(cfg, runIdx, alldata, workDir)
%
%   Returns Obstruction objects (with .results, wall HT included) for the
%   runs that converged, so the existing plotting methods work as in
%   projects/Obstruction.m:
%       data.plotPreObsThickness('Obstruction');
%       data.plotDryoutLocation('Obstruction');
%   failed lists the TestNames that errored or did not converge
%   (runCase throws in solveWallHT when the solve did not converge).

if nargin < 4, workDir = string(fullfile(tempdir, 'closureSearch')); end
if ~isfolder(workDir), mkdir(workDir); end
opts = cfg.opts;
n = numel(runIdx);
ent = cell(1, n);
for i = 1:n
    ent{i} = alldata.dataset(runIdx(i), :);
end
wd  = char(workDir);
% Sliced object array, as in projects/Obstruction.m: returning the solved
% objects through a cell array failed to deserialize on the client (the
% solver holds Python/CoolProp objects that cannot be transferred).
parfor i = 1:n
    data(i) = runOne(opts, ent{i}, runIdx(i), wd);
end
ok = false(1, n);
for i = 1:n
    ok(i) = ~isempty(data(i).results) && isprop(data(i).results, 'STATE') && ...
            data(i).results.STATE == Solvers.SolverState.SOLVEDCONVERGED;
end
data = data(ok);
failed = string(cellfun(@(e) string(e.TestName), ent(~ok), 'UniformOutput', false));
if ~isempty(failed)
    fprintf('csRebuild: %d run(s) failed or did not converge: %s\n', numel(failed), strjoin(failed, ', '));
end
end

function d = runOne(opts, entry, runIdx, workDir)
oldDir = cd(workDir);
c1 = onCleanup(@() cd(oldDir)); %#ok<NASGU>
ws = warning('off', 'all');
c2 = onCleanup(@() warning(ws)); %#ok<NASGU>
d = Obstruction.Obstruction(runIdx, 'isLightWeight', true, 'lightWeightEntryData', entry);
d.entryID = sprintf('cs-p%d', feature('getpid'));
d.makeInputFiles(opts);
try
    evalc("d.runCase('Obstruction', 'inputSetOpts', {'overwriteSessionFiles', true, 'LOGMODE', 'NONE'}, 'saveResultsToFile', false)");
catch
end
end
