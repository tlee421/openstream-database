function rec = csRunOne(opts, entry, runIdx, mode, workDir)
%CSRUNONE Run one obstruction case with one closure set.
%   rec = csRunOne(opts, entry, runIdx, mode, workDir)
%
%   Every stage of the search uses the full ObstructionSolver.solve, the
%   same solver as projects/Obstruction.m, so solver changes are always
%   picked up (there is no separate pre-obstruction or upstream-only path).
%
%   mode
%     "full"      ObstructionSolver.solve (all three segments).
%     "fullHT"    full solve plus solveWallHT when the solve converged.
%
%   Input files go to workDir/+Obstruction/+inputs/case-cs-p<PID>, one
%   folder per MATLAB process, so parallel workers never share a folder.
%   Errors are caught and returned in rec.status / rec.message.

rec = csEmptyRecord();
rec.runIdx   = runIdx;
rec.TestName = string(entry.TestName);
rec.mode     = string(mode);
t0 = tic;

oldDir = cd(workDir);
restoreDir = onCleanup(@() cd(oldDir)); %#ok<NASGU>
ws = warning('off', 'all');
restoreWarn = onCleanup(@() warning(ws)); %#ok<NASGU>

try
    d = Obstruction.Obstruction(runIdx, 'isLightWeight', true, 'lightWeightEntryData', entry);
    d.entryID = sprintf('cs-p%d', feature('getpid'));
    d.makeInputFiles(opts);

    inputSet = Inputs.InputSet('overwriteSessionFiles', true, 'LOGMODE', 'NONE', ...
        modelFilePath    = d.modelFilePath,    modelID    = d.modelID, ...
        optionsFilePath  = d.optionsFilePath,  optionsID  = d.optionsID, ...
        geometryFilePath = d.geometryFilePath, geometryID = d.geometryID, ...
        obsFilePath      = d.obsFilePath,      obsID      = d.obsID, ...
        bcFilePath       = d.bcFilePath, ...
        sessionParentDir = d.caseFolderPaths.results);

    s = Solvers.Obstruction.ObstructionSolver(inputSet, 'THREEFIELD');
    evalc('s.solve();');
    rec.segState = arrayfun(@(x) string(x.solver.STATE), s.solutionSets(:).');
    rec.mixState = string(s.solutionSets(1).solver.mixSolver.STATE);
    if mode == "fullHT" && s.STATE == Solvers.SolverState.SOLVEDCONVERGED
        evalc('s.solveWallHT();');
    end
    rec = csExtract(rec, s, s.solutionSets(1).solver, entry, mode);

    okStates = ["SOLVEDCONVERGED" "INITIALSTEPCONVERGED"];
    if rec.status == ""
        if all(ismember(rec.segState, okStates))
            rec.status = "ok";
        else
            rec.status = "notconverged";
        end
    end
catch err
    rec.status  = "error";
    rec.message = string(err.identifier) + ": " + string(err.message);
end
rec.runtime = toc(t0);
end
