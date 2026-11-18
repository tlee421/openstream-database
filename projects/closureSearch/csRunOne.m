function rec = csRunOne(opts, entry, runIdx, mode, workDir)
%CSRUNONE Run one Farrell obstruction case with one closure set.
%   rec = csRunOne(opts, entry, runIdx, mode, workDir)
%
%   mode
%     "upstream"  mixture solve on the full channel plus the three-field
%                 solve of the pre-obstruction segment only. This repeats
%                 the first steps of ObstructionSolver.solve, so the
%                 pre-obstruction film is identical to a full solve (checked
%                 on PARAM01_03 and PARAM05_04). If ObstructionSolver.solve
%                 changes how segment 1 is set up, update this branch too.
%     "full"      full ObstructionSolver.solve (all three segments).
%     "fullHT"    full solve plus solveWallHT when the solve converged.
%     "pre"       Farrell2024 pre-obstruction case: three-field solve of a
%                 channel that ends at the upstream film measurement
%                 location (no obstruction solver). ENTRY is the Farrell2024
%                 row with PreObsFTZLocation added (csRun does this). The
%                 last node is placed at that location so csErrors compares
%                 it there. The measured (heated) wall is wall 1.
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
    if mode == "pre"
        rec = runPre(rec, opts, entry);
        rec.runtime = toc(t0);
        return
    end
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

    if mode == "upstream"
        mixU = Solvers.Mixture.MixtureSolver(s.originalInputset);
        evalc('mixU.solve();');
        b    = s.axialBoundIndices;
        mix1 = mixU.subset(b(1,1), diff(b(:,1)) + 1, "inputSet", s.inputSet(1));
        seg1 = Solvers.ThreeField.ThreeFieldSolver(s.inputSet(1), mix1);
        evalc('seg1.solve();');
        rec.segState = string(seg1.STATE);
        rec.mixState = string(mixU.STATE);
        rec = csExtract(rec, s, seg1, entry, mode);
    else
        evalc('s.solve();');
        rec.segState = arrayfun(@(x) string(x.solver.STATE), s.solutionSets(:).');
        rec.mixState = string(s.solutionSets(1).solver.mixSolver.STATE);
        if mode == "fullHT" && s.STATE == Solvers.SolverState.SOLVEDCONVERGED
            evalc('s.solveWallHT();');
        end
        rec = csExtract(rec, s, s.solutionSets(1).solver, entry, mode);
    end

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

% ------------------------------------------------------------------------
function rec = runPre(rec, opts, entry)
%RUNPRE Three-field solve of a Farrell2024 pre-obstruction case.
d = Farrell2024.Farrell2024(1, 'isLightWeight', true, 'lightWeightEntryData', entry);
d.entryID = sprintf('cs-pre-p%d', feature('getpid'));
d.makeInputFiles(opts);
inputSet = Inputs.InputSet('overwriteSessionFiles', true, 'LOGMODE', 'NONE', ...
    modelFilePath    = d.modelFilePath,    modelID    = d.modelID, ...
    optionsFilePath  = d.optionsFilePath,  optionsID  = d.optionsID, ...
    geometryFilePath = d.geometryFilePath, geometryID = d.geometryID, ...
    bcFilePath       = d.bcFilePath, ...
    sessionParentDir = d.caseFolderPaths.results);
seg = Solvers.ThreeField.ThreeFieldSolver(inputSet);
evalc('seg.solve();');
rec.segState = string(seg.STATE);
rec.mixState = string(seg.mixSolver.STATE);

w    = 1;                                                                  % heated (measured) wall
film = seg.film(end);
drop = seg.drop(end);
th   = film.THICK;  rec.FTpre   = th(end, w);
wl   = film.WL;     rec.WLpre   = wl(end, w);
u    = film.U;      rec.Upre    = u(end, w);
liqW = film.mix.liquid.W;
rec.Epre = drop.W(end) / liqW(end);
tw   = film.mix.TAUW; rec.TAUWpre = tw(end, min(w, size(tw, 2)));
Z    = seg.Z(:);
rec.zPre     = Z - Z(end) + entry.PreObsFTZLocation;                       % last node = measurement location
rec.thickPre = th(:, w);
try
    ti   = film.FVAPOR;   rec.TAUIpre = ti(end, w);
    thHH = film.THICKHH;  rec.FTpreHH = thHH(end, w);
    rec.thickPreHH = thHH(:, w);
catch err
    rec.message = strtrim(rec.message + " [diagnostic, not fatal] " + string(err.message));
end
if ismember(rec.segState, ["SOLVEDCONVERGED" "INITIALSTEPCONVERGED"])
    rec.status = "ok";
else
    rec.status = "notconverged";
end
end
