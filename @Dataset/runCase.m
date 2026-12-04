function runCase(data, solver, opts)
%RUNCASE Run Case
%   data.runCase(solver, ...) builds the InputSet from the case input
%   files, runs the solver and stores it in data.results.
%
%   With opts.continueOnError = true (default) an error in the solver does
%   not stop the calling script (e.g. a parfor over many runs): the error
%   message is stored in data.runError, data.results is left empty and the
%   run is reported as failed by checkConvergence. Set it to false to
%   rethrow the error instead.
%
%   For the obstruction solver the wall heat transfer is solved after the
%   hydrodynamics, only if the obstruction solver converged.

arguments
   data
   solver (1,:) char {mustBeMember(solver,{'Mixture','TwoFluid','ThreeField','FourField', 'Obstruction'})} = 'Mixture';
   opts.inputSetOpts                                                                        = {'overwriteSessionFiles', true, 'LOGMODE', 'BOTH'}; % Options for InputSet
   opts.saveResultsToFile                                                                   = true;
   opts.obsSolver                                                                           = 'THREEFIELD'; %Solver to be used when obstruction solver is used
   opts.continueOnError (1,1) logical                                                       = true;         % Store the error and continue instead of rethrowing
end

    % Create input files if folder paths are empty
    if isempty(data.caseFolderPaths)
        data.makeInputFiles();
    end

    data.results = [];
    data.runError = "";

    try
        % Initiate solver
        if strcmp(solver,'Obstruction')                                    % Obstruction solver: also needs the obstruction input file
            if ~isfile(data.obsFilePath)
                error('Dataset:runCase:noObstruction', ...
                    'No obstruction input file for this case (%s). The dataset entry has no obstruction data and opts.obstruction is empty.', data.obsFilePath);
            end
            inputSet = Inputs.InputSet( ...
                opts.inputSetOpts{:}, ...
                modelFilePath    = data.modelFilePath,      modelID    = data.modelID, ...
                optionsFilePath  = data.optionsFilePath,    optionsID  = data.optionsID, ...
                geometryFilePath = data.geometryFilePath,   geometryID = data.geometryID, ...
                obsFilePath      = data.obsFilePath,        obsIDs     = data.obsID, ...
                bcFilePath       = data.bcFilePath, ...
                sessionParentDir = data.caseFolderPaths.results);                      % Create InputSet Object

            tpsolver = Solvers.(solver).([solver 'Solver'])(inputSet, opts.obsSolver); % Initialize obs solver. Notice extra argument opts.obsSolver
        else
            inputSet = Inputs.InputSet( ...
                opts.inputSetOpts{:}, ...
                modelFilePath    = data.modelFilePath,      modelID    = data.modelID, ...
                optionsFilePath  = data.optionsFilePath,    optionsID  = data.optionsID, ...
                geometryFilePath = data.geometryFilePath,   geometryID = data.geometryID, ...
                bcFilePath       = data.bcFilePath, ...
                sessionParentDir = data.caseFolderPaths.results);                      % Create InputSet Object for normal test run

            tpsolver = Solvers.(solver).([solver 'Solver'])(inputSet);     % Standard method for initializing solver
        end

        % Solve
        tpsolver.solve();
        if strcmp(solver,'Obstruction')
            if tpsolver.STATE == Solvers.SolverState.SOLVEDCONVERGED
                tpsolver.solveWallHT();                                    % Wall heat transfer behind the obstruction
            else
                fprintf('%s: obstruction solver not converged, wall heat transfer not solved\n', caseName(data));
            end
        end

        % Save results
        if opts.saveResultsToFile
            session = tpsolver.inputSet(1).session;
            if ~isfolder(session.directory)
                session.makeSessionDirectory();
            end
            if ismethod(tpsolver, 'saveResults')
                tpsolver.saveResults(saveFormat="MAT");                    % Obstruction solver: results struct
            else
                tpsolver.save(showpath=false);                             % Other solvers: solver object
            end
        end

    catch err
        if ~opts.continueOnError
            rethrow(err);
        end
        data.runError = string(err.message);
        % fprintf (not warning): calling scripts often turn warnings off
        fprintf(2, '%s: run failed: %s\n', caseName(data), err.message);
        return
    end

    % Return results
    data.results = tpsolver;

end

function name = caseName(data)
% Readable case name for messages
name = sprintf('case %s', string(data.entryID));
try
    name = sprintf('%s (%s)', name, string(data.entryData.TestName));
catch
end
end
