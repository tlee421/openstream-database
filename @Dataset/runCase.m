function runCase(data, solver, opts)
%RUNCASE Run Case
%   Detailed explanation goes here

arguments
   data
   solver (1,:) char {mustBeMember(solver,{'Mixture','TwoFluid','ThreeField','FourField', 'Obstruction'})} = 'Mixture';
   opts.inputSetOpts                                                                        = {'overwriteSessionFiles', true, 'LOGMODE', 'BOTH'}; % Options for InputSet
   opts.saveResultsToFile                                                                   = true;
   opts.obsSolver                                                                           = 'THREEFIELD'; %Solver to be used when obstruction solver is used
end

    % Create input files if folder paths are empty
    if isempty(data.caseFolderPaths)
        data.makeInputFiles();
    end

    % Initiate solver
    if strcmp(solver,'Obstruction')                                        % Check if solver is obstruction, if it is we need to initialize the solver a little bit differently
        inputSet = Inputs.InputSet( ...
            opts.inputSetOpts{:}, ...
            modelFilePath    = data.modelFilePath,      modelID    = data.modelID, ...
            optionsFilePath  = data.optionsFilePath,    optionsID  = data.optionsID, ...
            geometryFilePath = data.geometryFilePath,   geometryID = data.geometryID, ...
            obsFilePath = data.obsFilePath, obsID = data.obsID,...
            bcFilePath       = data.bcFilePath, ...
            sessionParentDir = data.caseFolderPaths.results);                          % Creat InputSet Object 

        tpsolver = Solvers.(solver).([solver 'Solver'])(inputSet, opts.obsSolver);     % Initialize obs solver. Notice extra argument opts.obsSolver
    else
        inputSet = Inputs.InputSet( ...
            opts.inputSetOpts{:}, ...
            modelFilePath    = data.modelFilePath,      modelID    = data.modelID, ...
            optionsFilePath  = data.optionsFilePath,    optionsID  = data.optionsID, ...
            geometryFilePath = data.geometryFilePath,   geometryID = data.geometryID, ...
            bcFilePath       = data.bcFilePath, ...
            sessionParentDir = data.caseFolderPaths.results);                          % Creat InputSet Object for normal test run
        
        tpsolver = Solvers.(solver).([solver 'Solver'])(inputSet);         % Standard method for initializing solver
    end

    % Solve 
    tpsolver.solve();
    if strcmp(solver,'Obstruction')
        tpsolver.solveWallHT();                                            %If solver is an obstruction then also run the wall HT solver after 
    end       
    

    % Save results
    if opts.saveResultsToFile
        if ~isfolder(tpsolver.inputSet.session.directory)
            tpsolver.inputSet.session.makeSessionDirectory();
        end
        tpsolver.saveResults(saveFormat="MAT");
    end

    % Return results
    data.results = tpsolver;

end
