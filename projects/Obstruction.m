% Evaluate the upstream film thickness, downstream film thickness, dryout location, dry wake width, and wall temperature response predicted by the two-track solver and
% compared to Farell2024 obstructed annular flow dataset 
% Data: +Obstruction/+data/Obstructed_Annular_Flow_Data.xlsx ("Joes Data"), small (1.25 mm, *_S) and
% large (2.5 mm, *_L) obstructions. Measurement locations are absolute z from the channel inlet (see +Obstruction/README.md).

% openstream and openstream-database must be in the MATLAB search path

clear variables
%close all;

%solver = 'Mixture';
solver = 'Obstruction';

% Initialize
import Obstruction.*
alldata = Obstruction();  % Load all data first

% Run selection: obstruction size to simulate
obsSize = "L";                                                             % "L" = large (2.5 mm, *_L runs), "S" = small (1.25 mm, *_S runs), "all" = both

TestName = string(alldata.dataset.TestName);                               % Available test names (one per dataset row)
if obsSize == "all"
    runs = 1:numel(TestName);
else
    runs = find(endsWith(TestName, "_" + obsSize)).';                      % Dataset rows of the selected obstruction size
end
fprintf('Running %d of %d runs (obstruction size: %s)\n', numel(runs), numel(TestName), obsSize);

% Input models and options
opts = alldata.inputOptions();                                             % Initilize input options structure

%----Specify Closure Relations-----

%General Model Options
opts.model.NNODES = 105;                                                   % Number of axial intervals along the full channel (NNODES+1 nodes; sets the node spacing, the pre-obstruction segment gets ~0.8*NNODES)
opts.model.NNODESWAKE = 51;                                                % Number of axial nodes in the post-obstruction (wake) segment. 0 = same node spacing as the rest of the channel

% Mixture Model
opts.model.VOID = "SLIP";                                                  % Void fraction model
opts.model.SLIP = 1.0;                                                     % Slip ratio 
opts.model.TPFM = "SLIP";                                                  % Two-phase multiplier model           

% Three Field Model
opts.model.OAFENTRAINED  = 'EQUILIBRIUM';                                  % Entrained model at onset of annular flow
opts.model.OAFDROPRATIO  =  0.001;                                         % Ratio of Drops to film at OAF
opts.model.DEPOSITION    = 'OKAWA';                                        % Drop deposition model
opts.model.ENTRAINMENT   = 'OKAWARD';                                      % Film entrainment model
%opts.model.OKAWACOEFS    = [320 0 0.0310 2.3 0.0675 1 0.2950 0.5];
opts.model.MOMENTFILM    = 'ALGEBRAIC';                                    % Film momentum conservation model
opts.model.THINFILMFRIC  = 'TRACE';                                        % Thin film wall friction model
opts.model.THINFILMTHICK = 5E-6;                                           % Minimum Film Thickness
opts.model.VAPORFRIC = 'WALLISTHICK';                                      % Interfacial friction factor model
opts.model.OAFTRANSITION = [0.1 -0.1];                                     % Onset of annular flow transition smoothing coefficients
opts.model.FWLAM = 16;                                                     % Laminar film wall friction factor model  

% Obstruction Model
opts.model.OBSWSPLIT = 'BASEFILM';                                         % Mass division model at the obstruction
opts.model.OBSWSPLITCOEF = 0.53;                                           % Scalar value for film mass division at the obstruction
opts.model.VELPROFILE = 'UNIFORM';                                         % Film velocity profile used to compute mass flow rate of basefilm in OBSWSPLIT
opts.model.WAKEWIDTH = 'LARGEOBS';                                         % Wake width model
opts.model.BASEYPLUS = 10;                                                  % Base film Y plus, used for HTC calc
opts.model.MNODEHT = 125;                                                  % Number of nodes in HT model in lateral direction
opts.model.NNODEHT = 125;                                                  % Number of nodes in HT model in the wall normal direction
opts.model.FILMCROSSFLOW = 'NONE';                                         % Film crossflow model
opts.model.KWALL= 1.2;                                                     % Thermal conductivity of wall
opts.model.DRYWAKEWIDTH= 'EMPIRICAL';                                      % Dry wake width model
opts.model.WLDRY= 1E-4;                                                    % Mass flow per unit perimeter that dryout occurs at 

% Specify convergence options
opts.options.RELAXUF = 0.1;                                                % Velocity point iteration relaxation factor 
opts.options.ERRORWF = 1E-8;                                               % IMPORTANT: need to reduce film mass point iteration convergence tolerance to capture wake dryout 

% 'LOGMODE': NONE, LOGTOCONSOLEONLY, LOGTOFILEONLY, BOTH
inputSetOpts = {'overwriteSessionFiles', true, 'LOGMODE', 'NONE'};
%inputSetOpts = {'overwriteSessionFiles', true, 'LOGMODE', 'NONE'};
saveResultsToFile = false;

% Assign lightweight entryData to array first to avoid broadcasting alldata
for i = length(runs):-1:1
    entryData{i} = alldata.dataset(runs(i),:);
end

if isempty(gcp('nocreate'))                                                %Create parallel pool of workers for faster run execution
    parpool("Processes", 6);
end

tic                                                                        % start timing the runs
parfor i = 1:length(runs)
    
    % Initialize
    data(i) = Obstruction(runs(i),'isLightWeight',true,'lightWeightEntryData',entryData{i});
    data(i).makeInputFiles(opts);
    
    % Run case
    warning('off','all')
    data(i).runCase(solver,'inputSetOpts',inputSetOpts,'saveResultsToFile',saveResultsToFile);
    warning('on','all')
end

toc                                                                        % measure elapsed time 

% Convergence checks
[mixnoconv,filmnoconv] = data.checkConvergence();                          % Check run convergence

% Only plot converged runs
notConverged = union(mixnoconv, filmnoconv);                               % Indexes of runs that did not converge
dataConv = data(setdiff(1:numel(data), notConverged));                     % Converged runs only
if ~isempty(notConverged)
    excludedNames = arrayfun(@(x) string(x.entryData.TestName), data(notConverged));
    fprintf('Excluding %d non-converged run(s) from figures: %s\n\n', ...
            numel(notConverged), strjoin(excludedNames, ', '));
end

%%
% Figures

%Pre and Post Obstruction Film Thickness
dataConv.plotPreObsThickness(solver);                                      % Pre-obstruction film thickness
dataConv.plotPostObsThickness(solver);                                     % Post-obstruction film thickness
%dataConv.plotFiltered(solver,'MassFlux',155,'lessThan');                  % Plot the pre and post obstruction film thickness with a filer applied

%Plot Dryout Location Parity
dataConv.plotDryoutLocation(solver);                                       % Plot dryout location parity, see function info for filtering options

%Plot Wall Temperature Parity
dataConv.plotWallTempParity(solver);                                       % Plot centerline wall temp parity, see function info for filtering options

%Plot Dry Wake Width Parity
dataConv.plotDryWakeWidthParity(solver);                                   % Plot dry wake width parity, see function info for filtering options