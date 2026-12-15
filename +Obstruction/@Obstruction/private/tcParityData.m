function T = tcParityData(data, quantity, filterOutliers)
%TCPARITYDATA Measured vs simulated values at each thermocouple location.
%   T = tcParityData(data, quantity, filterOutliers) returns a table with
%   one row per run and thermocouple:
%     TestName, TC, Z, Measured, Predicted
%
%   quantity
%     "temperature"  Measured: entryData.Temps [C]
%                    Predicted: results.htSolution.centerTemp [C] (from
%                    ObstructionSolver.solveWallHT, run by runCase)
%     "wakewidth"    Measured: entryData.DryWakeWidth [m]
%                    Predicted: results.DRYWAKEW [m]
%
%   Simulated values are given per axial node behind the obstruction; they
%   are linearly interpolated to each thermocouple's position
%   (entryData.TempMeasZLocation, absolute z from the channel inlet, the
%   same reference as the solver's Z).
%
%   filterOutliers applies the image-review exclusions from HTModelEvalFull.m:
%     1. runs in fullExclude are removed entirely
%     2. TCs listed in tcExclude are removed
%   Unlike HTModelEvalFull.m, points with a measured wake width of zero are
%   kept: they show where the model predicts a dry wake but none was
%   measured. Predictions are removed wherever the measurement was removed.

% Exclusions after image review (same lists as HTModelEvalFull.m). They were
% made for the large-obstruction runs, now named PARAMxx_yy_L; no small-
% obstruction (_S) runs are excluded.
fullExclude = {'PARAM07_03_L', 'PARAM07_04_L', 'PARAM08_02_L', 'PARAM10_02_L', ...
               'PARAM15_02_L', 'PARAM13_02_L', 'PARAM11_04_L', 'PARAM12_03_L', ...
               'PARAM06_04_L'};
tcExclude = {'PARAM05_04_L', 5; ...
             'PARAM03_03_L', 2; ...
             'PARAM09_02_L', [1, 2]; ...
             'PARAM12_04_L', [1, 2, 3]};
normName = @(s) upper(erase(string(s), "_"));

TestName = strings(0, 1);
TC = zeros(0, 1);
Z = zeros(0, 1);
Measured = zeros(0, 1);
Predicted = zeros(0, 1);

for k = 1:numel(data)
    e = data(k).entryData;
    name = string(e.TestName);
    zTC = e.TempMeasZLocation(:).';                                        % [m] absolute TC positions
    measTemp = e.Temps(:).';
    measWake = e.DryWakeWidth(:).';
    nTC = numel(zTC);

    pred = getPredicted(data(k), quantity, zTC, name);

    if quantity == "temperature"
        meas = measTemp;
    else
        meas = measWake;
    end

    if filterOutliers
        keep = true(1, nTC);
        if any(normName(fullExclude) == normName(name))                    % Rule 1
            keep(:) = false;
        end
        for r = 1:size(tcExclude, 1)                                       % Rule 2
            if normName(tcExclude{r, 1}) == normName(name)
                idx = tcExclude{r, 2};
                keep(idx(idx <= nTC)) = false;
            end
        end
        meas(~keep) = NaN;
        pred(~keep) = NaN;
    end

    TestName = [TestName; repmat(name, nTC, 1)]; %#ok<AGROW>
    TC = [TC; (1:nTC).']; %#ok<AGROW>
    Z = [Z; zTC.']; %#ok<AGROW>
    Measured = [Measured; meas.']; %#ok<AGROW>
    Predicted = [Predicted; pred.']; %#ok<AGROW>
end

T = table(TestName, TC, Z, Measured, Predicted);
end


function pred = getPredicted(dataItem, quantity, zTC, name)
%GETPREDICTED Simulated value interpolated to the TC locations (NaN if unavailable).
pred = nan(size(zTC));
try
    obsSolver = dataItem.results;
    zNode = obsSolver.solutionSets(3).solver.Z(:);                         % [m] absolute positions of the wake nodes
    if quantity == "temperature"
        if isempty(obsSolver.htSolution) || ~isfield(obsSolver.htSolution, 'centerTemp')
            error('Wall heat transfer solution not found (run solveWallHT).');
        end
        values = obsSolver.htSolution.centerTemp;                          % [C] centerline wall temperature
    else
        values = obsSolver.DRYWAKEW;                                       % [m] dry wake width
    end
    pred = interp1(zNode, values(:), zTC, 'linear', NaN);
catch err
    warning('tcParityData:noPrediction', ...
            'Could not get simulated %s for %s: %s', quantity, name, err.message);
end
end
