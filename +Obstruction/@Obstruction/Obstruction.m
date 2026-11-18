classdef Obstruction < Dataset
    %FARRELL2024
    
    methods
        
        function addPath(data)
        %ADDPATH Add path to database
        
            data.name = 'Obstruction';                                  % Name of package
            data.path = ['+' data.name '/+src/Obstruction.xml'];        % Path to data file
        end
        plotPreObsThickness(data, solver, param, tunit,keep)
        plotPostObsThickness(data, solver, param, tunit,keep)
        summary = plotDryoutLocation(data, solver, range)
        T = plotWallTempParity(data, solver, range, opts)
        T = plotDryWakeWidthParity(data, solver, range, opts)
        
        function objFiltered = filterBy(obj, param, cutoff, setBoolean)
        % FILTERBY Return the subset of objects meeting a criterion on entryData.
        %
        %   sub = data.filterBy('Power', 0, 'equal');
        %   sub = data.filterBy('Power', 0, 'greaterThan');
        %   sub = data.filterBy('Power', 50, 'lessThan');

            if nargin < 4
                setBoolean = 'equal';
            end

            % Resolve parameter name (case-insensitive: 'power' finds 'Power')
            fieldNames = fieldnames(obj(1).entryData);
            matchIdx   = find(strcmpi(fieldNames, param), 1);
            if isempty(matchIdx)
                error('Parameter "%s" not found in entryData. Available: %s', ...
                      param, strjoin(fieldNames', ', '));
            end
            paramField = fieldNames{matchIdx};

            % Extract values from every object in the array
            paramValues = arrayfun(@(o) o.entryData.(paramField), obj);

            switch lower(setBoolean)
                case 'equal'
                    keepIdx = paramValues == cutoff;
                case 'greaterthan'
                    keepIdx = paramValues > cutoff;
                case 'lessthan'
                    keepIdx = paramValues < cutoff;
                otherwise
                    error('setBoolean must be ''equal'', ''greaterThan'', or ''lessThan''.');
            end

            objFiltered = obj(keepIdx);
        end

        function objFiltered = plotFiltered(obj, solver, param, cutoff, setBoolean)
        % PLOTFILTERED Filter by a parameter, then plot pre/post obstruction thickness.
        %
        %   data.plotFiltered(solver, 'Power', 0, 'equal');

            objFiltered = obj.filterBy(param, cutoff, setBoolean);

            if ~isempty(objFiltered)
                fprintf('Plotting %d of %d cases where %s %s %g.\n', ...
                        numel(objFiltered), numel(obj), param, setBoolean, cutoff);
                objFiltered.plotPreObsThickness(solver);
                objFiltered.plotPostObsThickness(solver);
            else
                fprintf('No cases found where %s %s %g.\n', param, setBoolean, cutoff);
            end
        end
    end

end