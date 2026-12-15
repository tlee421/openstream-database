function [thick, thickHH, zUsed] = filmThicknessAt(dataItem, where)
%FILMTHICKNESSAT Predicted film thickness at the measurement location [m].
%   [thick, thickHH, zUsed] = filmThicknessAt(dataItem, "pre")
%   [thick, thickHH, zUsed] = filmThicknessAt(dataItem, "post")
%
%   where = "pre":  three-field film of the pre-obstruction segment
%                   (solutionSets(1)), obstructed wall
%   where = "post": film of the post-obstruction segment (solutionSets(3)),
%                   wake track (obstructed wall + 1)
%
%   The measurement location comes from the dataset entry:
%     PreObsFTMeasZLocation / PostObsFTMeasZLocation
%   absolute axial position from the channel inlet [m], the same reference
%   as the solver's Z. The prediction is linearly interpolated to that
%   location. A location outside the solved segment gives NaN.
%
%   If the entry has no location field (other datasets), the end of the
%   pre-obstruction segment, or the 3rd node of the post-obstruction
%   segment, is used.
%
%   thickHH is the Henstock & Hanratty thickness at the same location.
%   zUsed is the location used (absolute z) [m].

thick = NaN; thickHH = NaN; zUsed = NaN;
if isempty(dataItem.results)
    return
end
s = dataItem.results;
e = dataItem.entryData;
wall = entryValue(e, 'obsWall');
if ~isfinite(wall), wall = 1; end

if where == "pre"
    seg = s.solutionSets(1).solver;
    film = seg.film(end);
    field = 'PreObsFTMeasZLocation';
else
    seg = s.solutionSets(3).solver;
    film = seg.film(end);
    wall = wall + 1;
    field = 'PostObsFTMeasZLocation';
end

th = film.THICK;
try
    thHH = film.THICKHH;
catch
    thHH = nan(size(th));
end
z = seg.Z(:);                                                              % [m] absolute axial position

zMeas = entryValue(e, field);
if isfinite(zMeas)
    thick   = interp1(z, th(:, wall),   zMeas, 'linear', NaN);
    thickHH = interp1(z, thHH(:, wall), zMeas, 'linear', NaN);
    zUsed   = zMeas;
    if isnan(thick)
        warning('Obstruction:ftLocationOutside', ...
            '%s: %s = %.4g m is outside the solved segment [%.4g, %.4g] m.', ...
            string(e.TestName), field, zMeas, min(z), max(z));
    end
else
    warning('Obstruction:noFTLocation', ...
        'No %s in the dataset entry; using a fixed node.', field);
    if where == "pre"
        k = numel(z);
    else
        k = min(3, numel(z));
    end
    thick   = th(k, wall);
    thickHH = thHH(k, wall);
    zUsed   = z(k);
end
end

function v = entryValue(e, name)
% Numeric value of a field of entryData (table row or struct); NaN if absent.
v = NaN;
if istable(e)
    if ~any(strcmp(e.Properties.VariableNames, name)), return; end
    x = e.(name);
elseif isstruct(e)
    if ~isfield(e, name), return; end
    x = e.(name);
else
    return
end
if iscell(x), x = x{1}; end
if isstring(x) || ischar(x), x = str2double(x); end
v = double(x(1));
end
