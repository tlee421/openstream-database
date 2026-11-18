function zCenter = obstructionCenter(obsSolver, Z)
%OBSTRUCTIONCENTER Axial position of the obstruction center [m].
%   zCenter = obstructionCenter(obsSolver, Z) returns the midpoint of the
%   obstruction's leading and trailing edges (ObstructionSolver.axialBounds,
%   the true positions before they are snapped to the node grid). The
%   thermocouple locations (entryData.MeasurementZLocation) are measured
%   from the obstruction center, so simulated distances behind the
%   obstruction are Z - zCenter.
%
%   Falls back to Z(1), the first node of the post-obstruction segment,
%   if the obstruction bounds are not available.

try
    bounds = obsSolver.axialBounds;                                        % [0, leading edge, trailing edge, LENGTH]
    zCenter = (bounds(2) + bounds(3)) / 2;                                 % [m] obstruction center
catch
    zCenter = Z(1);
end
end
