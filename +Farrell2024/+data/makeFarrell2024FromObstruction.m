function makeFarrell2024FromObstruction(xmlPath, opts)
%MAKEFARRELL2024FROMOBSTRUCTION Build the Farrell2024 pre-obstruction XML from the Obstruction data.
%   makeFarrell2024FromObstruction()
%   makeFarrell2024FromObstruction(xmlPath, exclude=[...])
%
%   Single source of truth: the Obstruction Excel sheet.
%     1. +Obstruction/+data/convertExcelToXml   Excel -> +Obstruction/+src/Obstruction.xml
%     2. this function                          Obstruction.xml -> +Farrell2024/+src/Farrell2024.xml
%
%   Each Farrell2024 case is the Obstruction case cut at the upstream film
%   measurement location:
%     Length    = obstruction center + PreObsFTZLocation
%                 (center = obsRLocation(1) * Length, PreObsFTZLocation < 0)
%     Power     = Obstruction Power * Length_pre / Length  (uniform heating)
%     WallMesh  = [Length_pre/2 Length_pre/2], WallPower as in Obstruction
%     MeasuredFilmThickness = PreObsFilmThickness
%     obs* fields copied so Dataset.makeInputFiles can write its
%     obstruction file (the three-field solve does not read it)
%   Pressure, inlet enthalpy, mass flow, flow area, perimeter, heat flux and
%   inlet quality are copied unchanged.
%
%   exclude  TestNames left out (default: runs whose upstream film the
%            experimenter filtered as suspect).

arguments
    xmlPath {mustBeTextScalar} = fullfile(fileparts(fileparts(mfilename('fullpath'))), '+src', 'Farrell2024.xml')
    opts.exclude (1,:) string = ["PARAM01_01" "PARAM01_02" "PARAM01_03" "PARAM01_04" "PARAM07_03"]
end

O = Obstruction.Obstruction().dataset;
keep = ~ismember(string(O.TestName), opts.exclude);
O = O(keep, :);

L = {'<?xml version=''1.0'' encoding=''utf-8''?>', '<struct>'};
for i = 1:height(O)
    r = O(i, :);
    rloc = r.obsRLocation; if iscell(rloc), rloc = rloc{1}; end
    zc   = rloc(1) * r.Length;
    Lpre = zc + r.PreObsFTZLocation;
    assert(Lpre > 0 && Lpre < r.Length, 'Bad pre-obstruction length for %s', string(r.TestName));
    wp = r.WallPower; if iscell(wp), wp = wp{1}; end

    L{end+1} = '    <dataset>'; %#ok<AGROW>
    L = [L, el('TestID', i), el('ParamName', r.ParamName), el('TestName', r.TestName), ...
         el('MassFlow', r.MassFlow), el('MassFlux', r.MassFlux), el('InletEnthalpy', r.InletEnthalpy), ...
         el('InletQuality', r.InletQuality), el('HeatFlux', r.HeatFlux), ...
         el('Power', r.Power * Lpre / r.Length), el('Pressure', r.Pressure), el('Length', Lpre), ...
         el('Area', r.Area), el('Perimeter', r.Perimeter), ...
         el('WallMesh', Lpre/2), el('WallMesh', Lpre/2), el('WallPower', wp(1)), el('WallPower', wp(end)), ...
         el('Fluid', r.Fluid), el('MeasuredFilmThickness', r.PreObsFilmThickness), ...
         el('obsWall', r.obsWall), el('obsShape', r.obsShape), el('obsDiameter', r.obsDiameter), ...
         el('obsRLocation', rloc(1)), el('obsRLocation', rloc(end))]; %#ok<AGROW>
    L{end+1} = '    </dataset>'; %#ok<AGROW>
end
L{end+1} = '</struct>';

fid = fopen(xmlPath, 'w', 'n', 'UTF-8');
c = onCleanup(@() fclose(fid));
fprintf(fid, '%s\n', L{:});
fprintf('Wrote %d cases to %s\n', height(O), xmlPath);
end

function line = el(name, v)
if iscell(v), v = v{1}; end
if isnumeric(v) || islogical(v)
    s = sprintf('%.10g', v);
else
    s = char(string(v));
end
line = {sprintf('        <%s>%s</%s>', name, s, name)};
end
