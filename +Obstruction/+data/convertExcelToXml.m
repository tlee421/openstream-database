function convertExcelToXml(excelPath, xmlPath, opts)
%CONVERTEXCELTOXML Convert the Farrell large-obstruction Excel data into Obstruction.xml.
%
%   Obstruction.data.convertExcelToXml()
%   Obstruction.data.convertExcelToXml(excelPath, xmlPath)
%   Obstruction.data.convertExcelToXml(DetectDryout=false)
%
%   Reads the first sheet of the workbook (header row 1, one test per row),
%   renames the columns to dataset field names (see fieldMap below) and
%   writes one <dataset> per row. Array columns written in Excel as
%   "[a b c]" become repeated XML elements, one per entry. Numbers are
%   written with full (round-trip) precision. Formula cells use the value
%   Excel last calculated, so save the workbook in Excel after editing.
%
%   By default, Obstruction.data.detectDryout is run afterwards to add the
%   dryout location and discrepancy fields and update dryout_report.csv.
%
%   Defaults
%     excelPath   +data/Farrell_LargeObs_Data.xlsx
%     xmlPath     +src/Obstruction.xml
%
%   Name-value options
%     DetectDryout   run detectDryout after writing the XML     (true)

arguments
    excelPath {mustBeTextScalar} = fullfile(fileparts(mfilename('fullpath')), 'Farrell_LargeObs_Data.xlsx')
    xmlPath {mustBeTextScalar} = fullfile(fileparts(fileparts(mfilename('fullpath'))), '+src', 'Obstruction.xml')
    opts.DetectDryout (1,1) logical = true
end

% Excel column header -> XML field name (written in this order)
fieldMap = {
    'Param Name',                     'ParamName'
    'Mass Flow [kg/m^2]',             'MassFlow'
    'Mass Flux [kg/m^2*s]',           'MassFlux'
    'Inlet Enthalpy [J/kg]',          'InletEnthalpy'
    'Inlet Quality',                  'InletQuality'
    'Heat Flux [W/m^2]',              'HeatFlux'
    'Combined Heater Power [W]',      'Power'
    'Pressure [Pa]',                  'Pressure'
    'Saturation Temp [C]',            'SaturationTemp'
    'Length [m]',                     'Length'
    'Area [m^2]',                     'Area'
    'Perimeter [m]',                  'Perimeter'
    'WallMesh',                       'WallMesh'
    'WallPower',                      'WallPower'
    'Fluid',                          'Fluid'
    'Film Thickness Measured [m]',    'MeasuredFilmThickness'
    % --- Obstruction / large-obstruction dataset fields ---
    'Pre Obs Film Thickness [m]',     'PreObsFilmThickness'
    'Post Obs Film Thickness [m]',    'PostObsFilmThickness'
    % Axial location of the film thickness measurements, signed distance
    % from the obstruction center (negative = upstream), same reference
    % as Measurement Z Location
    'Pre Obs FT Z Location [m]',      'PreObsFTZLocation'
    'Post Obs FT Z Location [m]',     'PostObsFTZLocation'
    'Obstruction Wall Index',         'obsWall'
    'Obstruction Shape',              'obsShape'
    'Obstruction Diameter [m]',       'obsDiameter'
    'Obstruction Relative Location',  'obsRLocation'
    % Per-measurement arrays (one entry per axial measurement station)
    'Temps [C]',                      'Temps'
    'Dry Wake Width [m]',             'DryWakeWidth'
    % Axial distance behind the obstruction at which each measurement was taken
    'Measurement Z Location [m]',     'MeasurementZLocation'
    };

% Fields written as repeated XML elements, one per array entry
arrayFields = ["Perimeter", "WallMesh", "WallPower", "obsRLocation", ...
               "Temps", "DryWakeWidth", "MeasurementZLocation"];

% Values used when the column is missing from the sheet.
% FT locations: Farrell large-obstruction setup, 17 mm upstream and
% 17.5 mm downstream of the obstruction.
defaultFields = struct('Fluid', "R245fa", ...
                       'PreObsFTZLocation', "-0.017", ...
                       'PostObsFTZLocation', "0.0175");

% ---------------------------------------------------------------- read
raw = readcell(excelPath, 'Sheet', 1);
header = strtrim(string(raw(1, :)));
header(ismissingCell(raw(1, :))) = "";
if ~any(header == "Param Name")
    error('convertExcelToXml:header', ...
          'Could not find the Excel header row containing ''Param Name''.');
end
rows = raw(2:end, :);
rows = rows(~all(cellfun(@isEmptyCell, rows), 2), :);   % skip empty rows

% ---------------------------------------------------------------- build
lines = strings(0, 1);
lines(end+1) = '<?xml version="1.0" encoding="utf-8"?>';
lines(end+1) = "<struct>";
for k = 1:size(rows, 1)
    lines(end+1) = "    <dataset>"; %#ok<AGROW>
    lines(end+1) = element("TestID", string(k)); %#ok<AGROW>
    written = strings(1, 0);
    for f = 1:size(fieldMap, 1)
        col = find(header == fieldMap{f, 1}, 1);
        if isempty(col)
            continue
        end
        name = string(fieldMap{f, 2});
        value = rows{k, col};

        if name == "ParamName"
            pname = cleanParamName(value);
            lines(end+1) = element("ParamName", pname); %#ok<AGROW>
            lines(end+1) = element("TestName", pname); %#ok<AGROW>
        elseif any(name == arrayFields)
            for item = parseArray(value)
                lines(end+1) = element(name, item); %#ok<AGROW>
            end
        else
            lines(end+1) = element(name, formatValue(value)); %#ok<AGROW>
        end
        written(end+1) = name; %#ok<AGROW>
    end
    for name = string(fieldnames(defaultFields)).'
        if ~any(written == name)
            lines(end+1) = element(name, defaultFields.(name)); %#ok<AGROW>
        end
    end
    lines(end+1) = "    </dataset>"; %#ok<AGROW>
end
lines(end+1) = "</struct>";

% ---------------------------------------------------------------- write
fid = fopen(xmlPath, 'w', 'n', 'UTF-8');
if fid < 0
    error('convertExcelToXml:write', 'Could not open %s for writing.', xmlPath);
end
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, '%s\n', lines);
clear cleanup
fprintf('Wrote %d dataset entries to %s\n', size(rows, 1), xmlPath);

if opts.DetectDryout
    fprintf('\n');
    Obstruction.data.detectDryout(xmlPath);
end
end


%% ---------------------------------------------------------------- helpers
function tf = ismissingCell(c)
tf = cellfun(@(x) isa(x, 'missing') || (isnumeric(x) && isempty(x)), c);
end

function tf = isEmptyCell(x)
tf = isa(x, 'missing') || isempty(x) || ((ischar(x) || isstring(x)) && strtrim(string(x)) == "");
end

function s = cleanParamName(value)
if isEmptyCell(value)
    s = "";
else
    s = strip(strip(strtrim(string(value)), "'"), '"');
end
end

function s = formatValue(value)
%FORMATVALUE Scalar cell -> XML text ("" for blank / NA).
if isEmptyCell(value)
    s = "";
elseif isnumeric(value) || islogical(value)
    s = formatNumber(double(value));
else
    txt = strtrim(string(value));
    if any(upper(txt) == ["NA", "N/A", "NONE"])
        s = "";
        return
    end
    num = str2double(txt);
    if isnan(num) && ~strcmpi(txt, "nan")
        s = txt;
    else
        s = formatNumber(num);
    end
end
end

function items = parseArray(value)
%PARSEARRAY "[a b c]" (or a single number) -> string array of entries.
items = strings(1, 0);
if isEmptyCell(value)
    return
end
if isnumeric(value)
    items = arrayfun(@formatNumber, double(value(:).'));
    return
end
txt = strtrim(string(value));
if startsWith(txt, "[") && endsWith(txt, "]")
    parts = split(strtrim(extractBetween(txt, 2, strlength(txt) - 1))).';
    parts = parts(parts ~= "");
    for p = parts
        num = str2double(p);
        if isnan(num)
            items(end+1) = p; %#ok<AGROW>
        else
            items(end+1) = formatNumber(num); %#ok<AGROW>
        end
    end
else
    items = txt;
end
end

function s = formatNumber(v)
%FORMATNUMBER Shortest text that reads back as exactly the same double.
if isnan(v)
    s = "NaN";
elseif v == round(v) && abs(v) < 1e15
    s = string(sprintf('%d', v));
else
    for digits = 15:17
        s = string(sprintf('%.*g', digits, v));
        if str2double(s) == v
            return
        end
    end
end
end

function line = element(name, value)
value = replace(string(value), ["&", "<", ">"], ["&amp;", "&lt;", "&gt;"]);
if value == ""
    line = "        <" + name + " />";
else
    line = "        <" + name + ">" + value + "</" + name + ">";
end
end
