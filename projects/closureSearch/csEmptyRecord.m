function rec = csEmptyRecord()
%CSEMPTYRECORD Result record for one (configuration, run) pair.
%   Scalars are NaN and vectors empty until filled by csExtract.
%   Lengths [m], film flow per unit perimeter [kg/s/m], temperatures [C].
%   z values are distances from the obstruction center, the reference of
%   the thermocouple locations.

rec = struct();
rec.version     = csVersion(); % cache records with an older version are re-run
rec.runIdx      = NaN;
rec.TestName    = "";
rec.mode        = "";          % upstream | full | fullHT
rec.status      = "";          % ok | notconverged | error
rec.message     = "";
rec.runtime     = NaN;         % [s]
rec.segState    = strings(1,0);
rec.mixState    = "";

% Pre-obstruction segment profile, obstructed wall
rec.zPre        = zeros(0,1);  % node distance from obstruction center (negative)
rec.thickPre    = zeros(0,1);
rec.thickPreHH  = zeros(0,1);

% End of pre-obstruction segment, obstructed wall
rec.FTpre       = NaN;         % film thickness at the leading edge (not the measurement location)
rec.FTpreHH     = NaN;         % Henstock & Hanratty thickness (diagnostic)
rec.WLpre       = NaN;         % film flow per unit perimeter
rec.Upre        = NaN;         % film velocity [m/s]
rec.Epre        = NaN;         % entrained fraction = drop flow / liquid flow
rec.TAUWpre     = NaN;         % mixture wall shear stress [Pa]
rec.TAUIpre     = NaN;         % vapor (interfacial) shear on film [Pa]

% Obstruction split and wake
rec.wakeWidth   = NaN;         % hydrodynamic wake track width
rec.massSplit   = NaN;         % effective split = W_wake(1) / (W_wall_pre * D_obs / P_wall)
rec.wakeWLratio = NaN;         % WL_wake / WL_free at the first wake node (< 1 = film mass deficit in the wake)
rec.zWake       = zeros(0,1);
rec.thickWake   = zeros(0,1);
rec.thickFree   = zeros(0,1);
rec.thickWakeHH = zeros(0,1);
rec.WLwake      = zeros(0,1);
rec.WLfree      = zeros(0,1);
rec.dryW        = zeros(0,1);  % dry wake width
rec.zDry        = NaN;         % first node with dry wake width > 0 (NaN = none)
rec.Tcenter     = zeros(0,1);  % centerline wall temperature (fullHT only)
end
