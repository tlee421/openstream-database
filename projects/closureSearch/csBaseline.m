function opts = csBaseline()
%CSBASELINE Baseline closure set for the closure search.
%   opts = csBaseline() returns the inputOptions structure used by
%   projects/Obstruction.m. Every stage of the search starts from this
%   structure and only overrides the fields it varies, so keep this file in
%   sync with the reference closure set you want to compare against.

opts = Dataset.inputOptions();

% General / numerics
opts.model.NNODES        = 105;
opts.model.NNODESWAKE    = 51;

% Mixture model
opts.model.VOID          = "SLIP";
opts.model.SLIP          = 1.0;
opts.model.TPFM          = "SLIP";

% Three-field model
opts.model.OAFENTRAINED  = "EQUILIBRIUM";
opts.model.OAFDROPRATIO  = 0.001;
opts.model.DEPOSITION    = "OKAWA";
opts.model.ENTRAINMENT   = "OKAWAMFVAL";
opts.model.MOMENTFILM    = "ALGEBRAIC";
opts.model.THINFILMFRIC  = "TRACE";
opts.model.THINFILMTHICK = 5E-6;
opts.model.VAPORFRIC     = "WALLISTHICK";
opts.model.OAFTRANSITION = [0.1 -0.1];
opts.model.FWLAM         = 16;

% Obstruction model
opts.model.OBSWSPLIT     = "BASEFILM";
opts.model.OBSWSPLITCOEF = 0.53;
opts.model.VELPROFILE    = "NUSSELT";
opts.model.WAKEWIDTH     = "LARGEOBS";
opts.model.BASEYPLUS     = 5;
opts.model.MNODEHT       = 125;
opts.model.NNODEHT       = 125;
opts.model.FILMCROSSFLOW = "NONE";
opts.model.KWALL         = 1.2;
opts.model.DRYWAKEWIDTH  = "EMPIRICAL";
opts.model.WLDRY         = 1E-4;

% Convergence options
opts.options.RELAXUF     = 0.1;
opts.options.ERRORWF     = 1E-8;
end
