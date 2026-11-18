function T = csRunTable(E, c)
%CSRUNTABLE Per-run comparison and diagnostics for one configuration.
%   T = csRunTable(E, c)
%
%   Columns: test conditions, measured vs predicted pre/post-obstruction
%   film thickness [um], measured dryout interval vs predicted onset [mm],
%   and internal state that film thickness alone does not pin down:
%   entrained fraction, film flow per unit perimeter, film velocity,
%   effective obstruction mass split and wake width.
%
%   Use it to check whether two closure sets with the same thickness error
%   get there with the same film flow (what matters for dryout) or by
%   trading film flow against film velocity.

T = table();
T.TestName   = E.TestName(:);
T.G          = E.massFlux(:);
T.x_in       = E.quality(:);
T.q          = E.heatFlux(:);
T.status     = E.status(c, :).';
T.FTpre_meas = 1e6 * E.FTpre_meas(:);
T.FTpre_pred = 1e6 * E.FTpre_pred(c, :).';
T.FTpost_meas= 1e6 * E.FTpost_meas(:);
T.FTpost_pred= 1e6 * E.FTpost_pred(c, :).';
T.zDry_lo_mm = 1e3 * E.zL(:);
T.zDry_hi_mm = 1e3 * E.zU(:);
T.zDry_pred_mm = 1e3 * E.zPred(c, :).';
T.DO_err_mm  = 1e3 * E.DO_err(c, :).';
T.Epre       = E.Epre(c, :).';
T.WLpre      = E.WLpre(c, :).';
T.Upre       = E.Upre(c, :).';
T.massSplit  = E.massSplit(c, :).';
T.wakeW_mm   = 1e3 * E.wakeWidth(c, :).';
end
