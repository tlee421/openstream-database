function v = csVersion()
%CSVERSION Version of the result records written by csRunOne.
%   Bump this after changing what csExtract stores, or after a solver change
%   that alters results, so csRun re-runs older cached records.
%     1  initial
%     2  pre-obstruction profile stored; BASEFILM eta capped at 1 in
%        AbstractField; wake/free film flow ratio stored
%     3  new dataset (Obstructed_Annular_Flow_Data.xlsx: corrected TCs,
%        Tsat/pressure/enthalpy, 4-wall MFVAL geometry, _S/_L names);
%        "pre" (Farrell2024) and "upstream" modes removed
%     4  solver fixes for a wall with no film reaching the wake (LARGEOBS
%        width on a dry wall, EMPIRICAL dry wake with no wake film,
%        HTCWAKE with zero film)
v = 4;
end
