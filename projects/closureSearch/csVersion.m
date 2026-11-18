function v = csVersion()
%CSVERSION Version of the result records written by csRunOne.
%   Bump this after changing what csExtract stores, or after a solver change
%   that alters results, so csRun re-runs older cached records.
%     1  initial
%     2  pre-obstruction profile stored; BASEFILM eta capped at 1 in
%        AbstractField; wake/free film flow ratio stored
v = 2;
end
