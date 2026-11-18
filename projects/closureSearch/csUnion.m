function L = csUnion(varargin)
%CSUNION Alternatives: concatenate level lists into one factor.
%   L = csUnion(csBundle(csLevels('OBSWSPLIT',"COEFFICIENT"), csLevels('OBSWSPLITCOEF',0.3:0.1:0.7)), ...
%               csBundle(csLevels('OBSWSPLIT',"BASEFILM"),    csLevels('BASEYPLUS',[3 5 8])))

L = [varargin{:}];
end
