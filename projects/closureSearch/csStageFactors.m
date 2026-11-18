function [factors, names] = csStageFactors(F, screenFactors, baseOpts, opts)
%CSSTAGEFACTORS Factors for a stage factorial, chosen from a screening.
%   factors = csStageFactors(F, screenFactors, baseOpts)
%   factors = csStageFactors(..., include=["VAPORFRIC"], exclude=["VOID"], maxConfigs=400)
%
%   F              factor table from csScreen
%   screenFactors  the struct of level lists given to csOAT
%   baseOpts       opts the screening was centered on (baseline level is
%                  added back to every factor with csWithBaseline)
%
%   Selects the influential factors, plus include, minus exclude, and
%   returns their level lists for csExpand. Warns if the factorial would
%   exceed maxConfigs per parent.

arguments
    F table
    screenFactors struct
    baseOpts struct
    opts.include (1,:) string = strings(1,0)
    opts.exclude (1,:) string = strings(1,0)
    opts.maxConfigs (1,1) double = 400
end

names = F.factor(F.influential).';
names = unique([names opts.include], 'stable');
names = setdiff(names, opts.exclude, 'stable');

factors = cell(1, numel(names));
n = 1;
for k = 1:numel(names)
    factors{k} = csWithBaseline(screenFactors.(names(k)), baseOpts);
    n = n * numel(factors{k});
end
fprintf('\nStage factorial on %s: %d configurations per parent\n', strjoin(names, ', '), n);
if n > opts.maxConfigs
    warning('csStageFactors:large', ...
        '%d configurations per parent exceeds maxConfigs = %d. Trim levels or factors.', n, opts.maxConfigs);
end
end
