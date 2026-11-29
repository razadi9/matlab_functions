
function [m,CI,Boot] = funBootstrapCI(X,nBoot,confidenceLevel)
% funBootstrapCI
%
% Calculates percentile bootstrap confidence intervals for the mean.
%
% INPUTS:
%   X               - Variables x observations
%   nBoot           - Number of bootstrap iterations (default: 10000)
%   confidenceLevel - Confidence level (default: 0.95)
%
% OUTPUTS:
%   m               - Mean across observations
%   CI              - Lower and upper confidence limits
%   Boot            - Bootstrap means
%
% The same observations are sampled across all rows in each
% bootstrap iteration, preserving their covariance structure.
%
% November 29, 2026

if nargin < 2 || isempty(nBoot)
    nBoot = 1e4;
end

if nargin < 3 || isempty(confidenceLevel)
    confidenceLevel = 0.95;
end

validateattributes(X,{'numeric'}, ...
    {'2d','real','finite','nonempty'});

validateattributes(nBoot,{'numeric'}, ...
    {'scalar','integer','positive'});

validateattributes(confidenceLevel,{'numeric'}, ...
    {'scalar','>',0,'<',1});

X = double(X);

[nVar,nObs] = size(X);

assert(nObs >= 2,'At least two observations are required.');

%% Mean

m = mean(X,2);

%% Bootstrap

Boot = zeros(nVar,nBoot);

nBatch = 500;

for iStart = 1:nBatch:nBoot

    iEnd = min(iStart+nBatch-1,nBoot);
    nB = iEnd-iStart+1;

    I = randi(nObs,nObs,nB);

    W = sparse( ...
        I(:), ...
        repelem((1:nB)',nObs), ...
        ones(numel(I),1), ...
        nObs,nB);

    W = full(W)/nObs;

    Boot(:,iStart:iEnd) = X*W;

end

%% Confidence intervals

alpha = 1-confidenceLevel;

CI = prctile(Boot, ...
    100*[alpha/2,1-alpha/2],2);

end
