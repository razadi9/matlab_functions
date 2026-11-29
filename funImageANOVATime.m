
function S = funImageANOVATime(X,imgID,G)
% funImageANOVATime
%
% Calculates time-resolved one-way ANOVA for image selectivity.
%
% INPUTS:
%   X       - Time x trials
%   imgID   - Image identity for each trial
%   G       - Optional sparse trial x image grouping matrix
%
% OUTPUT:
%   S.F         - F-statistic
%   S.p         - ANOVA p-value
%   S.eta2      - Eta squared
%   S.omega2    - Omega squared
%   S.imageID   - Unique image identities
%   S.nPerImg   - Number of trials per image
%   S.dfBetween - Between-group degrees of freedom
%   S.dfWithin  - Within-group degrees of freedom
%
% Author: Reza Azadi
% November 29, 2026

X = double(X);
imgID = imgID(:);

nTrials = size(X,2);

assert(numel(imgID)==nTrials,'Trial count mismatch.');
assert(all(isfinite(X(:))),'Nonfinite response values.');
assert(all(isfinite(imgID)),'Invalid image IDs.');

%% Image groups

[UImg,~,iImg] = unique(imgID);

nImg = numel(UImg);

if nargin < 3 || isempty(G)

    G = sparse((1:nTrials)',iImg, ...
        ones(nTrials,1),nTrials,nImg);

end

assert(isequal(size(G),[nTrials nImg]), ...
    'Invalid grouping matrix.');

nPerImg = full(sum(G,1));

dfBetween = nImg-1;
dfWithin = nTrials-nImg;

assert(dfBetween > 0 && dfWithin > 0, ...
    'Insufficient degrees of freedom.');

assert(all(nPerImg > 0),'Empty image group.');

%% Center responses across trials

X = X - mean(X,2);

%% Sum of squares

SST = sum(X.^2,2);

GroupSum = X*G;

SSB = sum(GroupSum.^2./nPerImg,2);

SSB = min(max(SSB,0),SST);

SSW = SST - SSB;

%% Mean squares

MSB = SSB/dfBetween;
MSW = SSW/dfWithin;

%% ANOVA

F = MSB./MSW;

p = fcdf(F,dfBetween,dfWithin,'upper');

%% Effect sizes

eta2 = SSB./SST;

omega2 = (SSB-dfBetween*MSW)./(SST+MSW);

%% Store results

S = struct;

S.F = F;
S.p = p;

S.eta2 = eta2;
S.omega2 = omega2;

S.imageID = UImg;
S.nPerImg = nPerImg(:);

S.dfBetween = dfBetween;
S.dfWithin = dfWithin;

end
