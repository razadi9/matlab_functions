function [r,rMedian] = funSplitHalfReliabilityFromMeans(resp1,resp2,corrected)
% FUNSPLITHALFRELIABILITYFROMMEANS Calculate split-half reliability.
%
%   Inputs:
%       resp1   - First-half responses (features x permutations).
%       resp2   - Second-half responses (features x permutations).
%
%   Outputs:
%       r       - Spearman-Brown corrected Pearson correlations.
%       rMedian - Median split-half reliability.
%
%   Author: Reza Azadi
%   Created: 2026-11-28

assert(isequal(size(resp1),size(resp2)), ...
    'Response size mismatch.')

% Default retains the historical Spearman-Brown corrected API.
% Passing false returns the uncorrected TVSD statistic, with exact
% constant-profile handling and finite denominators.
if nargin>=3 && ~corrected
    valid=any(resp1~=resp1(1,:),1)&any(resp2~=resp2(1,:),1);
    resp1=resp1-mean(resp1,1);
    resp2=resp2-mean(resp2,1);
    den=sqrt(sum(resp1.^2,1).*sum(resp2.^2,1));
    valid=valid&isfinite(den)&den>0;
    r=nan(1,size(resp1,2));
    r(valid)=max(-1,min(1,sum(resp1(:,valid).*resp2(:,valid),1)./den(valid)));
    rMedian=median(r,'omitnan');
    return
end

%% Center responses
resp1 = resp1-mean(resp1,1);
resp2 = resp2-mean(resp2,1);

%% Pearson correlation
r = sum(resp1.*resp2,1)./ ...
    sqrt(sum(resp1.^2,1).*sum(resp2.^2,1));

% Correct numerical rounding outside the correlation range
I = isfinite(r);
r(I) = max(-1,min(1,r(I)));

%% Spearman-Brown correction
r = 2*r./(1+r);

rMedian = median(r,'omitnan');

end