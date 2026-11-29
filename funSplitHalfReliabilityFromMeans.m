function [r,rMedian] = funSplitHalfReliabilityFromMeans(resp1,resp2)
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