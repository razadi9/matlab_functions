function [r, rMedian] = funSplitHalfReliabilityTemporal(x, nPerm)
% FUNSPLITHALFRELIABILITY Estimate temporal response reliability using
% split-half correlation with Spearman-Brown correction.
%
%   Inputs:
%       x       - Neural activity matrix (time points x trials).
%       nPerm   - Number of random trial splits (default: 1000).
%
%   Outputs:
%       r       - Spearman-Brown corrected correlation for each split.
%       rMedian - Median reliability across all random splits.
%
%   Example:
%       [r, rMedian] = funSplitHalfReliabilityTemporal(mua(201:600,:), 1000);
%
%   Note:
%       This function measures the temporal reliability of the average
%       neural response across trials, not stimulus selectivity.
%
%   Author: Reza Azadi
%   Created: 2026-11-27

%% Default parameters
if nargin < 2
    nPerm = 1e3;
end

%% Initialize variables
nTrials = size(x,2);
nHalf = floor(nTrials/2);

r = nan(1,nPerm);

%% Split-half reliability
for iPerm = 1:nPerm

    % Randomly divide trials into two non-overlapping halves
    idx = randperm(nTrials);

    % Calculate average temporal response for each half
    resp1 = mean(x(:,idx(1:nHalf)),2);
    resp2 = mean(x(:,idx(nHalf+1:end)),2);

    % Pearson correlation between the two responses
    r(iPerm) = corr(resp1,resp2);

end

%% Spearman-Brown correction
% Estimate the reliability of the full trial set
r = 2*r./(1+r);

%% Summary statistic
rMedian = median(r,'omitnan');

end