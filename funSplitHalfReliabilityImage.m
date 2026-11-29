function [r,rMedian] = funSplitHalfReliabilityImage(x,Img,nPerm,NImg,Splits)
% FUNSPLITHALFRELIABILITYIMAGE Calculate split-half image reliability.
%
%   Inputs:
%       x       - Vector of trial responses.
%       Img     - Image identity for each trial.
%       nPerm   - Number of random splits (default: 1000).
%       NImg    - Optional cell array of image trial indices.
%       Splits  - Optional precomputed trial splits.
%
%   Outputs:
%       r       - Spearman-Brown corrected split-half correlations.
%       rMedian - Median split-half reliability.
%
%   Author: Reza Azadi
%   Created: 2026-11-27
%   Updated: 2026-11-28

if nargin < 3 || isempty(nPerm)
    nPerm = 1e3;
end

x = double(x(:));

%% Generate splits if not provided
if nargin < 5 || isempty(Splits)

    if nargin < 4 || isempty(NImg)

        Img = Img(:);

        assert(numel(x) == numel(Img),'Trial count mismatch.')

        UImg = unique(Img);

        NImg = cell(numel(UImg),1);

        for iImg = 1:numel(UImg)
            NImg{iImg} = find(Img == UImg(iImg));
        end

    end

    Splits = funImageTrialSplits(NImg,nPerm,numel(x));

end

assert(numel(x) == Splits.nTrials,'Trial count mismatch.')
assert(nPerm == Splits.nPerm,'Permutation count mismatch.')

%% Calculate image response means for all permutations
resp1 = reshape(Splits.W1*x,Splits.nImg,Splits.nPerm);
resp2 = reshape(Splits.W2*x,Splits.nImg,Splits.nPerm);

%% Mean subtraction
resp1 = resp1-mean(resp1,1);
resp2 = resp2-mean(resp2,1);

%% Pearson correlation for each permutation
r = sum(resp1.*resp2,1)./ ...
    sqrt(sum(resp1.^2,1).*sum(resp2.^2,1));

%% Spearman-Brown correction
r = 2*r./(1+r);

rMedian = median(r,'omitnan');

end