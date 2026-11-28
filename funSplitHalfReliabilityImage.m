function [r, rMedian] = funSplitHalfReliabilityImage(x, Img, nPerm, NImg)
% FUNSPLITHALFRELIABILITYIMAGE Estimate image-tuning reliability using
% split-half correlation with Spearman-Brown correction.
%
%   Inputs:
%       x       - Neural response vector (one response per trial).
%       Img     - Vector of image IDs corresponding to each trial.
%       nPerm   - Number of random trial splits (default: 1000).
%       NImg    - Optional cell array of precomputed trial indices
%                 for each image, relative to x.
%
%   Outputs:
%       r       - Spearman-Brown corrected correlation for each split.
%       rMedian - Median reliability across all random splits.
%
%   Examples:
%       [r,rMedian] = funSplitHalfReliabilityImage(x,Img,1000);
%       [r,rMedian] = funSplitHalfReliabilityImage(x,[],1000,NImg);
%
%   Note:
%       This function measures the reliability of image tuning,
%       not the temporal reliability of neural responses.
%       Each image must have at least two valid repetitions.
%       Precomputed trial indices can be reused across recording
%       channels to improve computational efficiency.
%
%   Author: Reza Azadi
%   Created: 2026-11-27

%% Default parameters
if nargin < 3
    nPerm = 1e3;
end

%% Prepare input vectors
x = x(:);
Img = Img(:);

%% Identify trials corresponding to each image
if nargin < 4 || isempty(NImg)
    UImg = unique(Img);
    NImg = cell(numel(UImg),1);

    for iImg = 1:numel(UImg)
        NImg{iImg} = find(Img == UImg(iImg));
    end
end

%% Initialize variables
nUImg = numel(NImg);
nTrials = cellfun(@numel,NImg);
nHalf = floor(nTrials/2);

r = nan(1,nPerm);
resp1 = nan(nUImg,1);
resp2 = nan(nUImg,1);

%% Split-half reliability
for iPerm = 1:nPerm

    for iImg = 1:nUImg

        % Randomly divide repetitions of each image into two halves
        cImg = NImg{iImg};
        cImg = cImg(randperm(nTrials(iImg)));

        % Calculate mean image responses for each half
        resp1(iImg) = mean(x(cImg(1:nHalf(iImg))));
        resp2(iImg) = mean(x(cImg(nHalf(iImg)+1:end)));

    end

    % Pearson correlation between the two image-tuning profiles
    r(iPerm) = corr(resp1,resp2);

end

%% Spearman-Brown correction
% Estimate the reliability of the full trial set
r = 2*r./(1+r);

%% Summary statistic
rMedian = median(r,'omitnan');

end