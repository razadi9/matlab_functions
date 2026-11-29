function Splits = funImageTrialSplits(NImg,nPerm,nTrials,seed)
% FUNIMAGETRIALSPLITS Generate random split-half image trial weights.
%
%   Inputs:
%       NImg    - Cell array of trial indices for each image.
%       nPerm   - Number of random splits (default: 1000).
%       nTrials - Total number of trials.
%       seed    - Optional random seed.
%
%   Outputs:
%       Splits  - Structure containing sparse trial-weight matrices.
%
%   Author: Reza Azadi
%   Created: 2026-11-28

if nargin < 2 || isempty(nPerm)
    nPerm = 1e3;
end

if nargin < 3 || isempty(nTrials)
    nTrials = sum(cellfun(@numel,NImg));
end

if nargin < 4 || isempty(seed)
    stream = RandStream.getGlobalStream;
else
    stream = RandStream('mt19937ar','Seed',seed);
end

nImg = numel(NImg);
nRows = nImg*nPerm;

C1 = cell(nImg,3);
C2 = cell(nImg,3);

for iImg = 1:nImg

    idx = NImg{iImg}(:);

    n = numel(idx);
    nHalf1 = floor(n/2);
    nHalf2 = n-nHalf1;

    assert(n >= 2,'Each image must have at least two trials.')

    %% Generate independent random permutations
    [~,I] = sort(rand(stream,n,nPerm),1);

    idx1 = idx(I(1:nHalf1,:));
    idx2 = idx(I(nHalf1+1:end,:));

    %% Row indices
    row = iImg:nImg:nRows;

    row1 = repmat(row,nHalf1,1);
    row2 = repmat(row,nHalf2,1);

    %% First half
    C1{iImg,1} = row1(:);
    C1{iImg,2} = idx1(:);
    C1{iImg,3} = repmat(1/nHalf1,numel(idx1),1);

    %% Second half
    C2{iImg,1} = row2(:);
    C2{iImg,2} = idx2(:);
    C2{iImg,3} = repmat(1/nHalf2,numel(idx2),1);

end

%% Generate sparse weight matrices
Splits.W1 = sparse( ...
    vertcat(C1{:,1}), ...
    vertcat(C1{:,2}), ...
    vertcat(C1{:,3}), ...
    nRows,nTrials);

Splits.W2 = sparse( ...
    vertcat(C2{:,1}), ...
    vertcat(C2{:,2}), ...
    vertcat(C2{:,3}), ...
    nRows,nTrials);

Splits.nImg = nImg;
Splits.nPerm = nPerm;
Splits.nTrials = nTrials;

end