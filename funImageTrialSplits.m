function Splits = funImageTrialSplits(NImg,nPerm,nTrials,seed,options)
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

% Optional legacy-compatible split policy. Defaults retain the original
% normalized per-image weights and random-stream behavior.
% options.balanceOdd: globally balance odd repetition counts.
% options.parentPerm: draw parentPerm permutations, retain the first nPerm.
% options.weightMode: 'sum' (raw sums/counts), 'assignment' (logical halves).
if nargin>=5 && ~isempty(options)
    Splits=plannedSplits(NImg,nPerm,nTrials,stream,options);
    return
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

function S=plannedSplits(NImg,nPerm,nTrials,stream,opt)
ni=numel(NImg); n=cellfun(@numel,NImg(:));
id=zeros(nTrials,1);
for i=1:ni, id(NImg{i})=i; end
assert(all(id>0)&&sum(n)==nTrials,'Invalid image partition.');
np=nPerm;
if isfield(opt,'parentPerm'), np=opt.parentPerm; end
assert(np>=nPerm);
extra=false(ni,np);
if isfield(opt,'balanceOdd')&&opt.balanceOdd
    odd=find(mod(n,2));
    if ~isempty(odd)
        [~,rank]=sort(rand(stream,numel(odd),np),1);
        extra(odd,:)=rank<=floor(numel(odd)/2);
    end
end
half=false(nTrials,nPerm);
for i=1:ni
    ix=NImg{i}(:);
    [~,rank]=sort(rand(stream,numel(ix),np),1);
    half(ix,:)=rank(:,1:nPerm)<=floor(n(i)/2)+extra(i,1:nPerm);
end
S=struct('nImg',ni,'nPerm',nPerm,'nTrials',nTrials);
S.IPaired=n>=2; S.ITrial=S.IPaired(id);
if strcmp(opt.weightMode,'assignment'), S.half=half; return; end
assert(strcmp(opt.weightMode,'sum'),'Unknown weight mode.');
S.W1=sumWeights(half,id,ni,nPerm,nTrials);
S.W2=sumWeights(~half,id,ni,nPerm,nTrials);
S.n1=reshape(full(sum(S.W1,2)),ni,nPerm);
S.n2=reshape(full(sum(S.W2,2)),ni,nPerm);
end
function W=sumWeights(half,id,ni,np,nt)
[it,ip]=find(half);
W=sparse(id(it)+(ip-1)*ni,it,ones(size(it)),ni*np,nt);
end
