function Splits = funTemporalTrialSplits(nTrials,nPerm,seed,weightMode)
% FUNTEMPORALTRIALSPLITS Generate random split-half trial weights.
%
%   Inputs:
%       nTrials - Total number of trials.
%       nPerm   - Number of random splits (default: 1000).
%       seed    - Optional random seed.
%
%   Outputs:
%       Splits  - Structure containing trial weights and split sizes.
%
%   Author: Reza Azadi
%   Created: 2026-11-28

if nargin < 2 || isempty(nPerm)
    nPerm = 1e3;
end

if nargin < 3 || isempty(seed)
    stream = RandStream.getGlobalStream;
else
    stream = RandStream('mt19937ar','Seed',seed);
end

validateattributes(nTrials,{'numeric'}, ...
    {'scalar','integer','>=',2,'finite'});

validateattributes(nPerm,{'numeric'}, ...
    {'scalar','integer','positive','finite'});

nHalf1 = floor(nTrials/2);
nHalf2 = nTrials-nHalf1;

%% Generate trial weights
% Optional first-half-only weights use the identical randperm sequence.
% The default signed weights remain unchanged for existing callers.
if nargin<4, weightMode='difference'; end
switch weightMode
    case 'difference', W=-ones(nTrials,nPerm)/nHalf2;
    case 'firstHalf', W=zeros(nTrials,nPerm);
    otherwise, error('Unknown temporal split weight mode.');
end

for iPerm = 1:nPerm

    I = randperm(stream,nTrials,nHalf1);

    W(I,iPerm) = 1/nHalf1;

end

%% Store results
Splits = struct;
Splits.W = W;
Splits.nTrials = nTrials;
Splits.nPerm = nPerm;
Splits.nHalf1 = nHalf1;
Splits.nHalf2 = nHalf2;

end