function S = funImageContribution(X,imgID,SplitA,RandomOrder)
% funImageContribution
% Image-specific selectivity, discriminability and leave-one-image-out ANOVA.
%
% X           - one scalar response per trial (vector)
% imgID       - image identity for each trial (numeric vector)
% SplitA      - trials x splits logical matrix; B = ~A (optional)
% RandomOrder - images x splits permutation of image indices (optional)
%
% All image-specific outputs follow sorted unique imageID unless in byRank.
% byRankCV: train on one half to rank images; evaluate on the other;
%           repeat in both directions and average across splits.
% AUCNormCV: test AUC oriented using the TRAIN AUC sign (may be negative).
% No clipping of negative omega2 or cross-validated estimates.
%
% Author: Reza Azadi
% November 30, 2026

X = double(X(:));
imgID = imgID(:);
assert(numel(X)==numel(imgID),'Trial count mismatch.');
assert(isreal(X) && all(isfinite(X)), 'Invalid neural responses.');
assert(isnumeric(imgID) && all(isfinite(imgID)), 'Invalid image IDs.');
[UImg,~,G] = unique(imgID);
k = numel(UImg);
assert(k>=3,'At least three images are required.');
nPerImg = accumarray(G,1,[k 1]);
assert(all(nPerImg>=2),'At least two trials per image are required.');

%% Full-data statistics (image identity order)
S = imageMetrics(X,G,k);
S.imageID = UImg;
S.nPerImg = nPerImg;
[~,Order] = sort(S.meanResp,'descend');
S.rankImageID = UImg(Order);
S.rank = (1:k)';

Fields = {'meanResp','stdResp','FLeaveOut','deltaF', ...
    'eta2LeaveOut','deltaEta2','omega2LeaveOut','deltaOmega2', ...
    'dPrime','AUC','AUCNorm','eta2OneVsRest', ...
    'eta2OneVsRestBalanced','contribution'};
for i = 1:numel(Fields)
    f = Fields{i};
    S.byRank.(f) = S.(f)(Order);
end

% No cross-validation when no split assignments are supplied.
S.nSplits = 0;
if nargin<3 || isempty(SplitA)
    return
end

assert(islogical(SplitA) && size(SplitA,1)==numel(X), ...
    'SplitA must be a logical trials x splits matrix.');
nSplits = size(SplitA,2);
assert(nSplits>=1,'No splits supplied.');
if nargin<4 || isempty(RandomOrder)
    rs = RandStream('mt19937ar','Seed',1);
    RandomOrder = zeros(k,nSplits);
    for i = 1:nSplits
        RandomOrder(:,i) = randperm(rs,k)';
    end
end
assert(isequal(size(RandomOrder),[k nSplits]), ...
    'Invalid random-order dimensions.');
assert(isequal(sort(double(RandomOrder),1),repmat((1:k)',1,nSplits)), ...
    'Each random order must be a permutation of image indices.');
S.nSplits = nSplits;

%% Independent ranking and evaluation
% Accumulate finite estimates, separately for every metric and rank.
CVFields = [Fields,{'AUCNormCV'}];
SumCV = zeros(k,numel(CVFields));
CountCV = zeros(size(SumCV));
ScalarFields = {'F','eta2','omega2','nEffectiveImg','distributedIndex'};
SumScalar = zeros(1,numel(ScalarFields));
CountScalar = zeros(size(SumScalar));

% Progressive removal, from zero removed through k-2 removed.
% Columns: top, bottom, random; third dimension: F, eta2, omega2.
nRemove = (0:k-2)';
SumRemoval = zeros(numel(nRemove),3,3);
CountRemoval = zeros(size(SumRemoval));

for iSplit = 1:nSplits
    IA = SplitA(:,iSplit);
    IB = ~IA;
    assert(all(accumarray(G(IA),1,[k 1])>=2) && ...
           all(accumarray(G(IB),1,[k 1])>=2), ...
           'Each split half needs at least two trials per image.');

    [A,QA] = imageMetrics(X(IA),G(IA),k);
    [B,QB] = imageMetrics(X(IB),G(IB),k);

    for iDirection = 1:2
        if iDirection==1
            Train = A; Test = B; QTest = QB;
        else
            Train = B; Test = A; QTest = QA;
        end
        % Rank using TRAIN data only. Random tie-breaking is fixed by
        % the precomputed random permutation, independent of responses.
        TieOrder = RandomOrder(:,iSplit);
        [~,idx] = sort(Train.meanResp(TieOrder),'descend');
        Rank = TieOrder(idx);

        % Independent orientation for AUC: avoids folding test noise
        % around chance. A negative value means the train direction
        % does not generalize to the test trials.
        Test.AUCNormCV = sign(Train.AUC-0.5).*(2*Test.AUC-1);

        for i = 1:numel(CVFields)
            f = CVFields{i};
            v = Test.(f)(Rank);
            I = isfinite(v);
            v(~I) = 0;
            SumCV(:,i) = SumCV(:,i)+v;
            CountCV(:,i) = CountCV(:,i)+double(I);
        end
        for i = 1:numel(ScalarFields)
            v = Test.(ScalarFields{i});
            if isfinite(v)
                SumScalar(i) = SumScalar(i)+v;
                CountScalar(i) = CountScalar(i)+1;
            end
        end

        Orders = [Rank,flipud(Rank),RandomOrder(:,iSplit)];
        for iOrder = 1:3
            V = removalCurve(QTest,Orders(:,iOrder));
            V = reshape(V,[],1,3);
            I = isfinite(V);
            V(~I) = 0;
            SumRemoval(:,iOrder,:) = SumRemoval(:,iOrder,:)+V;
            CountRemoval(:,iOrder,:) = CountRemoval(:,iOrder,:)+double(I);
        end
    end
end

S.byRankCV = struct;
S.byRankCVCount = struct;
for i = 1:numel(CVFields)
    f = CVFields{i};
    S.byRankCV.(f) = safeDivide(SumCV(:,i),CountCV(:,i));
    S.byRankCVCount.(f) = CountCV(:,i);
end
for i = 1:numel(ScalarFields)
    S.CV.(ScalarFields{i}) = safeDivide(SumScalar(i),CountScalar(i));
end

S.progressiveRemovalCV.nRemoved = nRemove;
Removal = safeDivide(SumRemoval,CountRemoval);
OrderNames = {'top','bottom','random'};
MetricNames = {'F','eta2','omega2'};
for i = 1:3
    for j = 1:3
        S.progressiveRemovalCV.(OrderNames{i}).(MetricNames{j}) = ...
            Removal(:,i,j);
    end
end
end


%% Local function: Image-specific statistics
function [S,Q] = imageMetrics(X,G,k)

N = numel(X);
n = accumarray(G,1,[k 1]);
assert(all(n>=2),'Insufficient presentations.');
% Center globally for stable sums of squares; restore offset for means.
offset = mean(X);
x = X-offset;
m = accumarray(G,x,[k 1])./n;
e = x-m(G);
w = accumarray(G,e.^2,[k 1]);
mu = sum(n.*m)/N;
SSB = sum(n.*(m-mu).^2);
SSW = sum(w);
SST = SSB+SSW;
[F,eta2,omega2] = anovaStats(SSB,SSW,N,k);

%% Leave one image out, from sufficient statistics
Nr = N-n;
mr = (N*mu-n.*m)./Nr;
SSBr = max(SSB-(N*n./Nr).*(m-mu).^2,0);
SSWr = max(SSW-w,0);
[Fr,Er,Or] = anovaStats(SSBr,SSWr,Nr,k-1);

%% Target versus rest
v = w./(n-1);
vr = (SSBr+SSWr)./(Nr-1);
dPrime = safeDivide(m-mr,sqrt((v+vr)/2));
% Perfect separation with zero variance in both groups: signed infinity.
I = (v+vr)==0 & (m-mr)~=0;
dPrime(I) = sign(m(I)-mr(I))*Inf;

% Mann-Whitney rank formula: handles ties (half credit).
ranks = tiedrank(X);
sumRank = accumarray(G,ranks,[k 1]);
AUC = (sumRank-n.*(n+1)/2)./(n.*Nr);
AUC = max(0,min(1,AUC));

% One-versus-rest ANOVA (empirical trial proportions).
SSB2 = n.*Nr/N.*(m-mr).^2;
eta2OneVsRest = safeDivide(SSB2,repmat(SST,k,1));
I = isfinite(eta2OneVsRest);
eta2OneVsRest(I) = max(0,min(1,eta2OneVsRest(I)));

% Equal prior weights for the target and the mixture of other images.
% Use population (not sample-corrected) variances for the decomposition.
Bbal = (m-mr).^2/4;
Wbal = (w./n+(SSBr+SSWr)./Nr)/2;
eta2Balanced = safeDivide(Bbal,Bbal+Wbal);

contribution = safeDivide(n.*(m-mu).^2,repmat(SSB,k,1));
nEffective = safeDivide(1,sum(contribution.^2));

S = struct;
S.meanResp = m+offset;
S.stdResp = sqrt(v);
S.F = F;
S.FLeaveOut = Fr;
S.deltaF = F-Fr;
S.eta2 = eta2;
S.eta2LeaveOut = Er;
S.deltaEta2 = eta2-Er;
S.omega2 = omega2;
S.omega2LeaveOut = Or;
S.deltaOmega2 = omega2-Or;
S.dPrime = dPrime;
S.AUC = AUC;
S.AUCNorm = 2*abs(AUC-0.5);
S.eta2OneVsRest = eta2OneVsRest;
S.eta2OneVsRestBalanced = eta2Balanced;
S.contribution = contribution;
S.nEffectiveImg = nEffective;
S.distributedIndex = nEffective/k;

Q.n = n;
Q.m = m;
Q.w = w;
end


%% Local function: Progressive removal from group statistics
function V = removalCurve(Q,Order)
n = Q.n(Order);
m = Q.m(Order);
w = Q.w(Order);
k = numel(n);
% Suffix sums of remaining groups, after removing 0,1,...,k-2 images.
N = flipud(cumsum(flipud(n)));
SX = flipud(cumsum(flipud(n.*m)));
SX2 = flipud(cumsum(flipud(n.*m.^2)));
SSW = flipud(cumsum(flipud(w)));
K = (k:-1:1)';
I = 1:k-1;
SSB = max(SX2-SX.^2./N,0);
[F,E,O] = anovaStats(SSB(I),SSW(I),N(I),K(I));
V = [F,E,O];
end


%% Local function: ANOVA statistics
function [F,E,O] = anovaStats(B,W,N,K)
MSB = B./(K-1);
MSW = W./(N-K);
F = MSB./MSW; % Inf for perfect nonconstant separation; NaN if 0/0.
E = safeDivide(B,B+W);
O = safeDivide(B-(K-1).*MSW,B+W+MSW);
end


%% Local function: Safe division (undefined denominator -> NaN)
function Y = safeDivide(A,B)
Y = A./B;
Y(B==0 | ~isfinite(B)) = NaN;
end
