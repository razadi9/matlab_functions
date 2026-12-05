function test_funImageSplitCompatibility
% Synthetic regression tests; preserve the old default API and TVSD split plan.
NImg=arrayfun(@(i) (i-1)*30+(1:30)',(1:4)','UniformOutput',false);
nt=120; np=1000; seed=1; ni=4;
opt=struct('balanceOdd',true,'weightMode','assignment');
S=funImageTrialSplits(NImg,np,nt,seed,opt);
stream=RandStream('mt19937ar','Seed',seed);
legacy=false(nt,np);
for i=1:ni
    ix=NImg{i};
    [~,rank]=sort(rand(stream,numel(ix),np),1);
    legacy(ix,:)=rank<=15;
end
assert(isequal(S.half,legacy));
opt.weightMode='sum';
A=funImageTrialSplits(NImg,np,nt,seed,opt);
assert(all(A.n1(:)==15)&&all(A.n2(:)==15));
opt.parentPerm=1000; opt.balanceOdd=false;
B=funImageTrialSplits(NImg,100,nt,seed,opt);
assert(isequal(B.W1,A.W1(1:ni*100,:))&&isequal(B.W2,A.W2(1:ni*100,:)));
D=funImageTrialSplits(NImg,100,nt,seed);
assert(all(abs(full(sum(D.W1,2))-1)<1e-12));
% Contribution stage must use exactly the first 100 of the original 1000 splits.
opt.weightMode='assignment';
Prefix=funImageTrialSplits(NImg,100,nt,seed,opt);
assert(isequal(Prefix.half,legacy(:,1:100)));
% Unique-image visual PSTH: identical uniform randperm halves.
nu=22; pu=100;
U=funTemporalTrialSplits(nu,pu,seed,'firstHalf');
stream=RandStream('mt19937ar','Seed',seed);
old=zeros(nu,pu);
for k=1:pu
    ix=randperm(stream,nu,nu/2);
    old(ix,k)=1/(nu/2);
end
assert(isequal(U.W,old));
D=funTemporalTrialSplits(nu,pu,seed);
assert(isequal(D.W,2*old-1/(nu/2)));
% Preserve global odd-image balancing (including singleton trials).
odd={1; (2:4)'; (5:9)'; (10:16)'};
opt=struct('balanceOdd',true,'weightMode','assignment');
Q=funImageTrialSplits(odd,50,16,seed,opt);
assert(all(sum(Q.half,1)==8));
% Uncorrected r has exact undefined constant halves; default remains corrected.
x=[1 1 1;2 1 3;3 1 2]; y=[1 4 2;3 5 1;2 6 3];
raw=funSplitHalfReliabilityFromMeans(x,y,false);
corrected=funSplitHalfReliabilityFromMeans(x,y);
assert(abs(raw(1)-.5)<1e-12&&isnan(raw(2)));
I=isfinite(raw);
assert(all(abs(corrected(I)-2*raw(I)./(1+raw(I)))<1e-12));
% Compare full TVSD statistics with a hand-calculated one-way ANOVA.
id=repelem((1:3)',2); y=(1:6)';
NImg={ [1;2]; [3;4]; [5;6] };
opt=struct('balanceOdd',true,'weightMode','sum');
Splits=funImageTrialSplits(NImg,20,6,1,opt);
M=struct('nImg',3,'nTrials',6,'nTrialImg',2*ones(3,1),'nPerm',20);
R=funImageResponseStats(y,id,M,[],Splits);
assert(isequal(R.meanImg,[1.5;3.5;5.5]));
assert(abs(R.SSB-16)<1e-12&&abs(R.SSW-1.5)<1e-12&&abs(R.F-16)<1e-12);
assert(isequal(size(R.r),[20 1])&&R.nValidPerm==20);
R=funImageResponseStats(ones(6,1),id,M,[],Splits);
assert(isnan(R.F)&&isnan(R.rMedian));
fprintf('PASS test_funImageSplitCompatibility\n');
end
