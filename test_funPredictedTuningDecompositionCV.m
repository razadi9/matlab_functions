function test_funPredictedTuningDecompositionCV
% No-write checks: exact noiseless geometry, held-out reference independence,
% incomplete group handling, and train-only normalization.
u=[1 -1 0 0]/sqrt(2); v=[0 0 1 -1]/sqrt(2);
M=[2*u;3*v;2*u+3*v;-u;zeros(1,4)];
labels=repmat(repelem((1:4)',10),5,1); n=numel(labels);
fold=repelem((1:5)',40); h=repmat(repmat([1;2],5,1),20,1);
day=ones(n,1); pred=u(labels)'; pred=pred(:); X=M(:,labels);
mask=logical([1 0 0 0 0]);
S=funPredictedTuningDecompositionCV(X,pred,fold,day,mask,labels,h,4,'raw');
assert(S.nValidFolds==5&&S.nTrialsGrouped==n&&S.nTrialsIndividual==n);
assert(max(abs(S.parallelPower-[4;0;4;1;0]/4))<1e-12);
assert(max(abs(S.orthogonalPower-[0;9;9;0;0]/4))<1e-12);
assert(max(abs(S.imageTotalObservedPower-S.totalPower))<1e-12);
Y=X; Y(:,fold==1)=Y(:,fold==1)+10*randn(size(Y(:,fold==1)));
R=funPredictedTuningDecompositionCV(Y,pred,fold,day,mask,labels,h,4,'raw');
assert(isequaln(R.referenceDirection,S.referenceDirection));
g=labels; g(fold==1)=0; h(fold==1)=0;
R=funPredictedTuningDecompositionCV(X,pred,fold,day,mask,g,h,4,'raw');
assert(R.nValidFolds==4&&R.nValidImageFolds==5&&R.nTrialsGrouped==160);
[A,B,scale]=funNormalizeResponseGroups(X(:,fold~=1),X(:,fold==1), ...
    day(fold~=1),day(fold==1),mask,'dayZ');
assert(max(abs(mean(A,2)))<1e-12&&all(isfinite(B(:))));
assert(abs(scale(1)-std(X(1,fold~=1)))<1e-12);
fprintf('PASS test_funPredictedTuningDecompositionCV\n');
end
