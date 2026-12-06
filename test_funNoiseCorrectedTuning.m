function test_funNoiseCorrectedTuning
% Deterministic covariance identity, noise degrees of freedom, negative
% corrected power, and conditional projection-noise scaling.
u=[1 -1 0 0]/sqrt(2); v=[0 0 1 -1]/sqrt(2);
M=[2*u;3*v;2*u+3*v;-u]; C=M*M'/4; ref=logical([1 0 0 0]);
S=funCovarianceTuningDecomposition(C,ref);
assert(max(abs(S.parallelPower-[4;0;4;1]/4))<1e-12);
assert(max(abs(S.orthogonalPower-[0;9;9;0]/4))<1e-12);
X=[M+1 M-1]; [N,df]=funWithinStimulusNoiseCovariance(X,[1:4 1:4],ones(1,8));
assert(df==4&&max(abs(N(:)-2))<1e-12);
R=funCovarianceTuningDecomposition(diag([-1 1 1 1]),ref);
assert(R.validReference==0&&R.totalPower(1)==-1);
R=funCorrectUniqueTuning(M,ones(4,1),zeros(4),1,ref,'dayMean');
assert(max(abs(R.parallelPower-S.parallelPower))<1e-12);
fold=repelem((1:2)',4); X=[M M]; p=repmat(u',2,1);
R=funCorrectPredictedTuning(X,p,fold,ones(8,1),eye(4),1,ref,'raw');
assert(max(abs(R.totalNoiseByFold(:)-.75))<1e-12);
assert(max(abs(R.parallelNoiseByFold(:)-.25))<1e-12);
assert(max(abs(R.totalPower-R.parallelPower-R.orthogonalPower))<1e-12);
fprintf('PASS test_funNoiseCorrectedTuning\n');
end
