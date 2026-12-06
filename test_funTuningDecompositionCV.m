function test_funTuningDecompositionCV
% No-write synthetic geometry, gain and signed cross-product checks.
u=[1 -1 0 0]/sqrt(2); v=[0 0 1 -1]/sqrt(2);
X=repmat([2*u;3*v;2*u+3*v;-u;zeros(1,4)],1,1,30);
fold=mod((0:29)',10)+1; mask=logical([1 0 0 0 0]); groups=ones(4,30);
S=funTuningDecompositionCV(X,fold,mask,groups,'raw');
assert(max(abs(S.parallelPower-[4;0;4;1;0]/4))<1e-12);
assert(max(abs(S.orthogonalPower-[0;9;9;0;0]/4))<1e-12);
assert(max(abs(S.totalPower-[4;9;13;1;0]/4))<1e-12);
assert(abs(S.parallelGain(4)+0.5)<1e-12&&S.nValidFolds==10);
assert(abs(S.referenceReliability-1)<1e-12);
groups(:,16:end)=2; Y=X; Y(:,:,16:end)=5*Y(:,:,16:end)+30;
Z=funTuningDecompositionCV(Y,fold,mask,groups,'dayZ');
assert(all(isfinite(Z.totalPower))&&Z.nValidFolds==10);
assert(max(abs(Z.orthogonalPower([1 4 5])))<1e-12);
assert(max(abs(Z.totalPower-Z.parallelPower-Z.orthogonalPower))<1e-12);
Y=X; Y(2,:,:)=0; Y(2,:,1)=3*v; Y(2,:,11)=-3*v;
R=funTuningDecompositionCV(Y,fold,mask,ones(4,30),'raw');
assert(R.orthogonalPower(2)<0);
fprintf('PASS test_funTuningDecompositionCV\n');
end
