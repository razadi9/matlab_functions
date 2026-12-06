function test_funTuningDecomposition
u=[1 -1 0 0]/sqrt(2); v=[0 0 1 -1]/sqrt(2);
X=[2*u;3*v;2*u+3*v;-u;zeros(1,4)];
ref=logical([1 0 0 0 0]);
S=funTuningDecomposition(X,ref);
assert(S.validReference==1);
assert(max(abs(S.parallelPower-[4;0;4;1;0]/4))<1e-12);
assert(max(abs(S.orthogonalPower-[0;9;9;0;0]/4))<1e-12);
assert(max(abs(S.totalPower-[4;9;13;1;0]/4))<1e-12);
assert(abs(S.parallelGain(4)+.5)<1e-12);
assert(max(abs(diag(S.observedCovariance)-S.totalPower))<1e-12);
R=funTuningDecomposition(X+10,ref);
assert(max(abs(R.parallelPower-S.parallelPower))<1e-12);
R=funTuningDecomposition(zeros(5,4),ref);
assert(R.validReference==0&&all(isnan(R.parallelPower))&&all(R.totalPower==0));
fprintf('PASS test_funTuningDecomposition\n');
end
