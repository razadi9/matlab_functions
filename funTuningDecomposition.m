function S=funTuningDecomposition(X,refMask)
% Descriptive decomposition of observed stimulus responses (no CV).
% X: time x stimuli, already normalized as desired.
% refMask: logical time-bin mask defining a global tuning profile.
% Power is mean squared centered response across stimuli, including noise.
% The covariance uses divisor nStimuli, consistent with mean-square power.
X=double(X); [nt,n]=size(X);
refMask=logical(refMask(:));
assert(n>=2&&numel(refMask)==nt&&any(refMask)&&all(isfinite(X(:))));
X=X-mean(X,2);
C=(X*X')/n; C=(C+C')/2;
w=double(refMask)/nnz(refMask);
v=w'*C*w; r=mean(X(refMask,:),1);
len=norm(r);
S=struct('observedCovariance',C,'referenceNorm',len, ...
    'referencePower',max(0,v),'validReference',uint8(0), ...
    'totalPower',diag(C),'parallelPower',nan(nt,1), ...
    'orthogonalPower',nan(nt,1),'parallelGain',nan(nt,1), ...
    'parallelFraction',nan(nt,1),'orthogonalFraction',nan(nt,1));
if ~isfinite(len)||len<=0, return; end
u=r'/len;
g=X*u/sqrt(n);
S.parallelGain=g; S.parallelPower=g.^2;
% Explicit residual avoids subtractive cancellation and gives nonnegative
% observed (not cross-validated) power even in the exactly parallel case.
S.orthogonalPower=mean((X-(g*sqrt(n))*u').^2,2);
S.validReference=uint8(1);
ok=S.totalPower>0;
S.parallelFraction(ok)=S.parallelPower(ok)./S.totalPower(ok);
S.orthogonalFraction(ok)=S.orthogonalPower(ok)./S.totalPower(ok);
assert(max(abs(S.totalPower-S.parallelPower-S.orthogonalPower)) ...
    <=1e-10*max(1,max(S.totalPower)),'Power decomposition mismatch.');
end
