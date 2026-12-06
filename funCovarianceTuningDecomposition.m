function S=funCovarianceTuningDecomposition(C,refMask)
% Decompose stimulus covariance after optional noise subtraction by caller.
% Signed total/residual power retained; no PSD projection or clipping.
% Parallel is a plug-in ratio; undefined if corrected reference power <=0.
C=double(C); nt=size(C,1); refMask=logical(refMask(:));
assert(isequal(size(C),[nt nt])&&numel(refMask)==nt&&any(refMask)&&all(isfinite(C(:))));
C=(C+C')/2; w=double(refMask)/nnz(refMask); c=C*w; v=w'*c;
S=struct('totalPower',diag(C),'parallelPower',nan(nt,1), ...
    'orthogonalPower',nan(nt,1),'parallelGain',nan(nt,1), ...
    'parallelFraction',nan(nt,1),'orthogonalFraction',nan(nt,1), ...
    'referencePower',v,'validReference',uint8(0),'minEigenvalue',min(eig(C)));
if v<=0||~isfinite(v), return; end
S.parallelGain=c/sqrt(v); S.parallelPower=S.parallelGain.^2;
S.orthogonalPower=S.totalPower-S.parallelPower; S.validReference=uint8(1);
J=S.totalPower>0; S.parallelFraction(J)=S.parallelPower(J)./S.totalPower(J);
S.orthogonalFraction(J)=S.orthogonalPower(J)./S.totalPower(J);
end
