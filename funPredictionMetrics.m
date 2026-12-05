function [r,R2]=funPredictionMetrics(Y,Z)
% Column-wise Pearson correlation and R2 relative to zero.
% Undefined constant profiles or zero baseline energy return NaN.
a=Y-mean(Y,1); b=Z-mean(Z,1);
den=sqrt(sum(a.^2,1).*sum(b.^2,1));
r=nan(1,size(Y,2)); ok=den>0&isfinite(den);
r(ok)=max(-1,min(1,sum(a(:,ok).*b(:,ok),1)./den(ok)));
if nargout>1
    den=sum(Y.^2,1); R2=nan(1,size(Y,2)); ok=den>0&isfinite(den);
    R2(ok)=1-sum((Y(:,ok)-Z(:,ok)).^2,1)./den(ok);
end
end
