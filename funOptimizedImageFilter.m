function w = funOptimizedImageFilter(B,W,P,lambda,lambdaSmooth)
% Signed unit-norm filter maximizing regularized Fisher/ANOVA ratio.
% B, W are training-only between/within-image scatter; P is PSD penalty.
% Ridge and first-difference penalty scale with average within-image scatter.
p = size(B,1); w = nan(p,1);
B = (double(B)+double(B)')/2; W = (double(W)+double(W)')/2;
scale = trace(W)/p;
if ~isfinite(scale) || scale<=0, scale=trace(B)/p; end
if ~isfinite(scale) || scale<=0 || trace(B)<=0, return; end
D = W+scale*(lambda*eye(p)+lambdaSmooth*full(P));
[L,flag] = chol((D+D')/2,'lower');
if flag~=0, error('Regularized within-image matrix is not positive definite.'); end
A = (L\B)/L'; A = (A+A')/2;
if p<=200
    [V,d] = eig(A,'vector'); [~,i]=max(d); v=V(:,i);
else
    opts=struct('tol',1e-7,'maxit',500,'v0',sin((1:p)'*sqrt(2)));
    [v,~,flag] = eigs(A,1,'largestreal',opts);
    if flag~=0
        [V,d]=eig(A,'vector'); [~,i]=max(d); v=V(:,i);
    end
end
w=L'\v; w=w/norm(w);
[~,i]=max(abs(w)); if w(i)<0, w=-w; end
end
