function [V,s,nPC]=funRandomizedPCA(A,k,options)
% Randomized PCA of an ALREADY centered observations-by-features matrix.
% A: single/double training matrix; k: maximum component count.
% options: seed (1), oversample (24), powerIterations (1).
% V: feature-by-retained-component loadings; s: approximate singular values
% (all computed values); nPC: numerical rank capped at k.
% Center training data before calling; never fit on held-out observations.
% Example: mu=mean(Xtrain,1); V=funRandomizedPCA(Xtrain-mu,128);
%          Ztest=(Xtest-mu)*V;
if nargin<3, options=struct(); end
if ~isfield(options,'seed'), options.seed=1; end
if ~isfield(options,'oversample'), options.oversample=24; end
if ~isfield(options,'powerIterations'), options.powerIterations=1; end
assert(isfloat(A)&&ismatrix(A)&&size(A,1)>=2&&size(A,2)>=1);
assert(isscalar(k)&&isfinite(k)&&k>=1&&k==fix(k));
assert(isscalar(options.oversample)&&options.oversample>=0&&options.oversample==fix(options.oversample));
assert(isscalar(options.powerIterations)&&options.powerIterations>=0&&options.powerIterations==fix(options.powerIterations));
k=min([k,size(A,1)-1,size(A,2)]);
ell=min([k+options.oversample,size(A,1)-1,size(A,2)]);
stream=RandStream('mt19937ar','Seed',options.seed);
Omega=cast(randn(stream,size(A,2),ell),'like',A);
[Q,~]=qr(A*Omega,0);
for i=1:options.powerIterations
    [Q,~]=qr(A*(A'*Q),0);
end
[~,S,V]=svd(Q'*A,'econ');
s=diag(S); tol=max(size(A))*eps(class(A))*max(s);
nPC=min(k,nnz(s>tol));
V=V(:,1:nPC);
end
