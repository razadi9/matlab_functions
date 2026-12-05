function [Yhat,Model,Info]=funPCARidgeFit(Xtrain,Ytrain,Xtest,options)
% Train-only PCA, group centering, score scaling and multivariate ridge.
% Xtrain/Xtest: observations x features; Ytrain: observations x targets.
% Yhat: raw predictions, in test observation order.
% Model: optional reproducible fit (group labels/means, V, scale, beta).
% Info: predictionCentered, trainActive, nPC, muYTest (for CV metrics).
% options: maxPC (256), lambda (.1), seed (1), oversample (24),
% powerIterations (1), groupTrain/groupTest (default one global group),
% standardize (true), usePCA (true), precision ('single'), returnModel (true).
% Inputs must be finite real values. Groups in test must appear in training.
% targetDayZ (false): train-group target z-scores, inverse-transform predictions.
% No unseen-group baseline is inferred; usePCA=false is for modest feature counts.
% No target values from the test set are passed into this function.
% Example: Yhat=funPCARidgeFit(Xtrain,Ytrain,Xtest,struct('maxPC',64));
if nargin<4, options=struct(); end
defaults=struct('maxPC',256,'lambda',0.1,'seed',1,'oversample',24, ...
    'powerIterations',1,'standardize',true,'usePCA',true, ...
    'precision','single','returnModel',true,'targetDayZ',false);
names=fieldnames(defaults);
for j=1:numel(names)
    if ~isfield(options,names{j}), options.(names{j})=defaults.(names{j}); end
end
[n,p]=size(Xtrain); q=size(Ytrain,2); nt=size(Xtest,1);
assert(n>=2&&size(Ytrain,1)==n&&size(Xtest,2)==p&&nt>=1&&q>=1);
assert(isscalar(options.lambda)&&isfinite(options.lambda)&&options.lambda>0);
assert(ismember(string(options.precision),["single","double"]));
if ~isfield(options,'groupTrain')&&~isfield(options,'groupTest')
    dtr=ones(n,1); dte=ones(nt,1); groups=1;
else
    assert(isfield(options,'groupTrain')&&isfield(options,'groupTest'));
    gt=options.groupTrain(:); ge=options.groupTest(:);
    assert(numel(gt)==n&&numel(ge)==nt&&~any(ismissing(gt))&&~any(ismissing(ge)));
    [groups,~,dtr]=unique(gt);
    [ok,dte]=ismember(ge,groups);
    assert(all(ok),'Every test group must occur in training.');
end
D=numel(groups);
A=cast(Xtrain,options.precision); B=double(Ytrain);
clear Xtrain Ytrain
muX=zeros(D,p,'like',A); muY=zeros(D,q);
active=false(1,q);
for d=1:D
    j=dtr==d;
    muX(d,:)=mean(A(j,:),1);
    muY(d,:)=mean(B(j,:),1);
    rows=find(j); active=active|any(B(j,:)~=B(rows(1),:),1);
end
A=A-muX(dtr,:); B=B-muY(dtr,:);
if options.targetDayZ
    % Within-day sample SD from training observations only. Constant/singleton
    % day-target pairs use the pooled within-day training SD; wholly constant
    % targets use unit scale. No held-out neural response affects the fit.
    sdY=zeros(D,q); dof=0;
    for d=1:D
        j=dtr==d; nd=nnz(j);
        if nd>1, sdY(d,:)=sqrt(sum(B(j,:).^2,1)/(nd-1)); end
        dof=dof+max(0,nd-1);
    end
    pooled=sqrt(sum(B.^2,1)/max(1,dof));
    pooled(~isfinite(pooled)|pooled<=0)=1;
    for d=1:D
        bad=~isfinite(sdY(d,:))|sdY(d,:)<=0;
        sdY(d,bad)=pooled(bad);
    end
    B=B./sdY(dtr,:);
end
if options.usePCA
    [V,~,nPC]=funRandomizedPCA(A,options.maxPC,options);
    if nPC==0, Z=zeros(size(A,1),0); else, Z=double(A*V); end
else
    V=[]; nPC=p; Z=double(A);
end
clear A
scale=sqrt(mean(Z.^2,1));
ok=isfinite(scale)&scale>0;
if ~options.standardize, scale(ok)=1; end
Z=Z(:,ok)./scale(ok);
if options.usePCA, V=V(:,ok); end
scale=scale(ok); nPC=nnz(ok);
pred=zeros(nt,q); beta=zeros(nPC,q);
if nPC>0
    G=Z'*Z/size(Z,1)+options.lambda*eye(nPC);
    U=chol(G); beta=U\(U'\(Z'*B/size(Z,1)));
    T=cast(Xtest,options.precision)-muX(dte,:);
    if options.usePCA, T=T*V; else, T=T(:,ok); end
    pred=(double(T)./scale)*beta;
    assert(all(isfinite(pred(:))));
end
% Keep existing output and metric semantics in original response units.
if options.targetDayZ, pred=pred.*sdY(dte,:); end
Info=struct('predictionCentered',pred,'trainActive',active,'nPC',nPC, ...
    'muYTest',muY(dte,:));
Yhat=pred+Info.muYTest;
Model=[];
if nargout>=2&&options.returnModel
    Model=struct('groups',groups,'muX',muX,'muY',muY,'V',V, ...
        'keep',ok,'scale',scale,'beta',beta,'usePCA',options.usePCA, ...
        'precision',options.precision);
    if options.targetDayZ, Model.sdY=sdY; end
end
end
