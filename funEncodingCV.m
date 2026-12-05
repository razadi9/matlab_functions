function R=funEncodingCV(X,Y,foldID,options)
% Cross-validated neural encoding with optional nested representation choice.
% X: observations x features, cell of such matrices, or loader @(i) matrix.
% Y: observations x targets; foldID: caller-defined outer fold per observation.
% options: nRepresentations (required for loader), groups (optional recording
% group per observation), nestedCV (true), maxPC (256), lambda (.1), seed (1),
% oversample (24), powerIterations (1), precision ('single'), usePCA (true),
% standardize (true), progress (@(i,L) ... optional).
% Inner folds are the remaining supplied folds; every training split must
% contain each held-out normalization group. Use grouped folds for repeats.
% Outputs: raw/centered held-out predictions, fold and representation metrics,
% selectedLayerID (1-based representation index per fold and target), nPC,
% trainActive, innerSSE/innerR2, outerNPC/innerNPC. R2 uses zero baseline on
% centered responses. Ties choose the earliest representation.
% Seed for representation l: seed+100*l; inner pair i<j: +i*K+j; outer: +k.
% Example: R=funEncodingCV({X1,X2},Y,foldID,struct('groups',sessionID));
if nargin<4, options=struct(); end
if ~isfield(options,'seed'), options.seed=1; end
if ~isfield(options,'nestedCV'), options.nestedCV=true; end
[n,q]=size(Y); foldID=foldID(:);
assert(numel(foldID)==n&&~any(ismissing(foldID))&&all(isfinite(Y(:))));
[foldLabels,~,fold]=unique(foldID); K=numel(foldLabels);
assert(K>=2);
if isa(X,'function_handle')
    assert(isfield(options,'nRepresentations')); L=options.nRepresentations;
    loader=X;
elseif iscell(X)
    L=numel(X); loader=@(i) X{i};
else
    L=1; loader=@(~) X;
end
assert(isscalar(L)&&L>=1&&L==fix(L)&&L<=255,'Provide 1–255 representations.');
assert(L==1||options.nestedCV,'Multiple representations require nested selection.');
assert(~options.nestedCV||K>=3,'Nested CV requires at least three folds.');
if isfield(options,'groups')
    groups=options.groups(:);
    assert(numel(groups)==n&&~any(ismissing(groups)));
else
    groups=ones(n,1);
end
for i=1:K
    te=fold==i;
    assert(all(ismember(groups(te),groups(~te))),'Missing training group in outer fold.');
    if options.nestedCV
        for j=i+1:K
            te=fold==i|fold==j;
            assert(all(ismember(groups(te),groups(~te))),'Missing training group in inner fold.');
        end
    end
end
options.returnModel=false;
best=inf(K,q); selected=zeros(K,q,'uint8');
R.prediction=nan(n,q); R.predictionCentered=nan(n,q); R.responseCentered=nan(n,q);
R.trainActive=false(K,q); R.nPC=zeros(K,q);
R.layerR=nan(L,q); R.layerRRaw=R.layerR; R.layerR2=R.layerR;
R.layerFoldR=nan(K,q,L); R.layerFoldR2=R.layerFoldR; R.layerFoldRRaw=R.layerFoldR;
R.layerInnerR2=R.layerFoldR; R.layerInnerSSE=R.layerFoldR;
R.layerOuterNPC=zeros(K,L); R.layerInnerNPC=zeros(K,K,L);
for l=1:L
    if isfield(options,'progress')&&~isempty(options.progress), options.progress(l,L); end
    A=loader(l);
    assert(ismatrix(A)&&size(A,1)==n&&all(isfinite(A(:))));
    seed=options.seed+100*l;
    T=fitRepresentation(A,Y,fold,groups,K,options,seed);
    clear A
    R.layerR(l,:)=T.rCentered; R.layerRRaw(l,:)=T.rRaw; R.layerR2(l,:)=T.R2;
    R.layerFoldR(:,:,l)=T.foldR; R.layerFoldR2(:,:,l)=T.foldR2; R.layerFoldRRaw(:,:,l)=T.foldRRaw;
    R.layerInnerR2(:,:,l)=T.innerR2; R.layerInnerSSE(:,:,l)=T.innerSSE;
    R.layerOuterNPC(:,l)=T.nPC; R.layerInnerNPC(:,:,l)=T.innerNPC;
    if l==1, R.responseCentered=T.responseCentered;
    else, assert(isequaln(R.responseCentered,T.responseCentered),'Inconsistent target centering.'); end
    for k=1:K
        use=T.innerSSE(k,:)<best(k,:);
        if ~options.nestedCV, use=true(1,q); end
        te=fold==k;
        best(k,use)=T.innerSSE(k,use); selected(k,use)=uint8(l);
        R.prediction(te,use)=T.prediction(te,use);
        R.predictionCentered(te,use)=T.predictionCentered(te,use);
        R.trainActive(k,use)=T.trainActive(k,use); R.nPC(k,use)=T.nPC(k);
    end
    clear T
end
assert(all(selected(:)>0)&&all(isfinite(R.prediction(:))));
R.selectedLayerID=selected; R.foldLabels=foldLabels;
[R.rCentered,R.R2]=funPredictionMetrics(R.responseCentered,R.predictionCentered);
R.R2VsDayMean=R.R2; R.rRaw=funPredictionMetrics(Y,R.prediction);
R.foldR=nan(K,q); R.foldR2=R.foldR; R.foldRRaw=R.foldR;
for k=1:K
    te=fold==k;
    [R.foldR(k,:),R.foldR2(k,:)]=funPredictionMetrics(R.responseCentered(te,:),R.predictionCentered(te,:));
    R.foldRRaw(k,:)=funPredictionMetrics(Y(te,:),R.prediction(te,:));
end
end

function R=fitRepresentation(X,Y,fold,groups,K,options,seed)
[n,q]=size(Y);
R.innerSSE=zeros(K,q); R.innerSST=zeros(K,q); R.innerNPC=zeros(K,K);
if options.nestedCV
    for i=1:K-1
        for j=i+1:K
            te=fold==i|fold==j;
            [~,z,y,~,npc]=fitSplit(X,Y,groups,~te,te,options,seed+i*K+j);
            a=fold(te)==j; b=~a;
            R.innerSSE(i,:)=R.innerSSE(i,:)+sum((y(a,:)-z(a,:)).^2,1);
            R.innerSSE(j,:)=R.innerSSE(j,:)+sum((y(b,:)-z(b,:)).^2,1);
            R.innerSST(i,:)=R.innerSST(i,:)+sum(y(a,:).^2,1);
            R.innerSST(j,:)=R.innerSST(j,:)+sum(y(b,:).^2,1);
            R.innerNPC(i,j)=npc; R.innerNPC(j,i)=npc;
        end
    end
else
    R.innerSSE(:)=NaN;
end
R.predictionCentered=nan(n,q); R.responseCentered=nan(n,q);
R.prediction=nan(n,q); R.trainActive=false(K,q);
R.nPC=zeros(K,1); R.foldR=nan(K,q); R.foldR2=nan(K,q); R.foldRRaw=nan(K,q);
for k=1:K
    te=fold==k;
    [raw,z,y,active,npc]=fitSplit(X,Y,groups,~te,te,options,seed+k);
    R.predictionCentered(te,:)=z; R.responseCentered(te,:)=y;
    R.prediction(te,:)=raw; R.trainActive(k,:)=active; R.nPC(k)=npc;
    [R.foldR(k,:),R.foldR2(k,:)]=funPredictionMetrics(y,z);
    R.foldRRaw(k,:)=funPredictionMetrics(Y(te,:),raw);
end
assert(all(isfinite(R.prediction(:))));
if options.nestedCV, assert(all(isfinite(R.innerSSE(:)))); end
[R.rCentered,R.R2]=funPredictionMetrics(R.responseCentered,R.predictionCentered);
R.rRaw=funPredictionMetrics(Y,R.prediction);
R.innerR2=nan(size(R.innerSSE)); ok=R.innerSST>0;
R.innerR2(ok)=1-R.innerSSE(ok)./R.innerSST(ok);
end

function [raw,z,y,active,npc]=fitSplit(X,Y,groups,tr,te,options,seed)
options.seed=seed;
options.groupTrain=groups(tr); options.groupTest=groups(te);
[raw,~,I]=funPCARidgeFit(X(tr,:),Y(tr,:),X(te,:),options);
z=I.predictionCentered; y=double(Y(te,:))-I.muYTest;
active=I.trainActive; npc=I.nPC;
end
