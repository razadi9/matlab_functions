function S=funPredictedTuningDecompositionCV(X,pred,foldID,dayID,refMask,groupID,halfID,nGroups,normalization)
% Held-out model-reference tuning decomposition for singly presented stimuli.
% X: time x observations; pred: held-out prediction minus TRAIN group mean,
% in original response units (not standardized). foldID: outer model folds.
% groupID: prediction-defined pseudo-stimulus labels 1:nGroups within fold;
% halfID: independent disjoint test halves (1/2). Zero labels = unavailable.
% Grouped cross-products estimate reproducible prediction-ranked group tuning,
% not the variance of individual-image tuning. Distinct stimuli in halves;
% assumes approximately exchangeable group draws and independent trial noise.
% Individual-image signed gain is retained; individual squared powers are
% descriptive, noise-contaminated. Never fit a reference on test responses.
if nargin<9||isempty(normalization), normalization='dayZ'; end
normalization=validatestring(normalization,{'dayZ','dayMean','raw'});
X=double(X); [nt,n]=size(X); pred=double(pred(:)); foldID=foldID(:);
dayID=dayID(:); groupID=double(groupID(:)); halfID=double(halfID(:));
assert(all([numel(pred),numel(foldID),numel(dayID),numel(groupID),numel(halfID)]==n));
assert(all(isfinite(X(:)))&&all(isfinite(pred))&&all(isfinite(foldID))&&all(isfinite(dayID)));
assert(isscalar(nGroups)&&nGroups>=2&&nGroups==fix(nGroups));
assert(all(ismember(groupID,0:nGroups))&&all(ismember(halfID,0:2))&& ...
    all((groupID>0)==(halfID>0)));
refMask=logical(refMask(:)); assert(numel(refMask)==nt&&any(refMask));
folds=unique(foldID); K=numel(folds); assert(K>=2);
S=struct('parallelPowerByFold',nan(nt,K),'totalPowerByFold',nan(nt,K), ...
    'parallelGainByFold',nan(nt,K),'groupReferenceAgreementByFold',nan(K,1), ...
    'referenceDirection',nan(nGroups,K),'nGroupHalf',zeros(nGroups,2,K,'uint32'), ...
    'nValidFolds',uint16(0),'nValidImageFolds',uint16(0), ...
    'nTrialsByFold',zeros(K,1,'uint32'),'nZeroScaleGroups',zeros(K,1,'uint16'), ...
    'imageParallelGainByFold',nan(nt,K),'imageParallelObservedPowerByFold',nan(nt,K), ...
    'imageTotalObservedPowerByFold',nan(nt,K),'validFold',zeros(K,1,'uint8'), ...
    'validImageFold',zeros(K,1,'uint8'));
for k=1:K
    te=foldID==folds(k); tr=~te; m=nnz(te);
    S.nTrialsByFold(k)=uint32(m);
    [~,B,scale,S.nZeroScaleGroups(k)]=funNormalizeResponseGroups( ...
        X(:,tr),X(:,te),dayID(tr),dayID(te),refMask,normalization);
    score=pred(te)./scale(:); u=score-mean(score); len=norm(u);
    if len>0&&isfinite(len)&&m>=2
        u=u/len; V=B-mean(B,2); gain=V*u;
        S.imageParallelGainByFold(:,k)=gain/sqrt(m);
        S.imageParallelObservedPowerByFold(:,k)=gain.^2/m;
        S.imageTotalObservedPowerByFold(:,k)=mean(V.^2,2);
        S.validImageFold(k)=1;
    end
    lab=groupID(te); half=halfID(te);
    if any(lab==0), continue; end
    W=sparse((1:m)',lab,ones(m,1),m,nGroups);
    count=full(sum(W,1)); if any(count==0), continue; end
    ref=(score'*W)./count; u=ref(:)-mean(ref);
    len=norm(u); if ~isfinite(len)||len<=0, continue; end
    u=u/len;
    means=cell(1,2);
    for h=1:2
        J=half==h; Wh=W(J,:); c=full(sum(Wh,1));
        S.nGroupHalf(:,h,k)=uint32(c(:));
        if any(c==0), break; end
        M=(B(:,J)*Wh)./c;
        means{h}=M-mean(M,2);
    end
    if any(cellfun(@isempty,means)), continue; end
    A=means{1}; C=means{2}; a=A*u; b=C*u;
    S.parallelPowerByFold(:,k)=a.*b/nGroups;
    S.totalPowerByFold(:,k)=sum(A.*C,2)/nGroups;
    S.parallelGainByFold(:,k)=(a+b)/(2*sqrt(nGroups));
    x=mean(A(refMask,:),1); y=mean(C(refMask,:),1); den=norm(x)*norm(y);
    if den>0, S.groupReferenceAgreementByFold(k)=max(-1,min(1,x*y'/den)); end
    S.referenceDirection(:,k)=u; S.validFold(k)=1;
end
S.nValidFolds=uint16(nnz(S.validFold)); S.nValidImageFolds=uint16(nnz(S.validImageFold));
S.nTrialsGrouped=sum(double(S.nTrialsByFold(S.validFold>0)));
S.nTrialsIndividual=sum(double(S.nTrialsByFold(S.validImageFold>0)));
% Equal outer-fold weights for group power; direct image summaries weighted
% by held-out image counts. Never mix reference directions across folds.
S.parallelPower=mean(S.parallelPowerByFold,2,'omitnan');
S.totalPower=mean(S.totalPowerByFold,2,'omitnan');
S.orthogonalPower=S.totalPower-S.parallelPower;
S.parallelGain=mean(S.parallelGainByFold,2,'omitnan');
S.parallelFraction=nan(nt,1); S.orthogonalFraction=nan(nt,1);
ok=S.totalPower>0&isfinite(S.totalPower);
S.parallelFraction(ok)=S.parallelPower(ok)./S.totalPower(ok);
S.orthogonalFraction(ok)=S.orthogonalPower(ok)./S.totalPower(ok);
S.groupReferenceAgreement=mean(S.groupReferenceAgreementByFold,'omitnan');
J=S.validImageFold>0; w=double(S.nTrialsByFold(J)); w=w/sum(w);
S.imageParallelGain=nan(nt,1); S.imageParallelObservedPower=nan(nt,1); S.imageTotalObservedPower=nan(nt,1);
if any(J)
    S.imageParallelGain=S.imageParallelGainByFold(:,J)*w;
    S.imageParallelObservedPower=S.imageParallelObservedPowerByFold(:,J)*w;
    S.imageTotalObservedPower=S.imageTotalObservedPowerByFold(:,J)*w;
end
S.imageOrthogonalObservedPower=S.imageTotalObservedPower-S.imageParallelObservedPower;
end
