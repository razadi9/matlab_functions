function S=funCorrectPredictedTuning(X,pred,foldID,day,noise,noiseDays,refMask,normalization)
% Noise correction for an independently model-predicted reference.
% Use original outer folds and training-derived normalization. Conditional
% on held-out reference and fixed train-derived transforms, centered total
% noise uses (1-1/m)/m; projection noise uses u_i^2/m (u sums to zero).
X=double(X); [nt,n]=size(X); pred=pred(:); day=day(:); foldID=foldID(:); noiseDays=noiseDays(:);
assert(numel(pred)==n&&numel(day)==n&&numel(foldID)==n&&all(isfinite(pred)));
assert(all(isfinite(noise(:)))&&all(ismember(day,noiseDays)));
folds=unique(foldID); K=numel(folds);
S=struct('totalPowerByFold',nan(nt,K),'parallelPowerByFold',nan(nt,K), ...
    'totalNoiseByFold',nan(nt,K),'parallelNoiseByFold',nan(nt,K), ...
    'observedTotalByFold',nan(nt,K),'observedParallelByFold',nan(nt,K), ...
    'parallelGainByFold',nan(nt,K),'nTrialsByFold',zeros(K,1),'validFold',zeros(K,1,'uint8'));
for k=1:K
    te=foldID==folds(k); tr=~te; m=nnz(te); S.nTrialsByFold(k)=m;
    [~,B,scale]=funNormalizeResponseGroups(X(:,tr),X(:,te),day(tr),day(te),refMask,normalization);
    u=pred(te)./scale(:); u=u-mean(u); len=norm(u);
    if len<=0||~isfinite(len)||m<2, continue; end
    u=u/len; B=B-mean(B,2); g=B*u/sqrt(m);
    v=zeros(nt,1); p=v; ds=day(te);
    for d=1:numel(noiseDays)
        J=ds==noiseDays(d); if ~any(J), continue; end
        variance=diag(noise(:,:,d));
        v=v+(1-1/m)/m*sum(1./scale(J).^2)*variance;
        p=p+sum(u(J).^2./scale(J)'.^2)/m*variance;
    end
    S.observedTotalByFold(:,k)=mean(B.^2,2); S.observedParallelByFold(:,k)=g.^2;
    S.totalNoiseByFold(:,k)=v; S.parallelNoiseByFold(:,k)=p;
    S.totalPowerByFold(:,k)=S.observedTotalByFold(:,k)-v;
    S.parallelPowerByFold(:,k)=g.^2-p; S.parallelGainByFold(:,k)=g; S.validFold(k)=1;
end
J=S.validFold>0; S.nValidFolds=uint16(nnz(J)); S.nTrialsIndividual=sum(S.nTrialsByFold(J));
S.totalPower=nan(nt,1); S.parallelPower=S.totalPower; S.parallelGain=S.totalPower;
if any(J)
    w=S.nTrialsByFold(J)/sum(S.nTrialsByFold(J));
    S.totalPower=S.totalPowerByFold(:,J)*w; S.parallelPower=S.parallelPowerByFold(:,J)*w;
    S.parallelGain=S.parallelGainByFold(:,J)*w;
end
S.orthogonalPower=S.totalPower-S.parallelPower;
S.parallelFraction=nan(nt,1); S.orthogonalFraction=nan(nt,1);
ok=S.totalPower>0; S.parallelFraction(ok)=S.parallelPower(ok)./S.totalPower(ok);
S.orthogonalFraction(ok)=S.orthogonalPower(ok)./S.totalPower(ok);
S.validReference=uint8(all(J));
end
