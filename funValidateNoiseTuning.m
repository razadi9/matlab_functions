function S=funValidateNoiseTuning(X,day,foldID,refMask,normalization)
% Calibration on disjoint training repetitions, single-presentation
% pseudo-datasets from each held-out repetition. Compare covariance-level
% correction with independent held-out cross-products on the same folds.
% X: time x stimuli x repetitions. day: stimuli x repetitions.
X=double(X); [nt,ni,nr]=size(X); foldID=foldID(:);
assert(isequal(size(day),[ni nr])&&numel(foldID)==nr&&ni>1);
folds=unique(foldID); K=numel(folds); stim=repmat((1:ni)',1,nr);
O=zeros(nt); N=O; C=O; n=0; nc=0;
S=struct('validFold',zeros(K,1,'uint8'),'noiseDFMin',zeros(K,1));
for k=1:K
    tr=find(foldID~=folds(k)); te=find(foldID==folds(k));
    assert(numel(tr)>=2&&numel(te)>=2);
    A=reshape(X(:,:,tr),nt,[]); B=reshape(X(:,:,te),nt,[]);
    ga=reshape(day(:,tr),[],1); gb=reshape(day(:,te),[],1);
    [Q,df,days]=funWithinStimulusNoiseCovariance(A,reshape(stim(:,tr),[],1),ga);
    S.noiseDFMin(k)=min(df);
    if any(df<=0)||~all(ismember(gb,days)), continue; end
    [~,B,scale]=funNormalizeResponseGroups(A,B,ga,gb,refMask,normalization);
    B=reshape(B,nt,ni,[]); B=B-mean(B,2);
    scale=reshape(scale,ni,[]); gb=reshape(gb,ni,[]);
    for j=1:numel(te)
        V=B(:,:,j); O=O+V*V'/ni;
        for d=1:numel(days)
            J=gb(:,j)==days(d);
            N=N+(1-1/ni)*sum(1./scale(J,j).^2)/ni*Q(:,:,d);
        end
        n=n+1;
    end
    pairs=nchoosek(1:numel(te),2);
    for j=1:size(pairs,1)
        A1=B(:,:,pairs(j,1)); B1=B(:,:,pairs(j,2));
        C=C+(A1*B1'+B1*A1')/(2*ni); nc=nc+1;
    end
    S.validFold(k)=1;
end
S.nValidFolds=uint16(nnz(S.validFold));
S.observedCovariance=nan(nt); S.noiseCovariance=nan(nt);
S.correctedCovariance=nan(nt); S.crossCovariance=nan(nt);
if n==0
    S.corrected=struct('totalPower',nan(nt,1),'parallelPower',nan(nt,1),'orthogonalPower',nan(nt,1),'validReference',uint8(0));
    S.cross=S.corrected; return;
end
S.observedCovariance=O/n; S.noiseCovariance=N/n; S.correctedCovariance=O/n-N/n;
S.crossCovariance=C/nc;
S.corrected=funCovarianceTuningDecomposition(S.correctedCovariance,refMask);
S.cross=funCovarianceTuningDecomposition(S.crossCovariance,refMask);
end
