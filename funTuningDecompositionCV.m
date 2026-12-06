function S=funTuningDecompositionCV(X,foldID,refMask,groupID,normalization)
% Cross-validated reference-parallel/orthogonal stimulus tuning power.
% X: time x stimulus x repetition; foldID: one fold per repetition.
% refMask: logical time-bin mask; groupID: stimulus x repetition groups.
% normalization: 'raw', 'dayMean', or 'dayZ' (default).
% Train-only group means at each time bin and one reference-window SD
% per group; common scaling preserves temporal profiles.
% Direction from training stimulus means; held-out repetition pair
% cross-products estimate reproducible power conditional on fitted direction.
% Power: mean squared centered response across stimuli. Signed estimates
% retained; fractions undefined for total <= 0. Independent test noise assumed.
if nargin<5||isempty(normalization), normalization='dayZ'; end
normalization=validatestring(normalization,{'raw','dayMean','dayZ'});
X=double(X); [nt,ni,nr]=size(X); foldID=foldID(:);
assert(ni>=2&&numel(foldID)==nr&&all(isfinite(X(:)))&&all(isfinite(foldID)));
refMask=logical(refMask(:)); assert(numel(refMask)==nt&&any(refMask));
assert(isequal(size(groupID),[ni nr])&&all(isfinite(groupID(:))));
[~,~,g]=unique(groupID(:)); g=reshape(g,ni,nr); D=max(g(:));
folds=unique(foldID); K=numel(folds); assert(K>=2);
S=struct('parallelPower',nan(nt,1),'orthogonalPower',nan(nt,1), ...
    'totalPower',nan(nt,1),'parallelGain',nan(nt,1), ...
    'parallelFraction',nan(nt,1),'orthogonalFraction',nan(nt,1), ...
    'referenceReliability',NaN,'referenceDirection',nan(ni,K), ...
    'referenceReliabilityByFold',nan(K,1),'nValidFolds',uint16(0), ...
    'referenceNorm',nan(K,1),'nZeroScaleGroups',zeros(K,1,'uint16'));
P=zeros(nt,1); T=P; G=P; n=0;
for k=1:K
    tr=find(foldID~=folds(k)); te=find(foldID==folds(k));
    assert(numel(tr)>=2&&numel(te)>=2,'Need at least two training and test repetitions.');
    A=reshape(X(:,:,tr),nt,[]); B=reshape(X(:,:,te),nt,[]);
    ga=reshape(g(:,tr),1,[]); gb=reshape(g(:,te),1,[]);
    if ~strcmp(normalization,'raw')
        assert(all(ismember(unique(gb),unique(ga))),'Held-out group has no training trials.');
        mu=zeros(nt,D); sd=zeros(1,D); ss=0; df=0;
        for d=1:D
            j=ga==d; nd=nnz(j); if nd==0, continue; end
            mu(:,d)=mean(A(:,j),2);
            v=mean(A(refMask,j),1); v=v-mean(v);
            ss=ss+sum(v.^2); df=df+max(0,nd-1);
            if nd>1, sd(d)=sqrt(sum(v.^2)/(nd-1)); end
        end
        A=A-mu(:,ga); B=B-mu(:,gb);
        if strcmp(normalization,'dayZ')
            pool=sqrt(ss/max(1,df)); if ~isfinite(pool)||pool<=0, pool=1; end
            bad=sd<=0|~isfinite(sd);
            S.nZeroScaleGroups(k)=uint16(nnz(bad(unique(ga))));
            sd(bad)=pool;
            A=A./sd(ga); B=B./sd(gb);
        end
    end
    A=reshape(A,nt,ni,numel(tr)); B=reshape(B,nt,ni,numel(te));
    A=A-mean(A,2); B=B-mean(B,2);
    u=reshape(mean(mean(A(refMask,:,:),1),3),ni,1);
    len=norm(u); S.referenceNorm(k)=len;
    if ~isfinite(len)||len<=0, continue; end
    u=u/len; S.referenceDirection(:,k)=u;
    % Descriptive reference stability: disjoint training halves sharing
    % training-fitted normalization, no attenuation correction.
    a=reshape(mean(mean(A(refMask,:,1:2:end),1),3),ni,1);
    b=reshape(mean(mean(A(refMask,:,2:2:end),1),3),ni,1);
    den=norm(a)*norm(b);
    if den>0, S.referenceReliabilityByFold(k)=max(-1,min(1,(a'*b)/den)); end
    gains=zeros(nt,numel(te));
    for j=1:numel(te), gains(:,j)=B(:,:,j)*u; end
    q=nchoosek(1:numel(te),2); p0=zeros(nt,1); t0=p0;
    for j=1:size(q,1)
        i1=q(j,1); i2=q(j,2);
        p0=p0+gains(:,i1).*gains(:,i2)/ni;
        t0=t0+sum(B(:,:,i1).*B(:,:,i2),2)/ni;
    end
    P=P+p0/size(q,1); T=T+t0/size(q,1);
    G=G+mean(gains,2)/sqrt(ni); n=n+1;
end
S.nValidFolds=uint16(n);
if n==0, return; end
S.parallelPower=P/n; S.totalPower=T/n;
S.orthogonalPower=S.totalPower-S.parallelPower;
S.parallelGain=G/n;
ok=isfinite(S.totalPower)&S.totalPower>0;
S.parallelFraction(ok)=S.parallelPower(ok)./S.totalPower(ok);
S.orthogonalFraction(ok)=S.orthogonalPower(ok)./S.totalPower(ok);
S.referenceReliability=mean(S.referenceReliabilityByFold,'omitnan');
end
