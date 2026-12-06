function [A,B,testScale,nFallback]=funNormalizeResponseGroups(A,B,ga,gb,refMask,mode)
% Train-only group centering per time bin and common reference-window SD.
% A/B: time x training/test observations. ga/gb: numeric group labels.
% testScale is the SD applied to each test trial (ones for raw/dayMean).
% Zero SD uses pooled within-group training SD, or 1 if entirely constant.
mode=validatestring(mode,{'raw','dayMean','dayZ'});
A=double(A); B=double(B); ga=ga(:)'; gb=gb(:)';
nt=size(A,1); refMask=logical(refMask(:));
assert(size(B,1)==nt&&numel(refMask)==nt&&any(refMask));
assert(numel(ga)==size(A,2)&&numel(gb)==size(B,2));
testScale=ones(1,numel(gb)); nFallback=uint16(0);
if strcmp(mode,'raw'), return; end
[groups,~,ga]=unique(ga); ga=ga(:)';
[ok,gb]=ismember(gb,groups); assert(all(ok),'Held-out group has no training trials.');
D=numel(groups); mu=zeros(nt,D); sd=zeros(1,D); ss=0; df=0;
for d=1:D
    j=ga==d; nd=nnz(j);
    mu(:,d)=mean(A(:,j),2);
    v=mean(A(refMask,j),1); v=v-mean(v);
    ss=ss+sum(v.^2); df=df+max(0,nd-1);
    if nd>1, sd(d)=sqrt(sum(v.^2)/(nd-1)); end
end
A=A-mu(:,ga); B=B-mu(:,gb);
if strcmp(mode,'dayZ')
    pool=sqrt(ss/max(1,df)); if ~isfinite(pool)||pool<=0, pool=1; end
    bad=sd<=0|~isfinite(sd); nFallback=uint16(nnz(bad));
    sd(bad)=pool; testScale=sd(gb);
    A=A./sd(ga); B=B./testScale;
end
end
