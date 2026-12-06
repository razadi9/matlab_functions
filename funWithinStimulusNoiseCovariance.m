function [C,df,days]=funWithinStimulusNoiseCovariance(X,stimulusID,groupID)
% Estimate trial-noise covariance in raw units from repeated stimuli.
% X: time x trials; stimulusID and groupID: trial-aligned numeric labels.
% Pool residual SSCP within stimulus x recording group, dividing by
% sum(n_cell-1). No pooling across groups unless caller chooses to do so.
X=double(X); [nt,n]=size(X); stimulusID=stimulusID(:); groupID=groupID(:);
assert(numel(stimulusID)==n&&numel(groupID)==n&&all(isfinite(X(:)))&& ...
    all(isfinite(stimulusID))&&all(isfinite(groupID)));
[days,~,d]=unique(groupID); D=numel(days);
C=nan(nt,nt,D); df=zeros(D,1);
for j=1:D
    J=d==j; A=X(:,J); [~,~,id]=unique(stimulusID(J));
    W=sparse((1:nnz(J))',id,1,nnz(J),max(id));
    count=full(sum(W,1));
    E=A-((A*W)./count)*W';
    df(j)=sum(count-1);
    if df(j)>0, C(:,:,j)=(E*E')/df(j); end
end
end
