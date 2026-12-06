function S=funCorrectUniqueTuning(X,day,noise,noiseDays,refMask,normalization)
% All-trial observed covariance minus transferred within-stimulus noise.
% Day-centered covariance with divisor N: independent noise contributes
% (n_d-1)/N times the day-specific covariance in normalized units.
day=day(:); noiseDays=noiseDays(:); n=size(X,2); nt=size(X,1);
assert(numel(day)==n&&size(noise,1)==nt&&size(noise,2)==nt&&size(noise,3)==numel(noiseDays));
assert(all(isfinite(noise(:)))&&all(ismember(day,noiseDays)));
[Z,~,scale,nFallback]=funNormalizeResponseGroups(X,X,day,day,refMask,normalization);
Z=Z-mean(Z,2); C=Z*Z'/n; N=zeros(nt); D=numel(noiseDays);
S=struct('dayTrialCount',zeros(D,1),'dayScale',nan(D,1),'nZeroScaleGroups',nFallback);
for d=1:D
    J=day==noiseDays(d); nd=nnz(J); S.dayTrialCount(d)=nd;
    if nd==0, continue; end
    sd=scale(find(J,1)); S.dayScale(d)=sd;
    weight=nd-1;
    if strcmp(normalization,'raw'), weight=nd*(1-1/n); end
    N=N+weight/n*noise(:,:,d)/sd^2;
end
R=funCovarianceTuningDecomposition(C-N,refMask);
names=fieldnames(R); for j=1:numel(names), S.(names{j})=R.(names{j}); end
S.observedCovariance=C; S.noiseCovariance=N; S.signalCovariance=(C-N+(C-N)')/2;
end
