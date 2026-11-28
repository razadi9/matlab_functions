function S = funImageResponseStats(x,imgID,nPerm,NImg)

if nargin < 3
    nPerm = 1e3;
end

if nargin < 4
    NImg = [];
end

x = double(x(:));
imgID = imgID(:);

if isempty(NImg)
    UImg = unique(imgID);
    NImg = cell(numel(UImg),1);
    for iImg = 1:numel(UImg)
        NImg{iImg} = find(imgID == UImg(iImg));
    end
end

assert(numel(x)==numel(imgID),'Trial count mismatch.')
assert(all(isfinite(x)),'Nonfinite response values.')

[p,tbl,~] = anova1(x,imgID,'off');

[r,rMedian] = funSplitHalfReliabilityImage(x,[],nPerm,NImg);

S = struct;
S.p = p;
S.F = tbl{2,5};
S.eta2 = tbl{2,2}/tbl{4,2};
S.means = cellfun(@(idx) mean(x(idx)),NImg);
S.r = r;
S.rMedian = rMedian;

end