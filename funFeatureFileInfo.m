function [F,row,names]=funFeatureFileInfo(f,imageIDs,layers,options)
% Read feature-file metadata and map requested identifiers without loading
% feature matrices. Compatible with python_functions/feature_h5.py and TVSD v2.
% f: HDF5 path; imageIDs: requested IDs (empty returns all in stored order);
% layers: all stored layer names in featureDimensions order.
% options: fid (caller-owned read handle), normalizeID (function on strings),
% expectedVersion/Grid/InputSize/Dimensions/WeightsSHA256 (optional exact checks),
% requireProvenance (false), verifyStable (false: hash before/after if true).
% F: numeric feature metadata incl. featureFileSHA256; row: one-based indices
% in requested order, repeated requested IDs allowed; names: canonical catalog.
% Example: [F,row]=funFeatureFileInfo('features.h5',IDs,{'relu1','fc6'});
% A=funH5ReadFields('features.h5',{'/relu1'}); X=single(A{1}(:,row)');
if nargin<4, options=struct(); end
if ~isfield(options,'requireProvenance'), options.requireProvenance=false; end
if ~isfield(options,'verifyStable'), options.verifyStable=false; end
if ~isfield(options,'normalizeID'), options.normalizeID=@(s) s; end
layers=cellstr(string(layers(:)));
assert(~isempty(layers)&&numel(unique(layers))==numel(layers));
if options.verifyStable, before=fileDigest(f); end
if isfield(options,'fid')&&~isempty(options.fid)
    fid=options.fid;
else
    fid=funH5Open(f); guard=onCleanup(@() H5F.close(fid)); %#ok<NASGU>
end
v=funH5ReadFields(f,{'/extractionComplete','/imageNames','/featureDimensions'},fid);
assert(isscalar(v{1})&&v{1}==1,'Incomplete feature file.');
B=v{2}; dims=double(v{3}(:));
assert(isa(B,'uint8')&&numel(dims)==numel(layers)&&all(dims>0));
names=strings(size(B,2),1);
for j=1:size(B,2)
    x=B(:,j); names(j)=string(native2unicode(x(x~=0)','UTF-8'));
end
names=options.normalizeID(names); names=string(names(:));
assert(all(~ismissing(names)&strlength(names)>0)&&numel(unique(names))==numel(names), ...
    'Invalid or duplicate feature identifiers.');
if isempty(imageIDs), row=(1:numel(names))'; else
    wanted=options.normalizeID(string(imageIDs(:))); wanted=string(wanted(:));
    [ok,row]=ismember(wanted,names);
    if ~all(ok), error('Missing %d image identifiers. First: %s',nnz(~ok),wanted(find(~ok,1))); end
end
for j=1:numel(layers)
    did=H5D.open(fid,['/' layers{j}]); closeData=onCleanup(@() H5D.close(did));
    sid=H5D.get_space(did); closeSpace=onCleanup(@() H5S.close(sid));
    % Low-level HDF5 returns rank first, then extents in C order.
    [rank,sz]=H5S.get_simple_extent_dims(sid);
    assert(rank==2&&isequal(flip(double(sz(:))),[dims(j);numel(names)]), ...
        'Invalid feature shape: %s (expected MATLAB size %d x %d, HDF5 extents %s).', ...
        layers{j},dims(j),numel(names),mat2str(double(sz)));
    clear closeSpace closeData
end
F=struct('featureDimensions',dims,'featureRowIndex',uint32(row(:)));
fields={'featureVersion','spatialGrid','inputSize','weightsSHA256'};
checks={'expectedVersion','expectedGrid','expectedInputSize','expectedWeightsSHA256'};
for j=1:numel(fields)
    path=['/' fields{j}];
    if funH5Exists(f,path,fid)
        x=funH5ReadFields(f,{path},fid); x=x{1};
        if strcmp(fields{j},'weightsSHA256'), x=reshape(uint8(x),[],1);
        else, x=double(x); end
        F.(fields{j})=x;
    elseif isfield(options,checks{j})||options.requireProvenance
        error('Missing required metadata: %s',path);
    end
    if isfield(options,checks{j})
        expected=options.(checks{j});
        if isvector(expected), expected=expected(:); actual=F.(fields{j}); actual=actual(:);
        else, actual=F.(fields{j}); end
        if ~strcmp(fields{j},'weightsSHA256'), expected=double(expected); end
        assert(isequal(actual,expected),'Feature metadata mismatch: %s',path);
    end
end
if options.requireProvenance, assert(numel(F.weightsSHA256)==32); end
if isfield(options,'expectedDimensions'), assert(isequal(dims,double(options.expectedDimensions(:)))); end
F.featureFileSHA256=fileDigest(f);
if options.verifyStable, assert(isequal(before,F.featureFileSHA256),'Feature file changed during validation.'); end
end

function h=fileDigest(f)
md=java.security.MessageDigest.getInstance('SHA-256');
fid=fopen(f,'rb'); assert(fid>=0); guard=onCleanup(@() fclose(fid)); %#ok<NASGU>
while true
    b=fread(fid,1048576,'*uint8');
    if isempty(b), break; end
    md.update(typecast(b(:),'int8'));
end
h=reshape(typecast(int8(md.digest()),'uint8'),[],1);
assert(numel(h)==32);
end
