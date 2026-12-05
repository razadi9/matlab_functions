function funH5WriteStruct(sFile,S,sGroup,fid,layout)
% Write numeric nested structures with one open HDF5 file per invocation.
% Compatible with h5read/h5create, including MATLAB dimension ordering.
% Caller must serialize writers. Existing datasets are never deleted.
% Optional layout struct: minElements, chunkSize (MATLAB order), deflate.
% Unspecified layout preserves original 3-D compression behavior.
% Author: Reza Azadi (original implementation)
if nargin<3, sGroup = '/'; end
sFile = char(sFile); sGroup = char(sGroup);
assert(isstruct(S) && isscalar(S),'Expected a scalar structure.');
if nargin<5, layout=[]; end
if nargin<4||isempty(fid)
if isfile(sFile)
    fid = H5F.open(sFile,'H5F_ACC_RDWR','H5P_DEFAULT');
else
    % Exclusive creation: never truncate an existing file.
    fid = H5F.create(sFile,'H5F_ACC_EXCL','H5P_DEFAULT','H5P_DEFAULT');
end
closeFile = onCleanup(@() H5F.close(fid)); %#ok<NASGU>
end
parts = strsplit(sGroup,'/');
parts = parts(~cellfun(@isempty,parts));
writeAt(fid,parts,S,sFile,'',layout);
H5F.flush(fid,'H5F_SCOPE_GLOBAL');
% Caller-owned handles remain open.
end

function writeAt(loc,parts,S,sFile,sPath,layout)
if isempty(parts)
    writeFields(loc,S,sFile,sPath,layout);
    return
end
name = parts{1};
if H5L.exists(loc,name,'H5P_DEFAULT')
    gid = H5G.open(loc,name);
else
    gid = H5G.create(loc,name,'H5P_DEFAULT','H5P_DEFAULT','H5P_DEFAULT');
end
closeGroup = onCleanup(@() H5G.close(gid)); %#ok<NASGU>
writeAt(gid,parts(2:end),S,sFile,[sPath,'/',name],layout);
end

function writeFields(loc,S,sFile,sPath,layout)
Fields = fieldnames(S);
for i = 1:numel(Fields)
    name = Fields{i};
    x = S.(name);
    path = [sPath,'/',name];
    if isstruct(x)
        assert(isscalar(x),'Non-scalar structure at %s.',path);
        if ~isempty(fieldnames(x)), writeAt(loc,{name},x,sFile,sPath,layout); end
        continue
    end
    if islogical(x), x = uint8(x); end
    assert(isnumeric(x) && isreal(x) && ~issparse(x) && ~isempty(x), ...
        'Unsupported data at %s:%s.',sFile,path);
    try
        writeDataset(loc,name,x,path,layout);
    catch ME
        err = MException('funH5WriteStruct:DatasetWrite', ...
            'HDF5 write failed at %s:%s: %s',sFile,path,ME.message);
        throw(addCause(err,ME));
    end
end
end

function writeDataset(loc,name,x,path,layout)
sz = size(x);
switch class(x)
    case 'double', type = 'H5T_IEEE_F64';
    case 'single', type = 'H5T_IEEE_F32';
    case 'int8', type = 'H5T_STD_I8';
    case 'uint8', type = 'H5T_STD_U8';
    case 'int16', type = 'H5T_STD_I16';
    case 'uint16', type = 'H5T_STD_U16';
    case 'int32', type = 'H5T_STD_I32';
    case 'uint32', type = 'H5T_STD_U32';
    case 'int64', type = 'H5T_STD_I64';
    case 'uint64', type = 'H5T_STD_U64';
    otherwise, error('Unsupported datatype %s at %s.',class(x),path);
end
le = H5T.copy([type,'LE']);
closeLE = onCleanup(@() H5T.close(le)); %#ok<NASGU>
if H5L.exists(loc,name,'H5P_DEFAULT')
    did = H5D.open(loc,name);
    closeDataset = onCleanup(@() H5D.close(did));
    sid = H5D.get_space(did);
    closeSpace = onCleanup(@() H5S.close(sid));
    [~,dims] = H5S.get_simple_extent_dims(sid);
    assert(isequal(double(dims(:)),reshape(fliplr(sz),[],1)), ...
        'Dataset size mismatch at %s.',path);
    tid = H5D.get_type(did);
    closeType = onCleanup(@() H5T.close(tid));
    be = H5T.copy([type,'BE']);
    closeBE = onCleanup(@() H5T.close(be));
    assert(H5T.equal(tid,le) || H5T.equal(tid,be), ...
        'Dataset datatype mismatch at %s.',path);
    clear closeBE closeType closeSpace
else
    sid = H5S.create_simple(numel(sz),fliplr(sz),[]);
    closeSpace = onCleanup(@() H5S.close(sid));
    chunk=[]; level=4;
    if isempty(layout)
        if ndims(x)==3, chunk=min(sz,[256 256 1]); end
    elseif numel(x)>=layout.minElements
        cap=layout.chunkSize;
        cap=[cap ones(1,max(0,numel(sz)-numel(cap)))*Inf];
        chunk=min(sz,cap(1:numel(sz))); level=layout.deflate;
    end
    if ~isempty(chunk)
        dcpl = H5P.create('H5P_DATASET_CREATE');
        closeProp = onCleanup(@() H5P.close(dcpl));
        H5P.set_chunk(dcpl,fliplr(chunk));
        H5P.set_deflate(dcpl,level);
        did = H5D.create(loc,name,le,sid,dcpl);
        closeDataset = onCleanup(@() H5D.close(did));
        clear closeProp
    else
        did = H5D.create(loc,name,le,sid,'H5P_DEFAULT');
        closeDataset = onCleanup(@() H5D.close(did));
    end
    clear closeSpace
end
H5D.write(did,'H5ML_DEFAULT','H5S_ALL','H5S_ALL','H5P_DEFAULT',x);
clear closeDataset
end
