function values = funH5ReadFields(sFile,paths,fid,start,count)
% Read known numeric datasets with one file open; preserve MATLAB ordering.
% Unlike h5read, this low-level helper does not apply fill-value or scale
% attributes. Use only for unscaled numeric TVSD datasets.
if ischar(paths) || isstring(paths), paths = cellstr(paths); end
% Optional one-based start/count in MATLAB order, for a single dataset.
if nargin<4, start=[]; count=[]; end
if ~isempty(start), assert(numel(paths)==1&&numel(start)==numel(count)); end
if nargin<3||isempty(fid)
fid = funH5Open(sFile);
cleanup = onCleanup(@() H5F.close(fid)); %#ok<NASGU>
end
values = cell(size(paths));
for i = 1:numel(paths)
    try
        values{i} = readOne(fid,paths{i},start,count);
    catch ME
        err = MException('funH5ReadFields:Read', ...
            'HDF5 read failed at %s:%s: %s',sFile,paths{i},ME.message);
        throw(addCause(err,ME));
    end
end
end

function x = readOne(fid,path,start,count)
did = H5D.open(fid,path);
cleanup = onCleanup(@() H5D.close(did)); %#ok<NASGU>
if isempty(start)
    x=H5D.read(did,'H5ML_DEFAULT','H5S_ALL','H5S_ALL','H5P_DEFAULT');
else
    fs=H5D.get_space(did); closeFS=onCleanup(@() H5S.close(fs)); %#ok<NASGU>
    offset=fliplr(double(start(:)')-1); dims=fliplr(double(count(:)'));
    H5S.select_hyperslab(fs,'H5S_SELECT_SET',offset,[],dims,[]);
    ms=H5S.create_simple(numel(dims),dims,[]);
    closeMS=onCleanup(@() H5S.close(ms)); %#ok<NASGU>
    x=H5D.read(did,'H5ML_DEFAULT',ms,fs,'H5P_DEFAULT');
    x=reshape(x,double(count(:)'));
end
end
