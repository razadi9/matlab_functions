function values = funH5ReadFields(sFile,paths,fid)
% Read known numeric datasets with one file open; preserve MATLAB ordering.
% Unlike h5read, this low-level helper does not apply fill-value or scale
% attributes. Use only for unscaled numeric TVSD datasets.
if ischar(paths) || isstring(paths), paths = cellstr(paths); end
if nargin<3
fid = H5F.open(sFile,'H5F_ACC_RDONLY','H5P_DEFAULT');
cleanup = onCleanup(@() H5F.close(fid)); %#ok<NASGU>
end
values = cell(size(paths));
for i = 1:numel(paths)
    try
        values{i} = readOne(fid,paths{i});
    catch ME
        err = MException('funH5ReadFields:Read', ...
            'HDF5 read failed at %s:%s: %s',sFile,paths{i},ME.message);
        throw(addCause(err,ME));
    end
end
end

function x = readOne(fid,path)
did = H5D.open(fid,path);
cleanup = onCleanup(@() H5D.close(did)); %#ok<NASGU>
x = H5D.read(did,'H5ML_DEFAULT','H5S_ALL','H5S_ALL','H5P_DEFAULT');
end
