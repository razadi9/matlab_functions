function b = funH5Exists(sFile,sPaths,fid)
% True only when all paths are datasets. Missing paths are false; genuine
% file-access failures are propagated instead of mistaken for missing data.
if ischar(sPaths) || isstring(sPaths), sPaths = cellstr(sPaths); end
b = false;
if nargin<3
if ~isfile(sFile), return; end
fid = H5F.open(sFile,'H5F_ACC_RDONLY','H5P_DEFAULT');
cleanup = onCleanup(@() H5F.close(fid)); %#ok<NASGU>
end
for i = 1:numel(sPaths)
    parts = strsplit(char(sPaths{i}),'/');
    parts = parts(~cellfun(@isempty,parts));
    if isempty(parts), return; end
    if ~hasDataset(fid,parts), return; end
end
b = true;
end

function b = hasDataset(loc,parts)
b = false;
name = parts{1};
if ~H5L.exists(loc,name,'H5P_DEFAULT'), return; end
obj = H5O.open(loc,name,'H5P_DEFAULT');
cleanup = onCleanup(@() H5O.close(obj)); %#ok<NASGU>
type = H5I.get_type(obj);
if numel(parts)==1
    b = (isnumeric(type) && double(type)==5) || strcmp(string(type),'H5I_DATASET');
elseif (isnumeric(type) && double(type)==2) || strcmp(string(type),'H5I_GROUP')
    b = hasDataset(obj,parts(2:end));
end
end
