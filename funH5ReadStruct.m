function S=funH5ReadStruct(sFile,sGroup,fid)
% Recursively read numeric datasets using a single file handle.
if nargin<2, sGroup='/'; end
if nargin<3
    fid=H5F.open(sFile,'H5F_ACC_RDONLY','H5P_DEFAULT');
    guard=onCleanup(@() H5F.close(fid)); %#ok<NASGU>
end
gid=H5G.open(fid,sGroup);
guardGroup=onCleanup(@() H5G.close(gid)); %#ok<NASGU>
S=readGroup(gid);
end
function S=readGroup(gid)
S=struct(); info=H5G.get_info(gid);
for j=0:double(info.nlinks)-1
    n=H5L.get_name_by_idx(gid,'.','H5_INDEX_NAME','H5_ITER_INC',j,'H5P_DEFAULT');
    S.(n)=readObject(gid,n);
end
end
function x=readObject(gid,n)
obj=H5O.open(gid,n,'H5P_DEFAULT');
guard=onCleanup(@() H5O.close(obj)); %#ok<NASGU>
type=H5I.get_type(obj);
if (isnumeric(type)&&double(type)==2)||strcmp(string(type),'H5I_GROUP')
    x=readGroup(obj);
elseif (isnumeric(type)&&double(type)==5)||strcmp(string(type),'H5I_DATASET')
    x=H5D.read(obj);
else
    error('Unsupported HDF5 object: %s',n);
end
end
