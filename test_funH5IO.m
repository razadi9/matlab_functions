function test_funH5IO
% Run with MATLAB R2025a before production; does not touch TVSD data.
sFile = [tempname,'.h5'];
cleanup = onCleanup(@() deleteIfPresent(sFile)); %#ok<NASGU>
S = struct('d',reshape(1:12,[3 4]),'s',single([1 NaN;Inf -2]), ...
    'u',uint8([0;255]),'i',int16([-100 2]),'scalar',7, ...
    'row',[1 2 3],'cube',reshape(1:24,[2 3 4]),'flag',true);
S.nested.x = uint64([1;2]);
S.nested.y = int64([-1;2]);
h5create(sFile,'/untouched',[2 1]); h5write(sFile,'/untouched',[9;8]);
% Precreate one dataset with legacy high-level functions.
h5create(sFile,'/test/d',size(S.d)); h5write(sFile,'/test/d',zeros(size(S.d)));
funH5WriteStruct(sFile,S,'/test');
Expected = S; Expected.flag = uint8(1);
assert(isequaln(funH5ReadStruct(sFile,'/test'),Expected));
assert(isequal(h5read(sFile,'/untouched'),[9;8]));
assert(funH5Exists(sFile,{'/test/d','/test/nested/x'}));
assert(~funH5Exists(sFile,'/test/missing/x'));
assert(~funH5Exists(sFile,'/test/nested'));
assert(~funH5Exists(sFile,'/test/d/x'));
v = funH5ReadFields(sFile,{'/test/d','/test/u','/test/cube','/test/scalar','/test/row'});
assert(isequaln(v,{S.d,S.u,S.cube,S.scalar,S.row}));
I = h5info(sFile,'/test/cube');
assert(isequal(I.ChunkSize,[2 3 1]) && ~isempty(I.Filters));
S.d = -S.d;
funH5WriteStruct(sFile,S,'/test');
assert(isequal(h5read(sFile,'/test/d'),S.d));
mustFail(@() funH5WriteStruct(sFile,struct('d',zeros(2,2)),'/test'));
mustFail(@() funH5WriteStruct(sFile,struct('d',single(S.d)),'/test'));
mustFail(@() funH5ReadFields(sFile,{'/test/missing'}));
assert(isequal(h5read(sFile,'/test/d'),S.d));
% Read and write through the same caller-owned handle.
fid = H5F.open(sFile,'H5F_ACC_RDWR','H5P_DEFAULT');
guard = onCleanup(@() H5F.close(fid));
funH5WriteStruct(sFile,struct('value',uint32([1;2])),'/owned',fid);
assert(funH5Exists(sFile,'/owned/value',fid));
v = funH5ReadFields(sFile,{'/owned/value'},fid);
assert(isequal(v{1},uint32([1;2])));
assert(isequal(funH5ReadStruct(sFile,'/owned',fid),struct('value',uint32([1;2]))));
% Partial numeric reads must match h5read and preserve MATLAB dimensions.
v=funH5ReadFields(sFile,{'/test/d'},fid,[2 2],[2 3]);
assert(isequal(v{1},S.d(2:3,2:4)));
v=funH5ReadFields(sFile,{'/test/cube'},fid,[1 2 3],[2 2 1]);
assert(isequal(v{1},S.cube(:,2:3,3)));
v=funH5ReadFields(sFile,{'/test/row'},fid,[1 2],[1 2]);
assert(isequal(v{1},S.row(2:3)));
clear guard
v=funH5ReadFields(sFile,{'/test/d'},[],[1 1],[3 1]);
assert(isequal(v{1},S.d(:,1)));
nBefore = fdCount;
for i = 1:100
    funH5WriteStruct(sFile,S,'/test');
    funH5ReadFields(sFile,{'/test/d','/test/u'});
    funH5Exists(sFile,'/test/nested/x');
end
nAfter = fdCount;
fprintf('FD before=%g after=%g\n',nBefore,nAfter);
if isfinite(nBefore) && isfinite(nAfter), assert(nAfter<=nBefore+5,'Possible FD growth.'); end
fprintf('PASS test_funH5IO\n');
end
function mustFail(f)
failed = false;
try, f(); catch, failed = true; end
assert(failed,'Expected failure did not occur.');
end
function n = fdCount
n = NaN;
if isfolder('/proc/self/fd')
    F = dir('/proc/self/fd'); n = nnz(~ismember({F.name},{'.','..'}));
end
end
function deleteIfPresent(p)
if isfile(p), delete(p); end
end
