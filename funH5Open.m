function fid=funH5Open(sFile,mode)
% Open existing HDF5 file, retry only transient open/lock errors.
% The caller owns the handle. No retries of dataset mutations.
if nargin<2, mode='H5F_ACC_RDONLY'; end
for attempt=0:5
    try
        fid=H5F.open(sFile,mode,'H5P_DEFAULT');
        return
    catch ME
        msg=lower(ME.message);
        permanent=any(contains(msg,{'permission denied','read-only file system', ...
            'no such file','no space left','disk quota','checksum','truncated', ...
            'file signature not found','not an hdf5 file','object not found', ...
            'dataset does not exist','does not exist','bad object header'}));
        transient=any(contains(msg,{'unable to open the file','unable to open file', ...
            'unable to lock file','unable to lock the file'}));
        if permanent||~transient||attempt==5, rethrow(ME); end
        % Do not alter MATLAB's random-number stream.
        delay=2^(attempt+1)+mod(feature('getpid'),11)/10;
        fprintf(2,'HDF5 open retry %d/5 in %.1f s: %s | %s\n', ...
            attempt+1,delay,sFile,ME.message);
        pause(delay);
    end
end
end
