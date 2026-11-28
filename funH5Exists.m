function b = funH5Exists(sFile, sPaths)
% FUNH5EXISTS Check whether datasets exist in an HDF5 file.
%
%   Inputs:
%       sFile  - Path to the HDF5 file.
%       sPaths - Dataset path or cell array of dataset paths.
%
%   Outputs:
%       b      - True if all requested datasets exist.
%
%   Examples:
%       b = funH5Exists(sFile,'/MUA/raw');
%       b = funH5Exists(sFile,{'/MUA/raw','/LFP/raw'});
%
%   Author: Reza Azadi
%   Created: 2026-11-28

if ischar(sPaths) || isstring(sPaths)
    sPaths = cellstr(sPaths);
end

b = false;

if ~isfile(sFile)
    return
end

for iPath = 1:numel(sPaths)

    try
        info = h5info(sFile,sPaths{iPath});

        if ~isfield(info,'Dataspace')
            return
        end

    catch
        return
    end

end

b = true;

end