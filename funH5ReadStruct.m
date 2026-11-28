function S = funH5ReadStruct(sFile, sGroup)
% FUNH5READSTRUCT Read an HDF5 group into a MATLAB structure.
% Recursively reads datasets and nested groups while preserving
% the hierarchical organization of the HDF5 file.
%
%   Inputs:
%       sFile  - Path to the HDF5 file.
%       sGroup - HDF5 group to be read (default: '/').
%
%   Outputs:
%       S      - MATLAB structure containing the requested data.
%
%   Examples:
%       spec = funH5ReadStruct(sFile,'/spec');
%       respVisual = funH5ReadStruct(sFile,'/respVisual');
%       S = funH5ReadStruct(sFile);
%
%   Notes:
%       All datasets within the requested group are loaded into
%       memory, including those in nested groups.
%       Use h5read directly for partial dataset loading.
%       Logical arrays stored as uint8 remain uint8.
%
%   Author: Reza Azadi
%   Created: 2026-11-28

%% Default parameters
if nargin < 2
    sGroup = '/';
end

%% Initialize structure
S = struct;

%% Retrieve group information
info = h5info(sFile,sGroup);

sGroup = info.Name;

if sGroup(end) ~= '/'
    sGroup = [sGroup,'/'];
end

%% Read datasets
for iField = 1:numel(info.Datasets)

    sField = info.Datasets(iField).Name;
    sPath = [sGroup,sField];

    S.(sField) = h5read(sFile,sPath);

end

%% Recursively read nested groups
for iGroup = 1:numel(info.Groups)

    sPath = info.Groups(iGroup).Name;
    [~,sField] = fileparts(sPath);

    S.(sField) = funH5ReadStruct(sFile,sPath);

end

end