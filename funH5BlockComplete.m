function [b,sFlag] = funH5BlockComplete(sFile,sGroup,Fields)
% FUNH5BLOCKCOMPLETE Check whether an HDF5 analysis block is complete.
%
%   Inputs:
%       sFile  - Path to the HDF5 file.
%       sGroup - HDF5 group containing the analysis results.
%       Fields - Cell array of required dataset names.
%
%   Outputs:
%       b      - True if the analysis block is considered complete.
%       sFlag  - Name of the completion attribute at the file root.
%
%   Note:
%       Previously saved datasets without completion attributes
%       are considered complete if all required datasets exist.
%
%   Author: Reza Azadi
%   Created: 2026-11-28

sGroup = char(sGroup);

if sGroup(end) == '/'
    sGroup(end) = [];
end

%% Generate completion attribute name
sFlag = [strrep(sGroup(2:end),'/','_'),'_complete'];

%% Generate dataset paths
sPaths = cell(size(Fields));

for iField = 1:numel(Fields)
    sPaths{iField} = [sGroup,'/',Fields{iField}];
end

%% Check required datasets
b = funH5Exists(sFile,sPaths);

if ~b
    return
end

%% Check completion attribute
try
    b = h5readatt(sFile,'/',sFlag) == 1;
catch
    % Support previously saved results without completion attributes
end

end