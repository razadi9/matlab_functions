function funH5WriteStruct(sFile, S, sGroup)
% FUNH5WRITESTRUCT Save a MATLAB structure to an HDF5 file.
% Supports nested structures and automatically creates or updates
% datasets while preserving the hierarchical organization.
%
%   Inputs:
%       sFile  - Path to the destination HDF5 file.
%       S      - Scalar structure containing the data to be saved.
%       sGroup - Destination HDF5 group (default: '/').
%
%   Examples:
%       funH5WriteStruct(sFile,spec,'/spec');
%       funH5WriteStruct(sFile,respVisual,'/respVisual');
%       funH5WriteStruct(sFile,respImg,'/respImg');
%
%   Notes:
%       Supports nonempty, real numeric and logical arrays.
%       Logical arrays are stored as uint8.
%       Three-dimensional arrays are compressed and chunked along
%       the third dimension to facilitate partial data loading.
%       Existing datasets are overwritten only if their dimensions
%       and data types match the new data.
%       Other datasets in the HDF5 file remain unchanged.
%       Cell arrays, text, sparse and complex arrays are not supported.
%
%   Author: Reza Azadi
%   Created: 2026-11-28

%% Default parameters
if nargin < 3
    sGroup = '/';
end

%% Prepare group path
sGroup = char(sGroup);

if sGroup(end) ~= '/'
    sGroup = [sGroup,'/'];
end

%% Identify structure fields
Fields = fieldnames(S);

%% Write structure fields
for iField = 1:numel(Fields)

    sField = Fields{iField};
    x = S.(sField);
    sPath = [sGroup,sField];

    % Recursively process nested structures
    if isstruct(x)
        funH5WriteStruct(sFile,x,sPath);
        continue
    end

    % Convert logical arrays to uint8
    if islogical(x)
        x = uint8(x);
    end

    % Check supported data types
    if ~isnumeric(x) || ~isreal(x) || issparse(x) || isempty(x)
        error('Unsupported data at %s',sPath)
    end

    sz = size(x);

    % Check whether the dataset already exists
    try
        info = h5info(sFile,sPath);
    catch
        info = [];
    end

    %% Create or validate dataset
    if isempty(info)

        if ndims(x) == 3

            % Chunk along the third dimension for partial loading
            chunkSize = min(sz,[256 256 1]);

            h5create(sFile,sPath,sz, ...
                'Datatype',class(x), ...
                'ChunkSize',chunkSize, ...
                'Deflate',4);

        else

            h5create(sFile,sPath,sz, ...
                'Datatype',class(x));

        end

    else

        % Verify existing dataset dimensions
        if ~isequal(info.Dataspace.Size(:),sz(:))
            error('Dataset size mismatch at %s',sPath)
        end

        % Verify existing dataset datatype using a single element
        a = h5read(sFile,sPath,ones(size(sz)),ones(size(sz)));

        if ~strcmp(class(a),class(x))
            error('Dataset datatype mismatch at %s',sPath)
        end

    end

    %% Write data
    h5write(sFile,sPath,x);

end

end