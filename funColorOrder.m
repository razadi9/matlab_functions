function col = funColorOrder(i,alpha,col)
% FUNCOLORORDER Retrieve colors from a circular color palette.
%
%   Inputs:
%       i     - Color index or vector of indices.
%               If empty, returns the entire color palette.
%               Indices wrap around the palette automatically.
%       alpha - Optional opacity value between 0 and 1.
%               If provided, returns RGBA colors.
%       col   - Optional custom color palette (N x 3 or N x 4).
%               Defaults to MATLAB's default axes color order.
%
%   Output:
%       col   - Selected RGB or RGBA colors.
%
%   Examples:
%       col = funColorOrder;
%       col = funColorOrder(1);
%       col = funColorOrder(1:5);
%       col = funColorOrder(2,0.5);
%       col = funColorOrder([],0.5);
%       col = funColorOrder(2,[],customColors);
%       col = funColorOrder(2,0.5,customColors);
%
%   Author: Reza Azadi
%   Created: 2026-11-28

%% Default inputs
if nargin < 1
    i = [];
end

if nargin < 2
    alpha = [];
end

if nargin < 3 || isempty(col)
    col = get(groot,'defaultAxesColorOrder');
end

%% Validate color palette
validateattributes(col,{'numeric'}, ...
    {'2d','real','finite','nonempty','>=',0,'<=',1});

assert(ismember(size(col,2),[3 4]), ...
    'Color palette must have 3 or 4 columns.')

col = double(col);

%% Select colors using circular indexing
if ~isempty(i)

    validateattributes(i,{'numeric'}, ...
        {'vector','real','integer','finite'});

    i = mod(i-1,size(col,1))+1;
    col = col(i,:);

end

%% Add alpha channel
if ~isempty(alpha)

    validateattributes(alpha,{'numeric'}, ...
        {'scalar','real','finite','>=',0,'<=',1});

    col(:,4) = alpha;

end

end