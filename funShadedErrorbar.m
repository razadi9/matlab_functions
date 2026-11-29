
function [hLine,hShade] = funShadedErrorbar(x,y,err,col,alpha,lineWidth,ax)
% funShadedErrorbar
%
% Plots a line with a shaded error region.
%
% INPUTS:
%   x         - X values (n x 1)
%   y         - Y values (n x 1)
%   err       - Symmetric error magnitude (n x 1), or
%               absolute lower and upper limits (n x 2)
%   col       - RGB color (default: first axes color)
%   alpha     - Shading transparency (default: 0.2)
%   lineWidth - Line width (default: 2)
%   ax        - Axes handle (default: gca)
%
% OUTPUTS:
%   hLine     - Line handle
%   hShade    - Shaded region handle
%
% Author: Reza Azadi
% November 29, 2026

%% Default parameters

if nargin < 7 || isempty(ax)
    ax = gca;
end

if nargin < 6 || isempty(lineWidth)
    lineWidth = 2;
end

if nargin < 5 || isempty(alpha)
    alpha = 0.2;
end

if nargin < 4 || isempty(col)
    colors = ax.ColorOrder;
    col = colors(ax.ColorOrderIndex,:);
end

%% Prepare data

x = x(:);
y = y(:);

n = numel(x);

assert(numel(y) == n, ...
    'x and y must have the same length.');

if isequal(size(err),[n 2])

    lower = err(:,1);
    upper = err(:,2);

elseif isvector(err) && numel(err) == n

    err = err(:);

    assert(all(err >= 0), ...
        'Error magnitudes must be nonnegative.');

    lower = y - err;
    upper = y + err;

else

    error('err must be an n x 1 or n x 2 array.');

end

assert(all(lower <= upper), ...
    'Lower limits must not exceed upper limits.');

%% Preserve hold state

bHold = ishold(ax);

if ~bHold
    cla(ax)
end

hold(ax,'on')

%% Shaded region

hShade = fill(ax, ...
    [x; flipud(x)], ...
    [lower; flipud(upper)], ...
    col, ...
    'FaceAlpha',alpha, ...
    'EdgeColor','none', ...
    'HandleVisibility','off');

%% Mean line

hLine = plot(ax,x,y, ...
    'Color',col, ...
    'LineWidth',lineWidth);

%% Restore hold state

if ~bHold
    hold(ax,'off')
end

end
