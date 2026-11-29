function funFigBold(hObject,eBoldLines,fontSize)
% FUNFIGBOLD Apply consistent formatting to scientific figures.
%
%   Inputs:
%       hObject    - Axes, figure, or graphics container.
%                    Defaults to the current axes.
%       eBoldLines - Modify data lines and markers (default: true).
%       fontSize   - Base font size for axis ticks (default: 12).
%
%   Examples:
%       funFigBold
%       funFigBold(gca)
%       funFigBold(gcf)
%       funFigBold(gcf,false)
%       funFigBold(gcf,true,14)
%       funFigBold(gcf,false,10)
%
%   Author: Reza Azadi
%   Updated: 2026-11-28

%% Default inputs
if nargin < 1 || isempty(hObject)
    hObject = gca;
end

if nargin < 2 || isempty(eBoldLines)
    eBoldLines = true;
end

if nargin < 3 || isempty(fontSize)
    fontSize = 12;
end

%% Validate inputs
assert(all(isgraphics(hObject(:))), ...
    'Invalid graphics handle.')

validateattributes(fontSize,{'numeric'}, ...
    {'scalar','real','finite','positive'});

validateattributes(eBoldLines,{'logical','numeric'}, ...
    {'scalar','real','finite'});

assert(ismember(eBoldLines,[0 1]), ...
    'eBoldLines must be true or false.')

%% Style parameters
axisWidth = 1.5;
lineWidth = 2;
markerSize = 6;

%% Find axes
hAxes = findobj(hObject,'Type','axes');

%% Format axes
for iAx = 1:numel(hAxes)

    ax = hAxes(iAx);

    %% Axes and ticks
    set(ax, ...
        'Box','off', ...
        'LineWidth',axisWidth, ...
        'TickDir','out', ...
        'FontUnits','points', ...
        'FontSize',fontSize, ...
        'FontWeight','normal', ...
        'Layer','top');

    %% Axis labels
    set([ax.XLabel,ax.YLabel,ax.ZLabel], ...
        'FontWeight','bold', ...
        'FontSize',fontSize+2);

    %% Title
    set(ax.Title, ...
        'FontWeight','bold', ...
        'FontSize',fontSize+3);

    %% Subtitle
    if isprop(ax,'Subtitle')

        set(ax.Subtitle, ...
            'FontWeight','normal', ...
            'FontSize',fontSize);

    end

    %% Legend
    if isprop(ax,'Legend')

        hLegend = ax.Legend;

        if ~isempty(hLegend) && isgraphics(hLegend)

            set(hLegend, ...
                'FontSize',fontSize, ...
                'FontWeight','normal', ...
                'Box','off');

        end

    end

    %% Data lines and markers
    if eBoldLines

        hLines = findobj(ax,'Type','line');

        if ~isempty(hLines)

            set(hLines, ...
                'LineWidth',lineWidth, ...
                'MarkerSize',markerSize);

        end

    end

end

end