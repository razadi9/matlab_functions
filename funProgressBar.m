function nPrev = funProgressBar(i,n,tStart,sLabel,nBar,nPrev)
% FUNPROGRESSBAR Display a character-based progress bar.
%
%   Inputs:
%       i      - Current iteration.
%       n      - Total number of iterations.
%       tStart - Timer handle returned by tic (optional).
%       sLabel - Progress bar label (optional).
%       nBar   - Progress bar length (default: 40).
%       nPrev  - Length of previous progress message (default: 0).
%
%   Output:
%       nPrev  - Length of current progress message.
%
%   Example:
%       tStart = tic;
%       nPrev = 0;
%       for i = 1:1000
%           % Perform calculations
%           nPrev = funProgressBar(i,1000,tStart,'Processing',40,nPrev);
%       end
%
%   Author: Reza Azadi
%   Created: 2026-11-28
%   Updated: 2026-11-28

%% Default inputs
if nargin < 3
    tStart = [];
end

if nargin < 4 || isempty(sLabel)
    sLabel = '';
end

if nargin < 5 || isempty(nBar)
    nBar = 40;
end

if nargin < 6 || isempty(nPrev)
    nPrev = 0;
end

%% Calculate progress
p = max(0,min(1,i/n));
nDone = floor(p*nBar);

sBar = [repmat('#',1,nDone), ...
        repmat('-',1,nBar-nDone)];

%% Generate progress message
sText = sprintf('%s [%s] %5.1f%% (%d/%d)', ...
    sLabel,sBar,p*100,i,n);

%% Calculate elapsed, remaining, and total time
if ~isempty(tStart)

    t = toc(tStart)/60;

    if p > 0
        tTotal = t/p;
        tRemaining = tTotal-t;
    else
        tTotal = NaN;
        tRemaining = NaN;
    end

    sText = sprintf( ...
        ['%s | elapsed: %6.1f min | remaining: %6.1f min' ...
        ' | total: %6.1f min'], ...
        sText,t,tRemaining,tTotal);

end

%% Erase previous message
fprintf(repmat('\b',1,nPrev));

%% Display updated progress
fprintf('%s',sText);

nPrev = numel(sText);

%% Finish progress bar
if i >= n
    fprintf('\n');
    nPrev = 0;
end

end