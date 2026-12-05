function nPrev = funProgressBar(i,n,tStart,sLabel,nBar,nPrev,snapshot,diagnoseFD)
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

% Optional batch-mode snapshot preserves the TVSD monitoring format.
% diagnoseFD enables Linux descriptor counts at start, checkpoints and failure.
if nargin>=7&&~isempty(snapshot)
    if nargin<8, diagnoseFD=false; end
    nPrev=writeSnapshot(i,n,tStart,sLabel,snapshot,diagnoseFD);
    return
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
function nPrev=writeSnapshot(i,n,t0,detail,file,diagnoseFD)
assert(n>0&&i>=0&&i<=n);
elapsed=toc(t0); f=i/n; eta='pending';
if i>0, eta=sprintf('%.1f min',elapsed*(1-f)/f/60); end
k=floor(30*f);
msg=sprintf('[%s%s] %5.1f%% (%d/%d) elapsed %.1f min | ETA %s | %s', ...
    repmat('=',1,k),repmat('-',1,30-k),100*f,i,n,elapsed/60,eta,detail);
if diagnoseFD&&(i==0||i==1||i==n||mod(i,5)==0||startsWith(detail,'FAILED:'))
    try
        pid=feature('getpid'); d=dir(sprintf('/proc/%d/fd',pid));
        fprintf('FD_DIAG pid=%d openDescriptors=%d | %s\n', ...
            pid,nnz(~ismember({d.name},{'.','..'})),detail);
    catch ME
        fprintf('FD_DIAG unavailable | %s | %s\n',detail,ME.message);
    end
end
fprintf('%s\n',msg);
tmp=[tempname(fileparts(file)) '.progress'];
fid=fopen(tmp,'w'); assert(fid>=0,'Cannot open progress file.');
guard=onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',msg); clear guard
[ok,why]=movefile(tmp,file,'f'); assert(ok,'%s',why);
nPrev=0;
end
