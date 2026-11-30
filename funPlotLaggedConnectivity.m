function funPlotLaggedConnectivity(sDir,Monkeys,Windows,Methods, ...
    bUseValidChannels,nChTest,sMetric,bOverlapCorrection)
% Plot lagged correlations collected by b5_1_collectLaggedConnectivity.

Areas = {'V1','V4','IT'};
SignalsAll = {'MUA','LFP','lowGamma','midGamma','highGamma'};
LabelsAll = {'MUA','LFP','Low gamma (30–60 Hz)', ...
    'Mid gamma (60–100 Hz)','High gamma (100–150 Hz)'};
Sources = {'MUA','LFP'};
Pairs = [1 2;1 3;2 3];
PairLabels = {'V1 to V4','V1 to IT','V4 to IT'};
col = funColorOrder(1:3);
bACF = ismember(sMetric,{'meanACF','medianACF'});
bWithin = strcmp(sMetric,'rWithinArea');
assert(bACF || bWithin || ismember(sMetric,{'rPairMean','rPopulation'}), ...
    'Unknown correlation metric.');

if bACF || bWithin
    LineLabels = Areas;
else
    LineLabels = PairLabels;
end
sSuffix = '';
if nChTest>0, sSuffix = sprintf('_test%d',nChTest); end

%% Read results

Data = cell(numel(Monkeys),numel(Sources));
for iMonkey = 1:numel(Monkeys)
    for iSource = 1:numel(Sources)
        sFile = fullfile(sDir,sprintf( ...
            'data_LaggedConnectivity_from_b5_1_%s_%s_valid%d%s.mat', ...
            Sources{iSource},Monkeys{iMonkey},bUseValidChannels,sSuffix));
        if ~isfile(sFile)
            warning('Missing result: %s',sFile);
            continue
        end
        a = load(sFile,'Lagged');
        Data{iMonkey,iSource} = a.Lagged;
    end
end
assert(any(~cellfun(@isempty,Data(:))),'No lagged connectivity results found.');

%% Plot each window and method

for iWin = 1:numel(Windows)
    sWin = Windows{iWin};
    if strcmp(sWin,'full')
        nSignals = 2;
    else
        nSignals = numel(SignalsAll);
    end
    for iMethod = 1:numel(Methods)
        sMethod = Methods{iMethod};
        sTitle = sprintf('%s | %s | %s',sMetric,sWin,sMethod);
        if bOverlapCorrection, sTitle = [sTitle,' | overlap-corrected']; end
        figure('Color','w','Name',sTitle);
        T = tiledlayout(numel(Monkeys),nSignals,'TileSpacing','compact','Padding','compact');
        Ax = gobjects(numel(Monkeys),nSignals);
        bLegend = false;
        yMin = 0; yMax = 0;
        for iMonkey = 1:numel(Monkeys)
            for iSignal = 1:nSignals
                ax = nexttile(T);
                Ax(iMonkey,iSignal) = ax;
                hold(ax,'on');
                sSignal = SignalsAll{iSignal};
                iSource = 1+(iSignal>1);
                D = Data{iMonkey,iSource};
                title(ax,sprintf('%s | %s',Monkeys{iMonkey},LabelsAll{iSignal}), ...
                    'Interpreter','none');
                if isempty(D) || ~isfield(D,sSignal) || ...
                        ~isfield(D.(sSignal),sWin) || ...
                        ~isfield(D.(sSignal).(sWin),sMethod)
                    text(ax,.5,.5,'No data','Units','normalized','HorizontalAlignment','center');
                    continue
                end
                S = D.(sSignal).(sWin).(sMethod);
                lag = D.lag(:);
                if bACF
                    r = S.(sMetric);
                elseif bWithin
                    r = nan(numel(lag),3);
                    for iArea = 1:3, r(:,iArea) = S.rPairMean(:,iArea,iArea); end
                else
                    r = nan(numel(lag),3);
                    R = S.(sMetric);
                    for iPair = 1:3
                        r(:,iPair) = R(:,Pairs(iPair,1),Pairs(iPair,2));
                    end
                end
                if bOverlapCorrection
                    r = r.*(S.nTime./S.nOverlap(:));
                end
                I = true(size(lag));
                if bACF, I = lag>=0; end
                v = r(I,:); v = v(isfinite(v));
                if ~isempty(v)
                    yMin = min(yMin,min(v)); yMax = max(yMax,max(v));
                end
                h = gobjects(3,1);
                for j = 1:3
                    if bACF || bWithin
                        n = S.nCh(j);
                        sLabel = sprintf('%s (n=%d)',LineLabels{j},n);
                    else
                        n = S.nPairs(Pairs(j,1),Pairs(j,2));
                        sLabel = sprintf('%s',LineLabels{j});
                        if strcmp(sMetric,'rPairMean')
                            sLabel = sprintf('%s (%d pairs)',sLabel,n);
                        end
                    end
                    h(j) = plot(ax,lag(I),r(I,j),'Color',col(j,:), ...
                        'LineWidth',1.5,'DisplayName',sLabel);
                end
                yline(ax,0,':','HandleVisibility','off');
                if ~bACF, xline(ax,0,':','HandleVisibility','off'); end
                xlim(ax,[min(lag(I)) max(lag(I))]);
                if ~bLegend
                    % Fixed legend text; channel counts vary by panel and are saved in S.
                    legend(ax,h,LineLabels,'Location','best','Box','off');
                    bLegend = true;
                end
                if iSignal==1, ylabel(ax,'Correlation'); end
                if iMonkey==numel(Monkeys), xlabel(ax,'Lag (ms)'); end
                if ~bOverlapCorrection && bACF, ylim(ax,[-1 1]); end
                box(ax,'off');
            end
        end
        % Common scale across panels for each figure; zero remains visible.
        if ~bACF || bOverlapCorrection
            d = yMax-yMin;
            if d>0
                yl = [yMin-.05*d,yMax+.05*d];
                for iAx = 1:numel(Ax), %ylim(Ax(iAx),yl); end
            end
        end
        if ~bACF && ~bWithin
            sTitle = [sTitle,' | positive lag: first area leads'];
        end
        title(T,sTitle,'Interpreter','none');
        funFigBold(gcf,false,12);
    end
end
end
