function S = funPlotImageContribution(sDir,Monkeys,Signals,Areas, ...
    bUseValidChannels,sMode,Metrics,bSaveResults)
% Read image-contribution population data produced by b4_1.
% Primary measures: independently ranked held-out metrics (rank/removal)
% or held-out concentration estimates (distribution). Save channel-level
% matrices, finite counts, means and medians. No animal-level inference.
% November 30, 2026

%% Metadata
load(fullfile(sDir,'data_Ch.mat'),'Ch')
if bUseValidChannels
    load(fullfile(sDir,'data_ChValid.mat'),'ChValid')
end
Orders = {'top','bottom','random'};
Colors = lines(numel(Areas));
OrderColors = [0.85 0.33 0.10;0 0.45 0.74;0.45 0.45 0.45];
S = struct;

%% Read data and retain channel-level summaries
for iSignal = 1:numel(Signals)
    sSignal = Signals{iSignal};
    for iMonkey = 1:numel(Monkeys)
        sMonkey = Monkeys{iMonkey};
        sFile = fullfile(sDir,['data_',sSignal,'_',sMonkey,'.h5']);
        sGroup = sprintf('/%s/respImg/contribution/win0_200/%s/raw', ...
            sMonkey,sSignal);
        IProcessed = logical(h5read(sFile,[sGroup,'/IProcessed']));
        IProcessed = IProcessed(:);
        rank = double(h5read(sFile,[sGroup,'/rank'])); rank = rank(:);
        nRemoved = double(h5read(sFile,[sGroup,'/progressiveRemovalCV/nRemoved']));
        nRemoved = nRemoved(:);
        nSplits = double(h5read(sFile,[sGroup,'/nSplits']));
        nImg = numel(rank);
        nCh = numel(IProcessed);
        assert(isequal(rank,(1:nImg)') && isequal(nRemoved,(0:nImg-2)'), ...
            'Unexpected rank or removal axis.');
        assert(nSplits>0,'No held-out estimates in source.');
        B = struct('rank',rank,'nRemoved',nRemoved,'nImg',nImg, ...
            'nSplits',nSplits,'IProcessed',IProcessed);
        for iArea = 1:numel(Areas)
            sArea = Areas{iArea};
            ICh = Ch.(sMonkey).(sArea); ICh = ICh(:);
            I = IProcessed(ICh);
            if bUseValidChannels
                I = I & reshape(logical(ChValid.(sMonkey).raw(ICh)),[],1);
            end
            ICh = ICh(I);
            B.(sArea).channels = ICh;
            B.(sArea).nCh = numel(ICh);
            fprintf('%s | %s | %s: %d channels\n', ...
                sSignal,sMonkey,sArea,numel(ICh));
        end
        for iMetric = 1:numel(Metrics)
            f = Metrics{iMetric};
            switch sMode
                case 'rank'
                    R = readMatrix(sFile,[sGroup,'/byRankCV/',f],nImg,nCh);
                    Count = readMatrix(sFile,[sGroup,'/byRankCVCount/',f],nImg,nCh);
                    R(Count<=0) = NaN;
                    for iArea = 1:numel(Areas)
                        a = Areas{iArea}; ICh = B.(a).channels;
                        B.(a).(f) = summarize(R(:,ICh));
                        B.(a).(f).CVCount = Count(:,ICh);
                    end
                case 'removal'
                    for iOrder = 1:numel(Orders)
                        o = Orders{iOrder};
                        R = readMatrix(sFile,[sGroup,'/progressiveRemovalCV/',o,'/',f],nImg-1,nCh);
                        for iArea = 1:numel(Areas)
                            a = Areas{iArea}; ICh = B.(a).channels;
                            B.(a).(o).(f) = summarize(R(:,ICh));
                        end
                    end
                case 'distribution'
                    R = readMatrix(sFile,[sGroup,'/CV/',f],1,nCh);
                    Raw = readMatrix(sFile,[sGroup,'/',f],1,nCh);
                    for iArea = 1:numel(Areas)
                        a = Areas{iArea}; ICh = B.(a).channels;
                        B.(a).(f) = summarize(R(:,ICh));
                        B.(a).(f).fullData = summarize(Raw(:,ICh));
                    end
                otherwise
                    error('Unknown plotting mode: %s',sMode);
            end
        end
        S.(sSignal).(sMonkey) = B;
    end
end

%% Save
if bSaveResults
    switch sMode
        case 'rank', sName = 'data_ImgContribution_from_c5_1';
        case 'removal', sName = 'data_ProgressiveRemoval_from_c5_2';
        case 'distribution', sName = 'data_DistributedIndex_from_c5_3';
    end
    sOut = fullfile(sDir,sprintf('%s_valid%d.mat',sName,bUseValidChannels));
    save(sOut,'S','Monkeys','Signals','Areas','Metrics','Orders', ...
        'bUseValidChannels','sMode','-v7.3');
end

%% Plot mean and median rank/removal curves, or channel distributions
for iSignal = 1:numel(Signals)
    sSignal = Signals{iSignal};
    if strcmp(sMode,'removal')
        % One figure per metric and summary statistic, with areas in columns.
        for iMetric = 1:numel(Metrics)
            f = Metrics{iMetric};
            for C = {'mean','median'}
                stat = C{1};
                hFig = figure('Color','w','Name',[sSignal,' | ',f,' | ',stat]);
                TL = tiledlayout(numel(Monkeys),numel(Areas), ...
                    'TileSpacing','compact','Padding','compact');
                AX = gobjects(numel(Monkeys),numel(Areas));
                for iMonkey = 1:numel(Monkeys)
                    m = Monkeys{iMonkey}; B = S.(sSignal).(m);
                    for iArea = 1:numel(Areas)
                        a = Areas{iArea}; ax = nexttile(TL); hold(ax,'on');
                        AX(iMonkey,iArea) = ax;
                        for iOrder = 1:numel(Orders)
                            o = Orders{iOrder};
                            plot(ax,B.nRemoved,B.(a).(o).(f).(stat), ...
                                'Color',OrderColors(iOrder,:),'LineWidth',1.5, ...
                                'DisplayName',o);
                        end
                        xlabel(ax,'Number of images removed'); ylabel(ax,f);
                        title(ax,sprintf('%s | %s (n=%d)',m,a,B.(a).nCh));
                        if strcmp(f,'omega2'), yline(ax,0,'k:','HandleVisibility','off'); end
                        if iMonkey==1 && iArea==1, legend(ax,'Location','best'); end
                    end
                end
                linkaxes(AX(:),'y');
                title(TL,[sSignal,' | Held-out progressive removal | ',stat]);
                funFigBold(hFig,false,12);
            end
        end
    else
        if strcmp(sMode,'rank'), Stats = {'mean','median'}; else, Stats = {'distribution'}; end
        for iStat = 1:numel(Stats)
            stat = Stats{iStat};
            hFig = figure('Color','w','Name',[sSignal,' | ',sMode,' | ',stat]);
            TL = tiledlayout(numel(Monkeys),numel(Metrics), ...
                'TileSpacing','compact','Padding','compact');
            AX = gobjects(numel(Monkeys),numel(Metrics));
            for iMonkey = 1:numel(Monkeys)
                m = Monkeys{iMonkey}; B = S.(sSignal).(m);
                for iMetric = 1:numel(Metrics)
                    f = Metrics{iMetric}; ax = nexttile(TL); hold(ax,'on');
                    AX(iMonkey,iMetric) = ax;
                    Counts = zeros(1,numel(Areas));
                    for iArea = 1:numel(Areas)
                        a = Areas{iArea}; T = B.(a).(f);
                        if strcmp(sMode,'rank')
                            plot(ax,B.rank,T.(stat),'Color',Colors(iArea,:), ...
                                'LineWidth',1.5,'DisplayName',sprintf('%s (n=%d)',a,B.(a).nCh));
                        else
                            v = T.R(isfinite(T.R)); v = v(:);
                            Counts(iArea) = numel(v);
                            if ~isempty(v)
                                boxchart(ax,iArea*ones(size(v)),v,'BoxFaceColor',Colors(iArea,:));
                            end
                        end
                    end
                    ylabel(ax,f); title(ax,[m,' | ',f],'Interpreter','none');
                    if strcmp(sMode,'rank')
                        xlabel(ax,'Training response rank (1 = highest)');
                        if ~strcmp(f,'contribution'), yline(ax,0,'k:','HandleVisibility','off'); end
                        if strcmp(f,'contribution')
                            yline(ax,1/B.nImg,'k:','HandleVisibility','off');
                        end
                        if iMetric==1, legend(ax,'Location','best'); end
                    else
                        xlim(ax,[0.5 numel(Areas)+0.5]); xticks(ax,1:numel(Areas));
                        xticklabels(ax,arrayfun(@(i) sprintf('%s (%d)',Areas{i},Counts(i)), ...
                            1:numel(Areas),'UniformOutput',false));
                    end
                end
            end
            for iMetric = 1:numel(Metrics), linkaxes(AX(:,iMetric),'y'); end
            title(TL,[sSignal,' | Held-out image contribution | ',stat]);
            funFigBold(hFig,false,12);
        end
    end
end
end

function R = readMatrix(sFile,sPath,nRow,nCh)
R = double(h5read(sFile,sPath));
assert(isequal(size(R),[nRow nCh]),'Unexpected dimensions: %s',sPath);
end

function T = summarize(R)
R(~isfinite(R)) = NaN;
T.R = R;
T.nValid = sum(isfinite(R),2);
if isempty(R)
    T.mean = nan(size(R,1),1); T.median = T.mean;
else
    T.mean = mean(R,2,'omitnan');
    T.median = median(R,2,'omitnan');
end
end
