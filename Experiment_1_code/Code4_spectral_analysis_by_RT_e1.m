clear; close all; clc; 
set(groot, 'defaultTextInterpreter','none', ...
    'defaultAxesTickLabelInterpreter','none', ...
    'defaultLegendInterpreter','none');

% Paths
baseDir   = fullfile(fileparts(mfilename('fullpath')),'..','Experiment_1_data');
inputDir  = fullfile(baseDir,'beh_clean_data');
resultDir = fullfile(baseDir,'results_e1');

if ~exist(inputDir,'dir'); mkdir(inputDir); end
if ~exist(resultDir,'dir'); mkdir(resultDir); end

% Settings
fs = 20;
nSurrogate = 1000;
nPad = 32;
alpha = 0.05;
fdrQ = alpha;
peakBins = 6:12; % ~4-8 Hz bins

% Condition mapping
codeToCond = containers.Map('KeyType','int32','ValueType','char');
codeToCond(0) = 'LL';
codeToCond(1) = 'RL';
codeToCond(2) = 'LR';
codeToCond(3) = 'RR';

condNames = {'RR','LL','LR','RL'};

condColor = containers.Map();
condColor('RR') = [254,153,41]/255;
condColor('LL') = [230,97,1]/255;
condColor('LR') = [178,171,210]/255;
condColor('RL') = [94,60,153]/255;

condLabel = containers.Map();
condLabel('RR')='RR'; condLabel('LL')='LL'; condLabel('LR')='LR'; condLabel('RL')='RL';

easyColor = [241,163,64]/255;
diffColor = [153,142,195]/255;
linkColor = [217,217,217]/255;
zeroColor = [0.7 0.7 0.7];

%% 1) Load cleaned data
fileList = dir(fullfile(inputDir, 'obs_*_beh_clean.csv'));
subjectNames = sort(regexprep({fileList.name}, '_beh_clean\.csv$', '', 'once'));
subjectData = cell(numel(subjectNames), 1);

for s = 1:numel(subjectNames)
    filePath = fullfile(inputDir, [subjectNames{s} '_beh_clean.csv']);
    if ~exist(filePath, 'file'); continue; end

    dataTbl = readtable(filePath, 'Delimiter',';');
    dataTbl.resptime = double(dataTbl.resptime);
    dataTbl.ISI_ms = 1700 + 50 * double(dataTbl.ISD);

    instrCode = double(dataTbl.instr_type);
    condText = strings(height(dataTbl),1);
    for r = 1:height(dataTbl)
        condText(r) = string(codeToCond(int32(instrCode(r))));
    end
    dataTbl.condition = cellstr(condText);

    subjectData{s,1} = dataTbl;
end

%% 2) Compute spectra per subject/condition using RT
nSubject = numel(subjectNames);
nCond = numel(condNames);
nFreq = nPad/2;

specc_dev = nan(nSubject, nCond, nFreq);
specc_amp = nan(nSubject, nCond, nFreq);
frex = [];

for s = 1:nSubject
    subjTbl = subjectData{s,1};
    if isempty(subjTbl); continue; end

    for c = 1:nCond
        thisCond = condNames{c};
        condTbl = subjTbl(strcmp(subjTbl.condition, thisCond), :);
        if isempty(condTbl); continue; end

        meanRtByISI = groupsummary(condTbl, 'ISI_ms', 'mean', 'resptime');
        [devCurve, frexTmp, ampCurve] = ARSurrSpectByPs(meanRtByISI.mean_resptime, fs, nSurrogate, nPad);
        if isempty(frex); frex = frexTmp; end
        specc_dev(s,c,:) = devCurve;
        specc_amp(s,c,:) = ampCurve;
    end
end

spectraFile = fullfile(resultDir, 'rt_spectra_cache_e1.mat');
%save(spectraFile, 'specc_dev', 'specc_amp', 'frex', 'subjectNames', 'condNames', 'fs', 'nSurrogate', 'nPad');

%% 3) Stats
load(spectraFile, 'specc_dev', 'specc_amp', 'frex', 'subjectNames', 'condNames', 'fs', 'nSurrogate', 'nPad');
pValue = nan(nCond, nFreq);
tValue = nan(nCond, nFreq);
effectD = nan(nCond, nFreq);

for c = 1:nCond
    for f = 1:nFreq
        oneFreqData = squeeze(specc_dev(:, c, f));
        [~, pValue(c,f), ~, stats] = ttest(oneFreqData, 0, 'Tail','right');
        tValue(c,f) = stats.tstat;
        meanVal = mean(oneFreqData, 'omitnan');
        stdVal = std(oneFreqData, 'omitnan');
        effectD(c,f) = meanVal ./ stdVal;
    end
end

qValue = nan(nCond, nFreq);
sigFdrAll = false(nCond, nFreq);
for c = 1:nCond
    qValue(c,:) = mafdr(pValue(c,:), 'BHFDR', true);
    sigFdrAll(c,:) = qValue(c,:) < fdrQ;
end

sigUncBand = false(nCond, nFreq);
sigFdrBand = false(nCond, nFreq);
qValueBand = nan(nCond, numel(peakBins));
for c = 1:nCond
    pBand = pValue(c, peakBins);
    qBand = mafdr(pBand, 'BHFDR', true);
    qValueBand(c,:) = qBand;
    sigUncBand(c, peakBins) = pBand < alpha;
    sigFdrBand(c, peakBins) = qBand < fdrQ;
end


%% 4) Plot deviation spectrum by RT
meanDev = squeeze(mean(specc_dev,1,'omitnan'));
validCount = squeeze(sum(~isnan(specc_dev),1));
semDev  = squeeze(std(specc_dev,0,1,'omitnan')) ./ max(1, sqrt(validCount));

figSpectrum = figure('Position',[120,120,720,420]);
set(gcf,'defaultAxesFontSize',7);
set(gcf, 'PaperPositionMode','auto');

subplot(2,2,1); hold on;
for c = 1:nCond
    thisCond = condNames{c};
    thisColor = condColor(thisCond);

    sb = shadedErrorBar(frex, meanDev(c,:), semDev(c,:), 'lineProps', {'-','Color',thisColor,'LineWidth',1});
    sb.mainLine.DisplayName = condLabel(thisCond);
    sb.patch.FaceColor = thisColor; sb.patch.FaceAlpha = 0.15;
    set(sb.edge, 'LineWidth',0.01, 'LineStyle',':');

    thisMeanDev = meanDev(c,:);
    scatter(frex(sigUncBand(c,:)), thisMeanDev(sigUncBand(c,:)), 20, 'o', 'MarkerEdgeColor','none','MarkerFaceColor',thisColor, 'HandleVisibility','off');
    scatter(frex(sigFdrBand(c,:)), thisMeanDev(sigFdrBand(c,:)), 40, 's', 'MarkerEdgeColor','none','MarkerFaceColor',thisColor, 'HandleVisibility','off');
end

xlabel('Frequency (Hz)'); ylabel('Deviation');
title('Deviation Spectrum by RT');
box off;
ylim(gca, [-0.002,0.002]);
lg = legend('Location','southwest'); lg.Box='off'; lg.ItemTokenSize = [15,15]; set(lg,'AutoUpdate','off');
hold off;

outSpectrumPdf = fullfile(resultDir,'sig_oscillations-rt_e1.pdf');
outSpectrumPng = fullfile(resultDir,'sig_oscillations-rt_e1.png');
exportgraphics(figSpectrum, outSpectrumPdf, 'ContentType','vector', 'BackgroundColor','none');
exportgraphics(figSpectrum, outSpectrumPng, 'Resolution',600, 'BackgroundColor','white');

%% 5) Find peak frequency for the 4 original conditions
rawPeakByCond = nan(nSubject, 4);
for s = 1:nSubject
    peakFreqs = nan(1,4);
    for c = 1:nCond
        oneSpec = squeeze(specc_dev(s,c,:));
        if all(isnan(oneSpec(peakBins))); continue; end
        [~, maxIdx] = max(oneSpec(peakBins));
        peakFreqs(c) = frex(peakBins(maxIdx));
    end
    rawPeakByCond(s,:) = peakFreqs;
end

validSubjectAnyPeak = any(~isnan(rawPeakByCond),2);
rawPeakPlot = rawPeakByCond(validSubjectAnyPeak,:);

%% 6) Boxplots of peak frequency for the 4 original conditions
figPeak4 = figure('Position',[100,100,700,400]);
set(gcf,'defaultAxesFontSize',6);
set(gcf, 'PaperPositionMode', 'auto');

pointJitter = 0.2;
pointSize = 10;
boxWidth = 0.4;
halfBoxWidth = boxWidth/2;
xBase = repmat(1:4,sum(validSubjectAnyPeak),1);
colorMatrix = [condColor('RR'); condColor('LL'); condColor('LR'); condColor('RL')];
xJitter = xBase + (rand(size(rawPeakPlot,1),4)-0.5)*pointJitter;

ax = subplot(2,2,1); hold(ax,'on');
hb = boxplot(rawPeakPlot, {'RR','LL','LR','RL'}, 'Colors', colorMatrix, 'Widths', boxWidth, 'Notch','off');
set(hb,'LineWidth',1);
for c = 1:4
    scatter(ax, xJitter(:,c), rawPeakPlot(:,c), pointSize, 'MarkerEdgeColor','white', 'MarkerFaceColor', colorMatrix(c,:), 'LineWidth', 0.1);
end
meanRaw4 = mean(rawPeakPlot,1,'omitnan');
for c = 1:4
    plot(ax,[c-halfBoxWidth,c+halfBoxWidth],[meanRaw4(c) meanRaw4(c)],':','Color',colorMatrix(c,:),'LineWidth',1);
end
xlim(ax,[0.5,4.5]); ylim(ax,[1,10]); set(ax, 'YTick', 2:2:10);
set(ax,'FontSize',6);
ylabel(ax,'Peak Frequency (Hz)','FontSize',6);
title(ax,'Raw peak frequency by RT','FontSize',6);
box(ax,'off');

outPeak4Pdf = fullfile(resultDir, 'Peak_frequency_RT_e1.pdf');
outPeak4Png = fullfile(resultDir, 'Peak_frequency_RT_e1.png');
exportgraphics(figPeak4, outPeak4Pdf, 'ContentType','vector', 'BackgroundColor','none');
exportgraphics(figPeak4, outPeak4Png, 'Resolution',600, 'BackgroundColor','white');

%% 7) Compute Easy/Difficult peak values directly from the 4-condition peaks
% Order is RR, LL, LR, RL
easyRaw = mean(rawPeakPlot(:,1:2), 2, 'omitnan');
diffRaw = mean(rawPeakPlot(:,3:4), 2, 'omitnan');
validEasyDiffRaw = ~isnan(easyRaw) & ~isnan(diffRaw);

subjectValid = string(subjectNames(validSubjectAnyPeak))';
subjectEasyDiffRaw = subjectValid(validEasyDiffRaw);
easyRawPlot = easyRaw(validEasyDiffRaw);
diffRawPlot = diffRaw(validEasyDiffRaw);

%% 8) Plot Easy vs Difficult boxplots
boxPairJitter = 0.2;
figEasyDiffBox = figure('Position',[120,120,560,280]);
set(gcf,'defaultAxesFontSize',7);
set(gcf,'PaperPositionMode','auto');

ax = subplot(1,2,1); hold(ax,'on');
nRaw = numel(easyRawPlot);
xEasyRaw = 1 + (rand(nRaw,1)-0.5)*boxPairJitter;
xDiffRaw = 2 + (rand(nRaw,1)-0.5)*boxPairJitter;

hb = boxplot([easyRawPlot, diffRawPlot], {'Easy','Difficult'}, 'Colors', [easyColor; diffColor], 'Widths', 0.4, 'Notch','off');
set(hb,'LineWidth',1);
for i = 1:nRaw
    plot([xEasyRaw(i), xDiffRaw(i)], [easyRawPlot(i), diffRawPlot(i)], '-', 'Color', linkColor, 'LineWidth', 0.7, 'HandleVisibility','off');
end
scatter(xEasyRaw, easyRawPlot, 18, 'filled', 'MarkerFaceColor', easyColor, 'MarkerEdgeColor','white', 'LineWidth',0.2);
scatter(xDiffRaw, diffRawPlot, 18, 'filled', 'MarkerFaceColor', diffColor, 'MarkerEdgeColor','white', 'LineWidth',0.2);
meanEasyRaw = mean(easyRawPlot,'omitnan');
meanDiffRaw = mean(diffRawPlot,'omitnan');
plot([1-0.2,1+0.2], [meanEasyRaw meanEasyRaw], ':', 'Color', easyColor, 'LineWidth',1);
plot([2-0.2,2+0.2], [meanDiffRaw meanDiffRaw], ':', 'Color', diffColor, 'LineWidth',1);
xlim([0.5,2.5]); ylim([0,10]);
ylabel('Peak Frequency (Hz)');
title('RT: Easy - Difficult (raw)');
box off;
hold off;

outEasyDiffBoxPdf = fullfile(resultDir,'Peak_frequency_easy_vs_difficult_RT_e1.pdf');
outEasyDiffBoxPng = fullfile(resultDir,'Peak_frequency_easy_vs_difficult_RT_e1.png');
exportgraphics(figEasyDiffBox, outEasyDiffBoxPdf, 'ContentType','vector', 'BackgroundColor','none');
exportgraphics(figEasyDiffBox, outEasyDiffBoxPng, 'Resolution',600, 'BackgroundColor','white');

%% 9) Plot Easy - Difficult peak difference scatter
deltaRaw = easyRawPlot - diffRawPlot;
isPosRaw = deltaRaw > 0;
isNegRaw = deltaRaw < 0;
isZeroRaw = deltaRaw == 0;
nPosRaw = sum(isPosRaw);
nNegRaw = sum(isNegRaw);
nBinomRaw = nPosRaw + nNegRaw;
if nBinomRaw > 0
    pLowerRaw = binocdf(nPosRaw, nBinomRaw, 0.5);
    pUpperRaw = 1 - binocdf(nPosRaw - 1, nBinomRaw, 0.5);
    pBinomRaw = min(1, 2 * min(pLowerRaw, pUpperRaw));
else
    pBinomRaw = NaN;
end
meanDeltaRaw = mean(deltaRaw, 'omitnan');

figDiffScatter = figure('Position',[120,120,560,280]);
set(gcf,'defaultAxesFontSize',7);
set(gcf,'PaperPositionMode','auto');

ax = subplot(1,2,1); hold(ax,'on');
yline(0, '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.9, 'HandleVisibility','off');
xCenter = 1;
scatterJitter = 0.06;
xJitterRaw = xCenter + (rand(numel(deltaRaw),1)-0.5)*scatterJitter;

s1 = scatter(xJitterRaw(isPosRaw), deltaRaw(isPosRaw), 35, 'filled', 'MarkerFaceColor', easyColor, 'MarkerEdgeColor', easyColor, 'LineWidth', 0.5);
s1.MarkerFaceAlpha = 0.65; s1.MarkerEdgeAlpha = 0.65;
s2 = scatter(xJitterRaw(isNegRaw), deltaRaw(isNegRaw), 35, 'filled', 'MarkerFaceColor', diffColor, 'MarkerEdgeColor', diffColor, 'LineWidth', 0.5);
s2.MarkerFaceAlpha = 0.65; s2.MarkerEdgeAlpha = 0.65;
s0 = scatter(xJitterRaw(isZeroRaw), deltaRaw(isZeroRaw), 35, 'filled', 'MarkerFaceColor', zeroColor, 'MarkerEdgeColor', zeroColor, 'LineWidth', 0.5);
s0.MarkerFaceAlpha = 0.65; s0.MarkerEdgeAlpha = 0.65;
plot([xCenter-0.05, xCenter+0.05], [meanDeltaRaw, meanDeltaRaw], 'k-', 'LineWidth', 1.2);

ylabel('Peak frequency (Hz)');
title('RT: Easy - Difficult difference (raw)');
ylim([-4,4]);
xlim([0.85, 1.15]);
set(gca, 'XTick', []);
yLimRaw = ylim;
text(0.87, yLimRaw(2) - 0.08*(yLimRaw(2)-yLimRaw(1)), sprintf('Binomial p = %.3f', pBinomRaw), 'FontSize',7, 'HorizontalAlignment','left', 'Color','black');
text(0.87, yLimRaw(2) - 0.16*(yLimRaw(2)-yLimRaw(1)), sprintf('Dif > 0: \\color[rgb]{%.3f,%.3f,%.3f}%d\\color{black}/%d', easyColor(1), easyColor(2), easyColor(3), nPosRaw, numel(deltaRaw)), 'Interpreter','tex', 'FontSize',7, 'HorizontalAlignment','left');
box off;
hold off;

outDiffScatterPdf = fullfile(resultDir,'Peak_frequency_easy_minus_difficult_RT_e1.pdf');
outDiffScatterPng = fullfile(resultDir,'Peak_frequency_easy_minus_difficult_RT_e1.png');
exportgraphics(figDiffScatter, outDiffScatterPdf, 'ContentType','vector', 'BackgroundColor','none');
exportgraphics(figDiffScatter, outDiffScatterPng, 'Resolution',600, 'BackgroundColor','white');

%% 10) Prepare for LMM
subjValidNames = string(subjectNames(validSubjectAnyPeak))';

rawPeakWide = array2table(rawPeakPlot, 'VariableNames', condNames);
rawPeakWide.subject = subjValidNames;
rawPeakWide = movevars(rawPeakWide, 'subject', 'Before', 1);

rawPeakLong = stack(rawPeakWide, condNames, 'NewDataVariableName','peak_raw', 'IndexVariableName','condition');
rawPeakLong.subject = string(rawPeakLong.subject);
rawPeakLong.condition = string(rawPeakLong.condition);
rawPeakLong.sub_id = cellfun(@(s) str2double(regexp(s,'\d+','match','once')), cellstr(rawPeakLong.subject));

condText = string(rawPeakLong.condition);
rawPeakLong.hemi = cellstr(extractBetween(condText,1,1));
rawPeakLong.hand = cellstr(extractBetween(condText,2,2));
rawPeakLong = rawPeakLong(:,{'subject','sub_id','condition','hemi','hand','peak_raw'});

meanRtByCond = nan(numel(subjectNames), numel(condNames));
for s = 1:numel(subjectNames)
    subjTbl = subjectData{s,1};
    if isempty(subjTbl); continue; end
    for c = 1:numel(condNames)
        oneRt = subjTbl.resptime(strcmp(subjTbl.condition, condNames{c}));
        if ~isempty(oneRt); meanRtByCond(s,c) = mean(oneRt,'omitnan'); end
    end
end

rtWide = array2table(meanRtByCond(validSubjectAnyPeak,:), 'VariableNames', condNames);
rtWide.subject = subjValidNames;
rtWide = movevars(rtWide, 'subject', 'Before', 1);
rtLong = stack(rtWide, condNames, 'NewDataVariableName','RT_mean', 'IndexVariableName','condition');
rtLong.subject = string(rtLong.subject);
rtLong.condition = string(rtLong.condition);

rawPeakLong = innerjoin(rawPeakLong, rtLong, 'Keys',{'subject','condition'});
rawPeakLong = rawPeakLong(:,{'subject','sub_id','condition','hemi','hand','peak_raw','RT_mean'});
rawPeakLong = sortrows(rawPeakLong, {'condition','sub_id'});

outRawLongXlsx = fullfile(resultDir, 'raw_peak_fre_RT_long_e1.xlsx');
if exist(outRawLongXlsx,'file'); delete(outRawLongXlsx); end
writetable(rawPeakLong, outRawLongXlsx, 'Sheet','raw_peak_long');

easyDiffTable = table(subjectEasyDiffRaw, easyRawPlot, diffRawPlot, deltaRaw, 'VariableNames', {'subject','easy_peak_raw','difficult_peak_raw','easy_minus_difficult_raw'});
outEasyDiffXlsx = fullfile(resultDir, 'easy_difficult_RT_peak_e1.xlsx');
if exist(outEasyDiffXlsx,'file'); delete(outEasyDiffXlsx); end
writetable(easyDiffTable, outEasyDiffXlsx, 'Sheet','easy_diff');