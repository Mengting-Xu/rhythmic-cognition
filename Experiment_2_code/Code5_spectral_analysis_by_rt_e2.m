clear; close all; clc;  
set(groot, 'defaultTextInterpreter', 'none', ...
    'defaultAxesTickLabelInterpreter', 'none', ...
    'defaultLegendInterpreter', 'none');

% Paths
baseDir   = fullfile(fileparts(mfilename('fullpath')),'..','Experiment_2_data','beh_data');
resultDir = fullfile(baseDir, 'results_e2');
inputDir  = fullfile(baseDir, 'clean_data');
if ~exist(resultDir, 'dir'), mkdir(resultDir); end
if ~exist(inputDir, 'dir'), mkdir(inputDir); end

% Settings
condNames = {'same_symbols', 'same_side_diff_symbols', 'different_sides'};
condShort = {'same-sym','same-side-dif-sym','dif-sides'};
fs = 20;
nSurrogate = 1000;
nPad = 32;
alpha = 0.05;
q_fdr      = alpha;
band_idx = 6:12;

% Condition mapping
instrRange = 1:16;
codeToCond = repmat({'unknown'}, numel(instrRange), 1);
codeToCond(1:4)  = {'same_symbols'};
codeToCond(5:8)  = {'same_side_diff_symbols'};
codeToCond(9:16) = {'different_sides'};

condColor = containers.Map();
condColor('same_symbols')           = [ 46, 90,167] / 255;   % #2E5AA7
condColor('same_side_diff_symbols') = [134,197,255] / 255;   % #86C5FF
condColor('different_sides')        = [255,166, 43] / 255;   % #FFA62B
linkColor = [217,217,217] / 255;
zeroColor = [0.7 0.7 0.7];

%% 1) Load cleaned per-subject data
fileList = dir(fullfile(inputDir, 'obs_*_clean.csv'));
subjectNames = sort(regexprep({fileList.name}, '_clean\.csv$', '', 'once'));
nSubject = numel(subjectNames);

subjectData = cell(nSubject,1);
validSubjectIdx = [];

for s = 1:nSubject
    filePath = fullfile(inputDir, [subjectNames{s} '_clean.csv']);
    if ~isfile(filePath), continue; end

    dataTbl = readtable(filePath, 'Delimiter', ';');
    dataTbl.resptime = double(dataTbl.resptime);
    dataTbl.ISI_ms = 1200 + 50 * double(dataTbl.ISI);
    instrCode = double(dataTbl.instr_type) + 1;
    dataTbl.condition = codeToCond(instrCode);

    subjectData{s} = dataTbl;
    validSubjectIdx(end+1) = s; 
end

%% 2) Compute spectra by condition using RT
nFreq = nPad/2;
nCond = numel(condNames);

specc_dev = nan(nSubject, nCond, nFreq);
specc_amp = nan(nSubject, nCond, nFreq);
frex = [];

for s = validSubjectIdx
    subjTbl = subjectData{s};
    if isempty(subjTbl), continue; end

    for c = 1:nCond
        condTbl = subjTbl(strcmp(subjTbl.condition, condNames{c}), :);
        if isempty(condTbl), continue; end

        meanRtByIsi = groupsummary(condTbl, 'ISI_ms', 'mean', 'resptime');
        [devCurve, frexTmp, ampCurve] = ARSurrSpectByPs(meanRtByIsi.mean_resptime, fs, nSurrogate, nPad);
        if isempty(frex); frex = frexTmp; end
        specc_dev(s, c, :) = devCurve;
        specc_amp(s, c, :) = ampCurve;
    end
end

spectraFile = fullfile(resultDir, 'rt_spectra_cache_e2.mat');
%save(spectraFile, 'specc_dev', 'specc_amp', 'frex', 'subjectNames', 'condNames', 'fs', 'nSurrogate', 'nPad');
load(spectraFile, 'specc_dev', 'specc_amp', 'frex', 'subjectNames', 'condNames', 'fs', 'nSurrogate', 'nPad');
%% 3) Full-frequency and band-limited statistics
[nSubject, nCond, nFreq] = size(specc_dev);
t_dev = nan(nCond, nFreq);
p_dev = nan(nCond, nFreq);
q_dev = nan(nCond, nFreq);
d_dev = nan(nCond, nFreq);
sig_fdr = false(nCond, nFreq);

for ci = 1:nCond
    for fi = 1:nFreq
        data = squeeze(specc_dev(:, ci, fi));
        [~, p_dev(ci,fi), ~, stats] = ttest(data, 0, 'Tail','right');
        t_dev(ci,fi) = stats.tstat;
        d_dev(ci,fi) = mean(data, 'omitnan') ./ std(data, 'omitnan');
    end
    q_dev(ci,:) = mafdr(p_dev(ci,:), 'BHFDR', true);
    sig_fdr(ci,:) = q_dev(ci,:) < q_fdr;
end

sig_unc_band = false(nCond, nFreq);
sig_fdr_band = false(nCond, nFreq);
qb_condi = nan(nCond, numel(band_idx));

for ci = 1:nCond
    pb = p_dev(ci, band_idx);
    qb = mafdr(pb, 'BHFDR', true);
    qb_condi(ci, :) = qb;
    sig_unc_band(ci, band_idx) = pb < alpha;
    sig_fdr_band(ci, band_idx) = qb < q_fdr;
end


%% 4) Deviation spectrum
meanDev = squeeze(mean(specc_dev,1,'omitnan'));
semDev  = squeeze(std(specc_dev,0,1,'omitnan')) ./ max(1, sqrt(squeeze(sum(~isnan(specc_dev),1))));

figSpectrum = figure('Position',[100,100,700,400]);
set(gcf,'defaultAxesFontSize',6);
set(gcf, 'PaperPositionMode', 'auto');

subplot(2,2,1); hold on;
for c = 1:nCond
    thisColor = condColor(condNames{c});
    sb = shadedErrorBar(frex, meanDev(c,:), semDev(c,:), ...
        'lineProps', {'-','Color',thisColor,'LineWidth',1});
    sb.mainLine.DisplayName = condShort{c};
    sb.patch.FaceColor      = thisColor;
    sb.patch.FaceAlpha      = 0.3;
    set(sb.edge, 'LineWidth',0.01, 'LineStyle',':');

    this_sig_unc = sig_unc_band(c,:);
    scatter(frex(this_sig_unc), meanDev(c,this_sig_unc), 20, 'o', ...
        'MarkerEdgeColor','none','MarkerFaceColor',thisColor, 'HandleVisibility','off');

    this_sig_fdr = sig_fdr_band(c,:);
    scatter(frex(this_sig_fdr), meanDev(c,this_sig_fdr), 40, 's', ...
        'MarkerEdgeColor','none','MarkerFaceColor',thisColor, 'HandleVisibility','off');
end
title('Deviation Spectrum by RT');
xlabel('Frequency (Hz)'); ylabel('Deviation');
ylim(gca, [-0.002,0.002]);
lg = legend('Location','best'); lg.Box='off'; lg.FontSize = 5; lg.ItemTokenSize = [10,10];
box off; hold off;

outSpectrumPdf = fullfile(resultDir, 'sig_oscillations-rt_e2.pdf');
outSpectrumPng = fullfile(resultDir, 'sig_oscillations-rt_e2.png');
exportgraphics(figSpectrum, outSpectrumPdf, 'ContentType','vector', 'BackgroundColor','none');
exportgraphics(figSpectrum, outSpectrumPng, 'Resolution',600, 'BackgroundColor','white');

%% 5) Find peak frequency
rawPeakByCond = nan(numel(subjectNames), 3);
for s = 1:numel(subjectNames)
    peakFreqs = nan(1,3);
    for c = 1:nCond
        oneSpec = squeeze(specc_dev(s,c,:));
        if all(isnan(oneSpec(band_idx))), continue; end
        [~, maxIdx] = max(oneSpec(band_idx));
        peakFreqs(c) = frex(band_idx(maxIdx));
    end
    rawPeakByCond(s,:) = peakFreqs;
end

validSubjectAnyPeak = any(~isnan(rawPeakByCond),2);
rawPeakPlot = rawPeakByCond(validSubjectAnyPeak,:);

%% 6) Boxplots of raw peak frequency with paired gray links
figPeak = figure('Position',[100,100,600,400]);
set(gcf,'defaultAxesFontSize',6);
set(gcf, 'PaperPositionMode', 'auto');

pointJitter = 0.1;
pointSize = 10;
boxWidth = 0.32;
halfBoxWidth = boxWidth/2;
xBase = repmat(1:3,sum(validSubjectAnyPeak),1);
colorMatrix = [condColor('same_symbols'); condColor('same_side_diff_symbols'); condColor('different_sides')];

rng(101);
xJitter = xBase + (rand(size(rawPeakPlot,1),3)-0.5)*pointJitter;

ax = subplot(2,2,1); hold(ax,'on');
hb = boxplot(rawPeakPlot, {'same-sym','same-side-dif-sym','dif-sides'}, 'Colors',colorMatrix,'Widths',boxWidth,'Notch','off');
set(hb,'LineWidth',1);
meanRaw = mean(rawPeakPlot,1,'omitnan');
for s = 1:size(rawPeakPlot,1)
    plot(ax, xJitter(s,:), rawPeakPlot(s,:), '-', 'Color', linkColor, 'LineWidth', 0.7, 'HandleVisibility','off');
end
for c=1:3
    scatter(ax,xJitter(:,c),rawPeakPlot(:,c),pointSize,'MarkerEdgeColor','white','MarkerFaceColor',colorMatrix(c,:),'LineWidth',0.1);
    plot(ax,[c-halfBoxWidth,c+halfBoxWidth],[meanRaw(c) meanRaw(c)],':','Color',colorMatrix(c,:),'LineWidth',1);
end
xlim(ax,[0.5,3.5]); ylim(ax,[1,10]); set(ax, 'YTick', 2:2:10);
set(ax,'FontSize',6);
ylabel(ax,'Peak Frequency (Hz)','FontSize',6);
title(ax,'Peak frequency by RT','FontSize',6);
box(ax,'off');

outPeakPdf = fullfile(resultDir, 'Peak_frequency_raw_RT_e2.pdf');
outPeakPng = fullfile(resultDir, 'Peak_frequency_raw_RT_e2.png');
exportgraphics(figPeak, outPeakPdf, 'ContentType','vector', 'BackgroundColor','none');
exportgraphics(figPeak, outPeakPng, 'Resolution',600, 'BackgroundColor','white');

%% 7) Prepare for LMM
subjValidNames = string(subjectNames(validSubjectAnyPeak))';
condLongNames = {'same-sym','same-side-dif-sym','dif-sides'};

rawPeakWide = array2table(rawPeakPlot, 'VariableNames', condLongNames);
rawPeakWide.subject = subjValidNames;
rawPeakWide = movevars(rawPeakWide, 'subject', 'Before', 1);

rawPeakLong = stack(rawPeakWide, condLongNames, 'NewDataVariableName','peak_raw', 'IndexVariableName','condition');
rawPeakLong.sub_id = cellfun(@(s) str2double(regexp(s,'\d+','match','once')), cellstr(rawPeakLong.subject));
rawPeakLong = rawPeakLong(:, {'subject','sub_id','condition','peak_raw'});
rawPeakLong.subject = string(rawPeakLong.subject);
rawPeakLong.condition = string(rawPeakLong.condition);

meanRtByCond = nan(numel(subjectNames), numel(condNames));
for s = 1:numel(subjectNames)
    subjTbl = subjectData{s};
    if isempty(subjTbl), continue; end
    for c = 1:numel(condNames)
        oneRt = subjTbl.resptime(strcmp(subjTbl.condition, condNames{c}));
        if ~isempty(oneRt), meanRtByCond(s,c) = mean(oneRt, 'omitnan'); end
    end
end

rtWide = array2table(meanRtByCond(validSubjectAnyPeak,:), 'VariableNames', condLongNames);
rtWide.subject = string(subjectNames(validSubjectAnyPeak))';
rtWide = movevars(rtWide, 'subject', 'Before', 1);
rtLong = stack(rtWide, condLongNames, 'NewDataVariableName','RT_mean', 'IndexVariableName','condition');
rtLong.subject = string(rtLong.subject);
rtLong.condition = string(rtLong.condition);

rawPeakLong = innerjoin(rawPeakLong, rtLong, 'Keys', {'subject','condition'});
rawPeakLong = rawPeakLong(:, {'subject','sub_id','condition','peak_raw','RT_mean'});
rawPeakLong = sortrows(rawPeakLong, 'sub_id');

outRawLongFile = fullfile(resultDir, 'raw_peak_fre_RT_long_e2.xlsx');
if exist(outRawLongFile, 'file'), delete(outRawLongFile); end
writetable(rawPeakLong, outRawLongFile, 'Sheet', 'raw_peak_long');

% Save outputs for bimodality analysis
bimodalInputFile = fullfile(resultDir, 'bimodal_peak_input_rt_e2.mat');

subject_names = string(subjValidNames(:));
raw_peak_plot = rawPeakPlot;
raw_peak_long = rawPeakLong;
peak_freq_vals = frex(band_idx);
cond_short = condShort;

save(bimodalInputFile, ...
    'subject_names', ...
    'raw_peak_plot', ...
    'raw_peak_long', ...
    'peak_freq_vals', ...
    'cond_short');
