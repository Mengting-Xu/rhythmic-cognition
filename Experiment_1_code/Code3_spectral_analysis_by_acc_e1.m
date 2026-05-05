clear; close all; clc; 
set(groot, 'defaultTextInterpreter','none', ...
              'defaultAxesTickLabelInterpreter','none', ...
              'defaultLegendInterpreter','none');

rootDir  = fullfile(fileparts(mfilename('fullpath')),'..','Experiment_1_data');
cleanDir = fullfile(rootDir,'beh_clean_data');
outDir   = fullfile(rootDir,'results_e1');

if ~exist(cleanDir,'dir'); mkdir(cleanDir); end
if ~exist(outDir,'dir');   mkdir(outDir);   end

srate   = 20;
nARSurr = 1000;
pad     = 32;

raw_map = containers.Map('KeyType','int32','ValueType','char');
raw_map(0) = 'LL';  % target, hand
raw_map(1) = 'RL';
raw_map(2) = 'LR';
raw_map(3) = 'RR';

conditions = {'RR','LL','LR','RL'};

color_map = containers.Map();
color_map('RR') = [254,153,41]/255;
color_map('LL') = [230,97,1]/255;
color_map('LR') = [178,171,210]/255;
color_map('RL') = [94,60,153]/255;

abbrevs = containers.Map();
abbrevs('RR')='RR'; abbrevs('LL')='LL'; abbrevs('LR')='LR'; abbrevs('RL')='RL';

easyColor = [241,163,64]/255;
diffColor = [153,142,195]/255;
linkGray  = [217,217,217]/255;

%% 1) Load cleaned data per subject
files = dir(fullfile(cleanDir, 'obs_*_beh_clean.csv'));
subjects = sort(regexprep({files.name}, '_beh_clean\.csv$', '', 'once'));
allData = cell(numel(subjects), 1);

for i = 1:numel(subjects)
    fcsv = fullfile(cleanDir, [subjects{i} '_beh_clean.csv']);
    if ~exist(fcsv, 'file'); continue; end
    T = readtable(fcsv, 'Delimiter',';');
    T.respcorrect = double(T.respcorrect);
    T.ISI_ms = 1700 + 50 * double(T.ISD);
    it = double(T.instr_type);
    cond = strings(height(T),1);
    for r = 1:height(T)
        cond(r) = string(raw_map(int32(it(r))));
    end
    T.condition = cellstr(cond);

    allData{i,1} = T;
end

%% 2) Compute spectra per subject/condition
nSubj = numel(subjects);
specc_dev = nan(nSubj, numel(conditions), pad/2);
specc_amp = nan(nSubj, numel(conditions), pad/2);
frex = [];

for i = 1:nSubj
    Ti = allData{i,1};
    if isempty(Ti); continue; end

    for ci = 1:numel(conditions)
        cname = conditions{ci};
        Tc = Ti(strcmp(Ti.condition, cname), :);
        if isempty(Tc); continue; end
        aggC = groupsummary(Tc, 'ISI_ms', 'mean', 'respcorrect');
        [dC, frex, aC] = ARSurrSpectByPs(aggC.mean_respcorrect, srate, nARSurr, pad);
        specc_dev(i,ci,:) = dC;
        specc_amp(i,ci,:) = aC;
    end
end

spectraFile = fullfile(outDir, 'acc_spectra_cache_e1.mat');
%save(spectraFile, 'specc_dev', 'specc_amp', 'frex', 'subjects', 'conditions', 'srate', 'nARSurr', 'pad');

%% 3) Stats
load(spectraFile, 'specc_dev', 'specc_amp', 'frex', 'subjects', 'conditions', 'srate', 'nARSurr', 'pad');
[~, nCond, nFreq] = size(specc_dev);
alpha = 0.05; q_fdr = alpha;

p_dev = nan(nCond, nFreq);
t_dev = nan(nCond, nFreq);
d_dev = nan(nCond, nFreq);

for ci = 1:nCond
    for fi = 1:nFreq
        data = squeeze(specc_dev(:, ci, fi));
        [~, p_dev(ci,fi), ~, stats] = ttest(data, 0, 'Tail','right');
        t_dev(ci,fi) = stats.tstat;
        m = mean(data,'omitnan');
        sd = std(data,'omitnan');
        d_dev(ci,fi) = m ./ sd;
    end
end

q_dev  = nan(nCond, nFreq);
sig_fdr = false(nCond, nFreq);
for ci = 1:nCond
    q_dev(ci,:) = mafdr(p_dev(ci,:), 'BHFDR', true);
    sig_fdr(ci,:) = q_dev(ci,:) < q_fdr;
end

% limited markers
band_idx = 6:12; % target frequency bins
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

%% 4) Plot significant oscillations
mean_dev = squeeze(mean(specc_dev,1,'omitnan'));
valid_n_dev = squeeze(sum(~isnan(specc_dev),1));
sem_dev  = squeeze(std(specc_dev,0,1,'omitnan')) ./ max(1, sqrt(valid_n_dev));

fig_sig = figure('Position',[120,120,720,420]);
set(gcf,'defaultAxesFontSize',7);
set(gcf, 'PaperPositionMode','auto');

subplot(2,2,1); hold on;
for ci = 1:nCond
    cname = conditions{ci};
    col = color_map(cname);

    sb = shadedErrorBar(frex, mean_dev(ci,:), sem_dev(ci,:), ...
        'lineProps', {'-','Color',col,'LineWidth',1});
    sb.mainLine.DisplayName = abbrevs(cname);
    sb.patch.FaceColor = col; sb.patch.FaceAlpha = 0.15;
    set(sb.edge, 'LineWidth',0.01, 'LineStyle',':');

    mdev = mean_dev(ci,:);
    scatter(frex(sig_unc_band(ci,:)), mdev(sig_unc_band(ci,:)), 20, 'o', ...
        'MarkerEdgeColor','none','MarkerFaceColor',col, ...
        'HandleVisibility','off');
    scatter(frex(sig_fdr_band(ci,:)), mdev(sig_fdr_band(ci,:)), 40, 's', ...
        'MarkerEdgeColor','none','MarkerFaceColor',col, ...
        'HandleVisibility','off');
end

xlabel('Frequency (Hz)'); ylabel('Deviation');
title('Deviation Spectrum by Accuracy');
box off;
ylim(gca, [-0.01, 0.01]);
lg = legend('Location','southwest'); lg.Box='off'; lg.ItemTokenSize = [15,15]; set(lg,'AutoUpdate','off');
hold off;

outSigOscPdf = fullfile(outDir,'sig_oscillations-acc_e1.pdf');
outSigOscPng = fullfile(outDir,'sig_oscillations-acc_e1.png');
exportgraphics(fig_sig, outSigOscPdf, 'ContentType','vector', 'BackgroundColor','none');
exportgraphics(fig_sig, outSigOscPng, 'Resolution',600, 'BackgroundColor','white');

%% 5) Find peak frequency for the 4 original conditions
peakFreq_power = nan(numel(subjects), 4);
for i = 1:numel(subjects)
    peak_freqs = nan(1,4);
    for c = 1:nCond
        v = squeeze(specc_dev(i,c,:));
        if all(isnan(v(band_idx))); continue; end
        [~, j] = max(v(band_idx));
        peak_freqs(c) = frex(band_idx(j));
    end
    peakFreq_power(i,:) = peak_freqs;
end

validRowAny = any(~isnan(peakFreq_power),2);
raw_plot = peakFreq_power(validRowAny,:);


%% 6) Plot peak frequency for the 4 original conditions
jitterWidth = 0.15; markerSize = 10; boxWidth = 0.4; halfBW = boxWidth/2;
baseX = repmat(1:4,sum(validRowAny),1);
col_RR = [254,153,41]/255;
col_LL = [230,97,1]/255;
col_LR = [178,171,210]/255;
col_RL = [94,60,153]/255;
box_colors = [col_RR; col_LL; col_LR; col_RL];
xj = baseX + (rand(size(raw_plot,1),4)-0.5)*jitterWidth;

fig_peak4 = figure('Position',[100,100,700,400]);
set(gcf,'defaultAxesFontSize',6);
set(gcf, 'PaperPositionMode', 'auto');

% raw peak frequency boxplot
ax = subplot(2,2,1); hold(ax,'on');
hb = boxplot(raw_plot, {'RR','LL','LR','RL'}, 'Colors', box_colors, 'Widths', boxWidth, 'Notch','off');
set(hb,'LineWidth',1);

for c=1:4
    scatter(ax, xj(:,c), raw_plot(:,c), markerSize, 'MarkerEdgeColor','white', ...
        'MarkerFaceColor', box_colors(c,:), 'LineWidth', 0.1);
end
means_raw = nanmean(raw_plot,1);
for c=1:4
    plot(ax,[c-halfBW,c+halfBW],[means_raw(c) means_raw(c)],':','Color',box_colors(c,:),'LineWidth',1);
end
xlim(ax,[0.5,4.5]); ylim(ax,[1,10]); set(ax, 'YTick', 2:2:10);
set(ax,'FontSize',6);
ylabel(ax,'Peak Frequency (Hz)','FontSize',6);
title(ax,'Raw peak frequency by Accuracy','FontSize',6);
box(ax,'off');

outPeak4Pdf = fullfile(outDir, 'Peak_frequency_acc_e1.pdf');
outPeak4Png = fullfile(outDir, 'Peak_frequency_acc_e1.png');
exportgraphics(fig_peak4, outPeak4Pdf, 'ContentType','vector', 'BackgroundColor','none');
exportgraphics(fig_peak4, outPeak4Png, 'Resolution',600, 'BackgroundColor','white');

%% 7) Compute Easy/Difficult peak values 

easy_raw = mean(raw_plot(:,1:2), 2, 'omitnan');
diff_raw = mean(raw_plot(:,3:4), 2, 'omitnan');


valid_easy_diff_raw = ~isnan(easy_raw) & ~isnan(diff_raw);

subj_easy_diff_raw = string(subjects(validRowAny))';
subj_easy_diff_raw = subj_easy_diff_raw(valid_easy_diff_raw);

easy_plot_raw = easy_raw(valid_easy_diff_raw);
diff_plot_raw = diff_raw(valid_easy_diff_raw);


%% 8) Plot Easy vs Difficult boxplots 
fig_easybox = figure('Position',[120,120,560,280]);
set(gcf,'defaultAxesFontSize',7);
set(gcf,'PaperPositionMode','auto');
ax = subplot(1,2,1); hold(ax,'on');
jitterED = 0.2;
nRaw = numel(easy_plot_raw);
x_easy_raw = 1 + (rand(nRaw,1)-0.5)*jitterED;
x_diff_raw = 2 + (rand(nRaw,1)-0.5)*jitterED;

hb = boxplot([easy_plot_raw, diff_plot_raw], {'Easy','Difficult'}, ...
    'Colors', [easyColor; diffColor], 'Widths', 0.4, 'Notch','off');
set(hb,'LineWidth',1);

for i = 1:nRaw
    plot([x_easy_raw(i), x_diff_raw(i)], [easy_plot_raw(i), diff_plot_raw(i)], '-', ...
        'Color', linkGray, 'LineWidth', 0.7, 'HandleVisibility','off');
end

scatter(x_easy_raw, easy_plot_raw, 18, 'filled', ...
    'MarkerFaceColor', easyColor, 'MarkerEdgeColor','white', 'LineWidth',0.2);
scatter(x_diff_raw, diff_plot_raw, 18, 'filled', ...
    'MarkerFaceColor', diffColor, 'MarkerEdgeColor','white', 'LineWidth',0.2);

mean_easy_raw = mean(easy_plot_raw,'omitnan');
mean_diff_raw = mean(diff_plot_raw,'omitnan');
nDiffPos_raw = sum(diff_plot_raw > 0);
nDiffTot_raw = numel(diff_plot_raw);
plot([1-0.2,1+0.2], [mean_easy_raw mean_easy_raw], ':', 'Color', easyColor, 'LineWidth',1);
plot([2-0.2,2+0.2], [mean_diff_raw mean_diff_raw], ':', 'Color', diffColor, 'LineWidth',1);

xlim([0.5,2.5]);
ylim([0,10]);
ylabel('Peak Frequency (Hz)');
title(sprintf('Accuracy: Easy - Difficult', nDiffPos_raw, nDiffTot_raw));
box off;
hold off;

outEasyBoxPdf = fullfile(outDir,'Peak_frequency_easy_vs_difficult_e1.pdf');
outEasyBoxPng = fullfile(outDir,'Peak_frequency_easy_vs_difficult_e1.png');
exportgraphics(fig_easybox, outEasyBoxPdf, 'ContentType','vector', 'BackgroundColor','none');
exportgraphics(fig_easybox, outEasyBoxPng, 'Resolution',600, 'BackgroundColor','white');

%% 9) Plot Easy - Difficult peak difference
delta_peak_raw = easy_plot_raw - diff_plot_raw;

posMask_raw  = delta_peak_raw > 0;
negMask_raw  = delta_peak_raw < 0;
zeroMask_raw = delta_peak_raw == 0;

nPos_raw = sum(posMask_raw);
nNeg_raw = sum(negMask_raw);
nBinom_raw = nPos_raw + nNeg_raw;
if nBinom_raw > 0
    pLower_raw = binocdf(nPos_raw, nBinom_raw, 0.5);
    pUpper_raw = 1 - binocdf(nPos_raw - 1, nBinom_raw, 0.5);
    pBinom_raw = min(1, 2 * min(pLower_raw, pUpper_raw));
else
    pBinom_raw = NaN;
end
mean_delta_raw = mean(delta_peak_raw, 'omitnan');


fig_delta = figure('Position',[120,120,560,280]);
set(gcf,'defaultAxesFontSize',7);
set(gcf,'PaperPositionMode','auto');

ax = subplot(1,2,1); hold(ax,'on');
yline(0, '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.9, 'HandleVisibility','off');

x_center = 1;
jitterWidth = 0.06;
x_jitter_raw = x_center + (rand(numel(delta_peak_raw),1)-0.5)*jitterWidth;

s1 = scatter(x_jitter_raw(posMask_raw), delta_peak_raw(posMask_raw), 35, 'filled', ...
    'MarkerFaceColor', easyColor, 'MarkerEdgeColor', easyColor, 'LineWidth', 0.5);
s1.MarkerFaceAlpha = 0.65;
s1.MarkerEdgeAlpha = 0.65;

s2 = scatter(x_jitter_raw(negMask_raw), delta_peak_raw(negMask_raw), 35, 'filled', ...
    'MarkerFaceColor', diffColor, 'MarkerEdgeColor', diffColor, 'LineWidth', 0.5);
s2.MarkerFaceAlpha = 0.65;
s2.MarkerEdgeAlpha = 0.65;

s0 = scatter(x_jitter_raw(zeroMask_raw), delta_peak_raw(zeroMask_raw), 35, 'filled', ...
    'MarkerFaceColor', [0.7 0.7 0.7], 'MarkerEdgeColor', [0.7 0.7 0.7], 'LineWidth', 0.5);
s0.MarkerFaceAlpha = 0.65;
s0.MarkerEdgeAlpha = 0.65;

plot([x_center-0.05, x_center+0.05], [mean_delta_raw, mean_delta_raw], 'k-', 'LineWidth', 1.2);

ylabel('Peak frequency (Hz)');
title('Accuracy: Easy - Difficult difference');
ylim([-4,4]);

xlim([0.85, 1.15]);
set(gca, 'XTick', []);
yl_raw = ylim;
text(0.87, yl_raw(2) - 0.08*(yl_raw(2)-yl_raw(1)), ...
    sprintf('Binomial p = %.3f', pBinom_raw), ...
    'FontSize',7, 'HorizontalAlignment','left', 'Color','black');
text(0.87, yl_raw(2) - 0.16*(yl_raw(2)-yl_raw(1)), ...
    sprintf('Dif > 0: \\color[rgb]{%.3f,%.3f,%.3f}%d\\color{black}/%d', ...
    easyColor(1), easyColor(2), easyColor(3), nPos_raw, numel(delta_peak_raw)), ...
    'Interpreter','tex', 'FontSize',7, 'HorizontalAlignment','left');
box off;
hold off;

outEasyDiffScatterPdf = fullfile(outDir,'Peak_frequency_easy_minus_difficult_e1.pdf');
outEasyDiffScatterPng = fullfile(outDir,'Peak_frequency_easy_minus_difficult_e1.png');
exportgraphics(fig_delta, outEasyDiffScatterPdf, 'ContentType','vector', 'BackgroundColor','none');
exportgraphics(fig_delta, outEasyDiffScatterPng, 'Resolution',600, 'BackgroundColor','white');

%% 10) Prepare for LMM
condNames = conditions;
subjNames = string(subjects(validRowAny))';

% Raw-peak table
T_raw = array2table(raw_plot, 'VariableNames', condNames);
T_raw.subject = subjNames;
T_raw = movevars(T_raw, 'subject', 'Before', 1);

% Long format for LMM: raw peak frequency
T_raw_long = stack(T_raw, condNames, 'NewDataVariableName','peak_raw', 'IndexVariableName','condition');
T_raw_long.subject = string(T_raw_long.subject);
T_raw_long.condition = string(T_raw_long.condition);
T_raw_long.sub_id = cellfun(@(s) str2double(regexp(s,'\d+','match','once')), cellstr(T_raw_long.subject));

cs_raw = string(T_raw_long.condition);
T_raw_long.hemi = cellstr(extractBetween(cs_raw,1,1));
T_raw_long.hand = cellstr(extractBetween(cs_raw,2,2));
T_raw_long = T_raw_long(:,{'subject','sub_id','condition','hemi','hand','peak_raw'});

ACC_mean = nan(numel(subjects), numel(conditions));
for i = 1:numel(subjects)
    Ti = allData{i,1};
    if isempty(Ti); continue; end
    for ci = 1:numel(conditions)
        x = Ti.respcorrect(strcmp(Ti.condition, conditions{ci}));
        if ~isempty(x); ACC_mean(i,ci) = mean(x,'omitnan'); end
    end
end

A = array2table(ACC_mean(validRowAny,:), 'VariableNames', condNames);
A.subject = string(subjects(validRowAny))';
A = movevars(A, 'subject', 'Before', 1);
A = stack(A, condNames, 'NewDataVariableName','ACC_mean', 'IndexVariableName','condition');
A.subject = string(A.subject);
A.condition = string(A.condition);

T_raw_long = innerjoin(T_raw_long, A, 'Keys',{'subject','condition'});
T_raw_long = T_raw_long(:, {'subject','sub_id','condition','hemi','hand','peak_raw','ACC_mean'});
T_raw_long = sortrows(T_raw_long, {'condition','sub_id'});

outLongFile_raw = fullfile(outDir, 'raw_peak_fre_acc_long_e1.xlsx');
if exist(outLongFile_raw,'file'); delete(outLongFile_raw); end
writetable(T_raw_long, outLongFile_raw, 'Sheet','raw_peak_long');

T_easy_diff = table(subj_easy_diff_raw, easy_plot_raw, diff_plot_raw, delta_peak_raw, 'VariableNames', {'subject','easy_peak_raw','difficult_peak_raw','easy_minus_difficult_raw'});
outEasyDiff = fullfile(outDir, 'easy_difficult_raw_peak_e1.xlsx');
if exist(outEasyDiff,'file'); delete(outEasyDiff); end
writetable(T_easy_diff, outEasyDiff, 'Sheet','easy_diff');
