clear; close all; clc;
set(groot, 'defaultTextInterpreter', 'none', 'defaultAxesTickLabelInterpreter', 'none', 'defaultLegendInterpreter', 'none');

% Paths
scriptDir = fileparts(mfilename('fullpath'));
dataDir = fullfile(scriptDir, '..', 'Experiment_2_data', 'beh_data');
resDir = fullfile(dataDir, 'results_e2');

% Load data
accS = load(fullfile(resDir, 'bimodal_peak_input_acc_e2.mat'), 'subject_names', 'raw_peak_plot', 'raw_peak_long', 'peak_freq_vals');
rtS = load(fullfile(resDir, 'bimodal_peak_input_rt_e2.mat'), 'raw_peak_long');

subs = string(accS.subject_names);
peakMat = accS.raw_peak_plot;
accTbl = accS.raw_peak_long;
rtTbl = rtS.raw_peak_long;
peakAxis = accS.peak_freq_vals;

% Settings
condOrder = {'same-sym', 'same-side-dif-sym', 'dif-sides'};
cutHz = 5.625;

clr = containers.Map();
clr('same_symbols_low') = [106,143,205] / 255;
clr('same_symbols') = [46,90,167] / 255;
clr('same_symbols_high') = [29,63,122] / 255;
clr('same_side_diff_symbols_low') = [176,217,252] / 255;
clr('same_side_diff_symbols') = [134,197,255] / 255;
clr('same_side_diff_symbols_high') = [95,169,230] / 255;
clr('different_sides_low') = [255,184,79] / 255;
clr('different_sides') = [255,166,43] / 255;
clr('different_sides_high') = [229,146,30] / 255;
boundClr = [0.35 0.35 0.35];

%% 1) Assign subgroup using different-sides peak
refPeak = peakMat(:,3);
subg = strings(size(refPeak));
subg(refPeak < cutHz) = "low";
subg(refPeak >= cutHz) = "high";

grpTbl = table(subs(:), peakMat(:,1), peakMat(:,2), peakMat(:,3), subg(:), ...
    'VariableNames', {'subject', 'peak_same_sym', 'peak_same_side_dif_sym', 'peak_dif_sides', 'subgroup'});
grpTbl.subject = string(grpTbl.subject);
grpTbl.subgroup = string(grpTbl.subgroup);
grpTbl = grpTbl(grpTbl.subgroup ~= "", :);

outAssignFile = fullfile(resDir, 'acc_peak_subgroup_assignment_e2.csv');
if exist(outAssignFile, 'file'); delete(outAssignFile); end
writetable(grpTbl, outAssignFile);

%% 2) Organize data
accTbl.subject = string(accTbl.subject);
accTbl.condition = string(accTbl.condition);
rtTbl.subject = string(rtTbl.subject);
rtTbl.condition = string(rtTbl.condition);

subMap = grpTbl(:, {'subject', 'subgroup'});
accTbl = innerjoin(accTbl, subMap, 'Keys', 'subject');
rtTbl = innerjoin(rtTbl, subMap, 'Keys', 'subject');

accTbl.condition = categorical(accTbl.condition, condOrder, 'Ordinal', true);
accTbl.subgroup = categorical(accTbl.subgroup, {'low', 'high'}, 'Ordinal', true);
rtTbl.condition = categorical(rtTbl.condition, condOrder, 'Ordinal', true);
rtTbl.subgroup = categorical(rtTbl.subgroup, {'low', 'high'}, 'Ordinal', true);

% Build merged long table for plotting and R mixed-effects model
mergeTbl = innerjoin( ...
    accTbl(:, {'subject', 'sub_id', 'condition', 'peak_raw', 'acc_mean', 'subgroup'}), ...
    rtTbl(:, {'subject', 'condition', 'RT_mean'}), ...
    'Keys', {'subject', 'condition'});
mergeTbl.acc_per_rt = mergeTbl.acc_mean ./ mergeTbl.RT_mean;
mergeTbl.condition = categorical(string(mergeTbl.condition), condOrder, 'Ordinal', true);
mergeTbl.subgroup = categorical(string(mergeTbl.subgroup), {'low', 'high'}, 'Ordinal', true);

% Create summary table for subgroup pattern plots
peakSum = groupsummary(mergeTbl, {'subgroup', 'condition'}, {'mean', 'std'}, 'peak_raw');
peakSum.sem_peak = peakSum.std_peak_raw ./ sqrt(peakSum.GroupCount);

accSum = groupsummary(mergeTbl, {'subgroup', 'condition'}, {'mean', 'std'}, 'acc_mean');
accSum.sem_acc = accSum.std_acc_mean ./ sqrt(accSum.GroupCount);

rtSum = groupsummary(mergeTbl, {'subgroup', 'condition'}, {'mean', 'std'}, 'RT_mean');
rtSum.sem_rt = rtSum.std_RT_mean ./ sqrt(rtSum.GroupCount);

sumTbl = innerjoin( ...
    peakSum(:, {'subgroup', 'condition', 'mean_peak_raw', 'sem_peak'}), ...
    accSum(:, {'subgroup', 'condition', 'mean_acc_mean', 'sem_acc'}), ...
    'Keys', {'subgroup', 'condition'});
sumTbl = innerjoin( ...
    sumTbl, ...
    rtSum(:, {'subgroup', 'condition', 'mean_RT_mean', 'sem_rt'}), ...
    'Keys', {'subgroup', 'condition'});

%% 3) Different-sides peak-frequency distribution
figDist = figure('Color', 'w', 'Position', [100, 100, 900, 230]);
set(figDist, 'defaultAxesFontSize', 10, 'PaperPositionMode', 'auto');

ax = axes(figDist);
hold(ax, 'on');

peakVals = peakMat(:,3);
peakVals = peakVals(~isnan(peakVals));
counts = arrayfun(@(x) sum(abs(peakVals - x) < 1e-6), peakAxis);
plotIdx = counts > 0;
xPlot = peakAxis(plotIdx);
yPlot = counts(plotIdx);

barColors = repmat(clr('different_sides_high'), numel(xPlot), 1);
barColors(xPlot < cutHz, :) = repmat(clr('different_sides_low'), sum(xPlot < cutHz), 1);

b = bar(ax, xPlot, yPlot, 0.62, 'FaceColor', 'flat', 'EdgeColor', 'none');
b.CData = barColors;

for i = 1:numel(xPlot)
    text(ax, xPlot(i), yPlot(i) + 0.10, sprintf('%d', yPlot(i)), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', 8, 'Color', [0.2 0.2 0.2]);
end

xline(ax, cutHz, '--', 'Group boundary', ...
    'Color', boundClr, 'LineWidth', 1.2, ...
    'LabelVerticalAlignment', 'middle', 'LabelHorizontalAlignment', 'left', 'FontSize', 10);

hLow = bar(ax, nan, nan, 'FaceColor', clr('different_sides_low'), 'EdgeColor', 'none');
hHigh = bar(ax, nan, nan, 'FaceColor', clr('different_sides_high'), 'EdgeColor', 'none');
legend(ax, [hLow hHigh], ...
    {sprintf('Low (n=%d)', sum(peakVals < cutHz)), sprintf('High (n=%d)', sum(peakVals >= cutHz))}, ...
    'Location', 'northeast', 'Box', 'off', 'FontSize', 10);

title(ax, 'Different-sides peak-frequency distribution', 'FontSize', 12, 'FontWeight', 'bold');
xlabel(ax, 'Peak frequency (Hz)', 'FontSize', 10);
ylabel(ax, 'Number of participants', 'FontSize', 10);
xticks(ax, peakAxis);
xticklabels(ax, compose('%.2f', peakAxis));
xlim(ax, [min(peakAxis) - 0.45, max(peakAxis) + 0.45]);
ylim(ax, [0 10]);
set(ax, 'FontSize', 10, 'LineWidth', 0.5, 'TickDir', 'out', 'Box', 'off', ...
    'XGrid', 'off', 'YGrid', 'off', 'Color', 'w', 'Layer', 'top');

exportgraphics(figDist, fullfile(resDir, 'different_sides_peak_distribution_e2.pdf'), 'ContentType', 'vector', 'BackgroundColor', 'none');
exportgraphics(figDist, fullfile(resDir, 'different_sides_peak_distribution_e2.png'), 'Resolution', 600, 'BackgroundColor', 'white');

%% 4) Peak frequency, accuracy, and RT by subgroup
figSub = figure('Color', 'w', 'Position', [100, 80, 430, 1050]);
set(figSub, 'defaultAxesFontSize', 10, 'PaperPositionMode', 'auto');

condBase = 1:3;
xOff = [-0.18, 0.18];
xTick = reshape([condBase + xOff(1); condBase + xOff(2)], 1, []);
xLab = {'high', 'low', 'high', 'low', 'high', 'low'};
condBaseName = {'same_symbols', 'same_side_diff_symbols', 'different_sides'};
subOrder = {'high', 'low'};
markMap = containers.Map({'high', 'low'}, {'v', 'o'});
edgeMap = containers.Map({'high', 'low'}, {[0 0 0], [0.35 0.35 0.35]});

jitW = 0.15;
ptSize = 40;
lineW = 1.8;
errW = 1.8;
meanSize = 65;

dat = mergeTbl;
dat.condition = string(dat.condition);
dat.subgroup = string(dat.subgroup);

sm = sumTbl;
sm.condition = string(sm.condition);
sm.subgroup = string(sm.subgroup);

panelTitle = {'Peak frequency by subgroup', 'Accuracy by subgroup', 'RT by subgroup'};
yNameList = {'peak_raw', 'acc_mean', 'RT_mean'};
meanNameList = {'mean_peak_raw', 'mean_acc_mean', 'mean_RT_mean'};
semNameList = {'sem_peak', 'sem_acc', 'sem_rt'};
yLabelList = {'Peak frequency (Hz)', 'Accuracy (%)', 'RT (ms)'};
yLimList = {[2, 10], [40, 100], [400, 800]};
yScaleList = [1, 100, 1000];

for p = 1:3
    ax = subplot(3, 1, p);
    hold(ax, 'on');

    yName = yNameList{p};
    meanName = meanNameList{p};
    semName = semNameList{p};
    ttl = panelTitle{p};
    ylab = yLabelList{p};
    yLim = yLimList{p};
    yScale = yScaleList(p);

    for g = 1:numel(subOrder)
        sg = subOrder{g};
        mk = markMap(sg);
        edgeClr = edgeMap(sg);
        sgRows = dat(dat.subgroup == sg, :);
        mLine = nan(1, numel(condOrder));

        for c = 1:numel(condOrder)
            row = sm.subgroup == sg & sm.condition == condOrder{c};
            mLine(c) = sm.(meanName)(row) * yScale;
        end

        plot(ax, condBase + xOff(g), mLine, '-', 'Color', edgeClr, 'LineWidth', lineW, 'HandleVisibility', 'off');

        for c = 1:numel(condOrder)
            cond = condOrder{c};
            fillClr = clr(sprintf('%s_%s', condBaseName{c}, sg));
            x0 = condBase(c) + xOff(g);
            y = sgRows.(yName)(sgRows.condition == cond) * yScale;

            rng(100 + 10 * g + c);
            x = x0 + (rand(size(y)) - 0.5) * jitW;

            sc = scatter(ax, x, y, ptSize, ...
                'Marker', mk, 'MarkerFaceColor', fillClr, 'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');
            sc.MarkerFaceAlpha = 0.35;
            sc.MarkerEdgeAlpha = 0.35;

            row = sm.subgroup == sg & sm.condition == cond;
            m = sm.(meanName)(row) * yScale;
            se = sm.(semName)(row) * yScale;

            eb = errorbar(ax, x0, m, se, ...
                'Color', edgeClr, 'LineStyle', 'none', 'LineWidth', errW, 'HandleVisibility', 'off');
            eb.CapSize = 0;

            scatter(ax, x0, m, meanSize, ...
                'Marker', mk, 'MarkerFaceColor', fillClr, 'MarkerEdgeColor', edgeClr, ...
                'LineWidth', 1.8, 'HandleVisibility', 'off');
        end
    end

    xlim(ax, [0.5, 3.5]);
    ylim(ax, yLim);
    set(ax, 'XTick', xTick, 'XTickLabel', xLab, 'LineWidth', 0.5, 'FontSize', 10);
    ylabel(ax, ylab, 'FontSize', 10);
    title(ax, ttl, 'FontSize', 12, 'FontWeight', 'bold');
    box(ax, 'off');
    ax.TickDir = 'out';

    yText = ax.YLim(1) - 0.10 * range(ax.YLim);
    for c = 1:numel(condOrder)
        text(ax, condBase(c), yText, condOrder{c}, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
            'FontSize', 10, 'Color', [0.2 0.2 0.2], 'Clipping', 'off');
    end
end

exportgraphics(figSub, fullfile(resDir, 'peak_acc_rt_subgroups_e2.pdf'), 'ContentType', 'vector', 'BackgroundColor', 'none');
exportgraphics(figSub, fullfile(resDir, 'peak_acc_rt_subgroups_e2.png'), 'Resolution', 600, 'BackgroundColor', 'white');

%% 5) Export merged long table for stats
mergeTbl.subject = string(mergeTbl.subject);
mergeTbl.condition = string(mergeTbl.condition);
mergeTbl.subgroup = string(mergeTbl.subgroup);

outMergeFile = fullfile(resDir, 'merged_peak_acc_rt_long_e2.csv');
if exist(outMergeFile, 'file'); delete(outMergeFile); end
writetable(mergeTbl, outMergeFile);
