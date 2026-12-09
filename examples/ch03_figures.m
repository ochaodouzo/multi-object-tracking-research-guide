function figures = ch03_figures(study, outputDir)
%CH03_FIGURES Draw the three Chapter 3 figures from ch03_association.
%   The density curves show the one-scan distributions before the next
%   prediction. The two multi-scan panels show the mean absolute gap.

style.ink = [0.14, 0.20, 0.25];
style.blue = [0.13, 0.34, 0.55];
style.red = [0.70, 0.22, 0.18];
style.green = [0.04, 0.43, 0.35];
style.grid = [0.86, 0.89, 0.91];
style.font = 'Times New Roman';
style.size = 9.5;

figures = gobjects(1, 3);
figures(1) = plotEvents(study.update.pLeft(1), style);
figures(2) = plotUpdate(study.update, style);
figures(3) = plotGaps(study, style);
if strlength(outputDir) > 0
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    names = ["ch03-events.pdf", "ch03-update.pdf", "ch03-separation.pdf"];
    for k = 1:numel(figures)
        exportVector(figures(k), fullfile(outputDir, names(k)));
    end
end
end

function fig = plotEvents(pLeft, style)
% These are categorical links. The vertical order is not a spatial axis.
[fig, layout] = makePanels('Two joint assignments', 1.75);
probability = [pLeft, 1 - pLeft];
panel = {'(a) A takes the left report', '(b) A takes the right report'};
levels = [0.62, 0.28];
labels = {'Track A', 'Track B'};
reports = {'Left  (−1 m)', 'Right  (+1 m)'};
colors = [style.blue; style.red];
lineStyle = {'-', '--'};
markers = {'o', 'd'};
for k = 1:2
    ax = nexttile(layout);
    hold(ax, 'on');
    axis(ax, [0, 1, 0, 1]);
    axis(ax, 'off');
    label = @(x, y, str, align) text(ax, x, y, str, 'HorizontalAlignment', align, ...
        'FontName', style.font, 'FontSize', style.size, 'Color', style.ink, ...
        'Interpreter', 'none');
    label(0.5, 0.91, panel{k}, 'center');
    ends = levels;
    if k == 2
        ends = fliplr(levels);
    end
    for i = 1:2
        plot(ax, [0.26, 0.69], [levels(i), ends(i)], lineStyle{i}, ...
            'LineWidth', 1.35, 'Color', colors(i, :));
    end
    % Draw the endpoints last so that the sloping lines stay behind them.
    for i = 1:2
        plot(ax, 0.26, levels(i), markers{i}, 'MarkerSize', 6, ...
            'LineWidth', 1.15, 'MarkerFaceColor', 'white', 'Color', colors(i, :));
        plot(ax, 0.69, levels(i), 's', 'MarkerSize', 5.4, ...
            'LineWidth', 1, 'MarkerFaceColor', 'white', 'Color', style.ink);
        label(0.22, levels(i), labels{i}, 'right');
        label(0.73, levels(i), reports{i}, 'left');
    end
    label(0.5, 0.055, sprintf('Event probability = %.2f', probability(k)), 'center');
end
end

function fig = plotUpdate(update, style)
[fig, layout] = makePanels('One scan, two update rules', 2.98);
x = linspace(-4, 4, 801);
V = update.varA_m2(1);
density = @(mu) exp(-0.5 * (x - mu).^2 / V) / sqrt(2 * pi * V);
left = density(update.meanA_m(1));
right = density(update.meanB_m(1));
p = update.pLeft(2);
mixture = p * left + (1 - p) * right;
ax = nexttile(layout);
hold(ax, 'on');
plot(ax, x, left, '--', 'LineWidth', 1.35, 'Color', style.blue, ...
    'DisplayName', 'A takes left');
plot(ax, x, right, '-', 'LineWidth', 1.35, 'Color', style.red, ...
    'DisplayName', 'A takes right');
formatDensity(ax, style, '(a) Position of A given each assignment');

ax = nexttile(layout);
hold(ax, 'on');
plot(ax, x, left, '--', 'LineWidth', 1.35, 'Color', style.blue, ...
    'DisplayName', 'GNN');
plot(ax, x, mixture, '-', 'LineWidth', 1.45, 'Color', style.green, ...
    'DisplayName', 'JPDA mixture');
for i = 1:2
    mu = update.meanA_m(i);
    if i == 1
        peak = max(left);
        color = style.blue;
    else
        peak = interp1(x, mixture, mu);
        color = style.green;
    end
    plot(ax, [mu, mu], [0, peak], ':', 'LineWidth', 1.05, 'Color', color, ...
        'HandleVisibility', 'off');
    plot(ax, mu, peak, 'o', 'Color', color, 'MarkerFaceColor', 'white', ...
        'MarkerSize', 4.5, 'LineWidth', 1, 'HandleVisibility', 'off');
end
formatDensity(ax, style, '(b) Hard and soft updates for A');
end

function formatDensity(ax, style, heading)
formatAxes(ax, style);
xlim(ax, [-4, 4]);
xticks(ax, -4:2:4);
ylim(ax, [0, 0.5]);
yticks(ax, 0:0.1:0.5);
xlabel(ax, 'Horizontal position (m)');
ylabel(ax, 'Probability density (1/m)');
title(ax, heading, 'Color', style.ink);
addKey(ax, style);
end

function fig = plotGaps(study, style)
[fig, layout] = makePanels('Track separation across repeated trials', 2.92);
data = {study.crossing, study.parallel};
headings = {'(a) Crossing paths', '(b) Parallel paths, 1 m apart'};
for k = 1:2
    t = data{k};
    ax = nexttile(layout);
    hold(ax, 'on');
    plot(ax, t.time_s, t.trueGap_m, '-', 'Color', style.ink, ...
        'LineWidth', 1.1, 'DisplayName', 'True gap');
    plot(ax, t.time_s, t.gnnGap_m, '--o', 'Color', style.blue, ...
        'LineWidth', 1.1, 'MarkerIndices', 1:3:height(t), 'MarkerSize', 4.1, ...
        'MarkerFaceColor', 'white', 'DisplayName', 'GNN');
    plot(ax, t.time_s, t.jpdaGap_m, '-d', 'Color', style.red, ...
        'LineWidth', 1.05, 'MarkerIndices', 2:3:height(t), 'MarkerSize', 4.2, ...
        'MarkerFaceColor', 'white', 'DisplayName', 'JPDA');
    formatAxes(ax, style);
    xlim(ax, [0, 33]);
    xticks(ax, 0:4:32);
    if k == 1
        upper = max(16, 4 * ceil(max([t.gnnGap_m; t.jpdaGap_m]) / 4));
        ylim(ax, [0, upper * 1.0625]);
        yticks(ax, linspace(0, upper, 5));
    else
        upper = max(3, 3 * ceil(max([t.gnnGap_m; t.jpdaGap_m]) / 2.8));
        ylim(ax, [-0.04 * upper, upper]);
        yticks(ax, linspace(0, upper, 7));
    end
    xlabel(ax, 'Time (s)');
    ylabel(ax, 'Mean horizontal gap (m)');
    title(ax, headings{k}, 'Color', style.ink);
    if k == 1
        key = addKey(ax, style);
        key.Layout.Tile = 'south';
    end
end
end

function [fig, layout] = makePanels(name, heightInches)
pageSize = [7.16, heightInches];
fig = figure('Name', name, 'NumberTitle', 'off', 'Color', 'white', ...
    'Units', 'inches', 'Position', [1, 1, pageSize], 'PaperUnits', 'inches', ...
    'PaperSize', pageSize, 'PaperPosition', [0, 0, pageSize], 'PaperPositionMode', 'manual');
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
end

function formatAxes(ax, style)
set(ax, 'FontName', style.font, 'FontSize', style.size, 'Box', 'on', ...
    'Color', 'white', 'LineWidth', 0.65, 'TickDir', 'in', 'TickLength', [0.014, 0.014], ...
    'XColor', style.ink, 'YColor', style.ink, 'GridColor', style.grid, 'GridAlpha', 1, ...
    'LabelFontSizeMultiplier', 1, 'TitleFontSizeMultiplier', 1, 'TitleFontWeight', 'normal');
grid(ax, 'on');
end

function key = addKey(ax, style)
key = legend(ax, 'Location', 'southoutside', 'Orientation', 'horizontal', ...
    'Box', 'off', 'FontName', style.font, 'FontSize', style.size, ...
    'Interpreter', 'none', 'TextColor', style.ink);
key.ItemTokenSize = [21, 8];
end

function exportVector(fig, pdfFile)
% Keep margins when MATLAB crops the vector export.
frame = annotation(fig, 'rectangle', [0.002, 0.005, 0.996, 0.990], ...
    'Color', 'white', 'FaceColor', 'none', 'LineWidth', 0.1);
removeFrame = onCleanup(@() delete(frame));
exportgraphics(fig, pdfFile, 'ContentType', 'vector', 'BackgroundColor', 'white');
end
