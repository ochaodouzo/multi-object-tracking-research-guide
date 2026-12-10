function figures = ch10_jpdaf_figures(lab, outputDir)
%CH10_JPDAF_FIGURES Draw event probabilities, crossing results and parallel tracks.
%   Use lab = ch10_jpdaf() to generate the figure data. Supply an output
%   directory to export the three PNGs and a vector PDF for the chapter.

arguments
    lab (1, 1) struct
    outputDir (1, 1) string = ""
end
s.ink = [0.12, 0.19, 0.25];
s.blue = [0.08, 0.35, 0.61];
s.rust = [0.65, 0.24, 0.12];
s.purple = [0.40, 0.31, 0.55];
s.font = 'Times New Roman';
figures = [eventsFigure(lab.hand, s), crossingFigure(lab.crossing, s), ...
    parallelFigure(lab.parallel, s)];
if strlength(outputDir) == 0
    return
end
if ~isfolder(outputDir)
    mkdir(outputDir);
end
names = ["ch10-event-marginals", "ch10-crossing", "ch10-parallel"];
book = fullfile(outputDir, "ch10-jpdaf.pdf");
for j = 1:3
    fig = figures(j);
    frame = annotation(fig, 'rectangle', [0.002, 0.005, 0.996, 0.990], ...
        'Color', 'white', 'FaceColor', 'none', 'LineWidth', 0.1);
    removeFrame = onCleanup(@() delete(frame));
    exportgraphics(fig, fullfile(outputDir, names(j) + ".png"), 'Resolution', 360, ...
        'BackgroundColor', 'white');
    exportgraphics(fig, book, 'ContentType', 'vector', 'BackgroundColor', 'white', ...
        'Append', j > 1);
    clear removeFrame
end
end

function fig = eventsFigure(hand, s)
[fig, tiles] = sheet('From joint events to marginal probabilities', 3.15);
left = panel(tiles, '(a) Joint events', 'Report assigned to B', 'Report assigned to A', s);
right = panel(tiles, '(b) Marginal probabilities', 'Report (0 = miss)', 'Origin', s);
events = NaN(3, 3);
pairs = hand.info.pairs;
for k = 1:size(pairs, 1)
    events(1 + pairs(k, 1), 1 + pairs(k, 2)) = hand.info.eventProbability(k);
end
marginals = [hand.info.beta; NaN, hand.info.clutterProbability];
drawMatrix(left, events, {'0', '1', '2'}, 'excluded', s);
drawMatrix(right, marginals, {'A', 'B', 'Clutter'}, 'n/a', s);
end

function drawMatrix(ax, values, rowLabels, missing, s)
for row = 1:3
    for col = 1:3
        value = values(row, col);
        ink = s.ink;
        if isnan(value)
            fill = [0.95, 0.95, 0.95];
            label = missing;
        else
            fraction = value / (20/28);
            fill = (1 - fraction) * [0.96, 0.98, 0.99] + fraction * s.blue;
            label = sprintf('%d/28', round(28 * value));
            if fraction > 0.6
                ink = [1, 1, 1];
            end
        end
        rectangle(ax, 'Position', [col-0.5, row-0.5, 1, 1], ...
            'FaceColor', fill, 'EdgeColor', 'white', 'LineWidth', 1.2);
        text(ax, col, row, label, 'HorizontalAlignment', 'center', ...
            'FontName', s.font, 'FontSize', 10.4, 'Color', ink);
    end
end
axis(ax, 'equal');
set(ax, 'XLim', [0.5, 3.5], 'YLim', [0.5, 3.5], 'YDir', 'reverse', ...
    'XTick', 1:3, 'XTickLabel', {'0','1','2'}, 'YTick', 1:3, ...
    'YTickLabel', rowLabels, 'XGrid', 'off', 'YGrid', 'off', 'TickLength', [0, 0]);
end

function fig = crossingFigure(study, s)
[fig, tiles] = sheet('Identity and separation at a crossing', 3.18);
left = panel(tiles, '(a) Identity through the crossing', 'Time (s)', 'Reversed labels (%)', s);
right = panel(tiles, '(b) Distance between tracks', 'Time (s)', 'Mean separation (m)', s);
t = study.time;
colors = [s.rust; s.purple; s.blue];
styles = {'--s', '-.^', '-o'};
for j = 1:3
    curve(left, t, 100 * study.reversedRate(:, j), styles{j}, colors(j, :), study.summary.method(j));
    curve(right, t, study.meanGap(:, j), styles{j}, colors(j, :), study.summary.method(j));
end
plot(right, t, study.trueGap, ':', 'Color', s.ink, 'LineWidth', 1.7, 'DisplayName', 'True separation');
for ax = [left, right]
    xlim(ax, [0.7, t(end) + 0.3]);
end
ylim(left, [0, max(3, ceil(112 * max(study.reversedRate, [], 'all', 'omitnan')))]);
sharedLegend(right, s);
end

function fig = parallelFigure(data, s)
[fig, tiles] = sheet('Two cyclists in separate lanes', 3.10);
left = panel(tiles, '(a) Distance between estimates', 'Scan', 'Separation (m)', s);
right = panel(tiles, '(b) Weight on the left report', 'Scan', 'Probability for cyclist A', s);
colors = [s.blue; s.rust];
styles = {'-o', '--d'};
for j = 1:numel(data)
    p = data(j);
    name = sprintf('JPDAF, \\sigma = %.1f m', p.sigma);
    curve(left, p.time, p.jpdaGap, styles{j}, colors(j, :), name);
    curve(right, p.time, p.probabilityLeft, styles{j}, colors(j, :), name);
end
plot(left, data(1).time, data(1).gnnGap, ':', 'Color', s.ink, ...
    'LineWidth', 1.7, 'DisplayName', 'Truth and GNN');
ylim(left, [0.45, 2.10]);
ylim(right, [0.48, 1.04]);
sharedLegend(left, s);
end

function curve(ax, x, y, style, color, name)
plot(ax, x, y, style, 'Color', color, 'LineWidth', 1.25, ...
    'MarkerIndices', 1:max(1, floor(numel(x)/10)):numel(x), 'MarkerSize', 4, ...
    'MarkerFaceColor', 'white', 'DisplayName', name);
end

function [fig, layout] = sheet(name, height)
fig = figure('Name', name, 'NumberTitle', 'off', 'Color', 'white', ...
    'Units', 'inches', 'Position', [1, 1, 7.16, height]);
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
end

function ax = panel(tiles, heading, horizontal, vertical, s)
ax = nexttile(tiles);
hold(ax, 'on');
set(ax, 'Box', 'on', 'TickDir', 'out', 'FontName', s.font, 'FontSize', 10.1, ...
    'XColor', s.ink, 'YColor', s.ink, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12);
xlabel(ax, horizontal);
ylabel(ax, vertical);
title(ax, heading, 'Color', s.ink);
end

function sharedLegend(ax, s)
key = legend(ax, 'show', 'Orientation', 'horizontal', 'Box', 'off', ...
    'FontName', s.font, 'FontSize', 9);
key.ItemTokenSize = [21, 8];
key.Layout.Tile = 'south';
end
