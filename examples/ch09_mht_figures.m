function figures = ch09_mht_figures(lab, outputDir)
%CH09_MHT_FIGURES Draw the exact tree, a paired ride and the Monte Carlo results.
%   ch09_mht_figures(LAB, "figures") writes three PNGs, the tree as a
%   separate vector PDF and a three-page PDF. LAB comes from ch09_mht.

arguments
    lab (1, 1) struct
    outputDir (1, 1) string = ""
end

s.ink = [0.12, 0.19, 0.25];
s.blue = [0.10, 0.34, 0.61];
s.rust = [0.65, 0.24, 0.12];
s.gray = [0.56, 0.60, 0.63];
s.font = 'Times New Roman';
figures = [treeFigure(lab.hand, s), rideFigure(lab, s), resultsFigure(lab, s)];
if strlength(outputDir) == 0
    return
end
if ~isfolder(outputDir)
    mkdir(outputDir);
end
names = ["ch09-hypothesis-tree", "ch09-crossing", "ch09-identities"];
book = fullfile(outputDir, "ch09-mht.pdf");
for j = 1:numel(figures)
    fig = figures(j);
    % Include the page margins when MATLAB crops the exported graphics.
    frame = annotation(fig, 'rectangle', [0.002, 0.005, 0.996, 0.990], ...
        'Color', 'white', 'FaceColor', 'none', 'LineWidth', 0.1);
    removeFrame = onCleanup(@() delete(frame));
    exportgraphics(fig, fullfile(outputDir, names(j) + ".png"), ...
        'Resolution', 360, 'BackgroundColor', 'white');
    exportgraphics(fig, book, 'ContentType', 'vector', ...
        'BackgroundColor', 'white', 'Append', j > 1);
    if j == 1
        exportgraphics(fig, fullfile(outputDir, names(j) + ".pdf"), ...
            'ContentType', 'vector', 'BackgroundColor', 'white');
    end
    clear removeFrame
end
end

function fig = treeFigure(h, s)
fig = makeFigure('Two-scan association tree', 3.42);
ax = axes(fig, 'Position', [0, 0, 1, 1], 'XLim', [0, 1], 'YLim', [0, 1]);
hold(ax, 'on');
axis(ax, 'off');
x = [0.130, 0.462, 0.837];
y1 = [0.705, 0.305];
y2 = [0.815, 0.615; 0.405, 0.205];
headings = {'Prior', 'Scan 1', 'Scan 2'};
for j = 1:3
    text(ax, x(j), 0.956, headings{j}, 'HorizontalAlignment', 'center', ...
        'FontName', s.font, 'FontSize', 13, 'FontWeight', 'bold', 'Color', s.ink);
end
labels = {'A left, B right', 'A right, B left'};
w1 = zeros(2, 1);
w1(h.full.assignment{1}(:, 1)) = h.full.weight{1};
w2 = accumarray(h.path, h.full.weight{2}, [2, 2]);
for a = 1:2
    edge(ax, x(1) + 0.100, 0.505, x(2) - 0.122, y1(a), s);
    for b = 1:2
        edge(ax, x(2) + 0.122, y1(a), x(3) - 0.132, y2(a, b), s);
        node(ax, x(3), y2(a, b), 0.264, labels{b}, ...
            sprintf('%.2f%%', 100 * w2(a, b)), w2(a, b) == max(w2(:)), s);
    end
    node(ax, x(2), y1(a), 0.244, labels{a}, ...
        sprintf('%.2f%%', 100 * w1(a)), w1(a) == max(w1), s);
end
node(ax, x(1), 0.505, 0.200, 'Two cyclists', '100%', false, s);
text(ax, 0.5, 0.052, 'Shaded boxes mark the most probable history at each scan.', ...
    'HorizontalAlignment', 'center', 'FontName', s.font, 'FontSize', 10, 'Color', s.ink);
end

function edge(ax, x0, y0, x1, y1, s)
plot(ax, [x0, x1], [y0, y1], '-', 'Color', s.gray, 'LineWidth', 1.05);
end

function node(ax, x, y, width, label, percentage, highlight, s)
fill = [1, 1, 1];
outline = s.gray;
if highlight
    fill = [0.89, 0.94, 0.98];
    outline = s.blue;
end
rectangle(ax, 'Position', [x - width / 2, y - 0.074, width, 0.148], ...
    'Curvature', 0.13, 'FaceColor', fill, 'EdgeColor', outline, 'LineWidth', 1.1);
text(ax, x, y + 0.028, label, 'HorizontalAlignment', 'center', ...
    'FontName', s.font, 'FontSize', 11.5, 'Color', s.ink);
text(ax, x, y - 0.032, percentage, 'HorizontalAlignment', 'center', ...
    'FontName', s.font, 'FontSize', 11.5, 'FontWeight', 'bold', 'Color', s.ink);
end

function fig = rideFigure(lab, s)
fig = makeFigure('The first paired ride', 3.38);
tiles = tiledlayout(fig, 1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
l = panel(tiles, '(a) Unlabelled reports', 'x position (m)', 'y position (m)', s);
r = panel(tiles, '(b) Cyclist A', 'Time (s)', 'x position (m)', s);
Z = [lab.first.reports{:}];
plot(l, Z(1, :), Z(2, :), 'o', 'MarkerSize', 3.9, ...
    'Color', s.gray, 'DisplayName', 'Reports');
truth = lab.first.truth;
plot(l, squeeze(truth(1, 1, :)), squeeze(truth(2, 1, :)), '-', ...
    'Color', s.ink, 'LineWidth', 1.4, 'DisplayName', 'Truth A');
plot(l, squeeze(truth(1, 2, :)), squeeze(truth(2, 2, :)), '--', ...
    'Color', s.ink, 'LineWidth', 1.4, 'DisplayName', 'Truth B');
axis(l, 'equal');
xlim(l, lab.config.clutterBox(1, :) + [-0.5, 0.5]);
ylim(l, lab.config.clutterBox(2, :) + [-0.5, 0.5]);
t = lab.time;
plot(r, t, squeeze(truth(1, 1, :)), ':', 'Color', s.ink, ...
    'LineWidth', 1.7, 'DisplayName', 'Truth A');
drawPair(r, t, [squeeze(lab.first.outputs{1}.estimate(1, 1, :)), ...
    squeeze(lab.first.outputs{2}.estimate(1, 1, :))], s);
xline(r, lab.config.crossingTime, ':', 'Color', s.gray, 'HandleVisibility', 'off');
xlim(r, [t(1) - 0.2, t(end) + 0.2]);
panelLegend(l, s);
panelLegend(r, s);
end

function fig = resultsFigure(lab, s)
fig = makeFigure('Track identity and retained histories', 3.12);
tiles = tiledlayout(fig, 1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
l = panel(tiles, '(a) Identity over time', 'Time (s)', 'Rides with reversed labels (%)', s);
r = panel(tiles, '(b) Search size', 'Time (s)', 'Mean retained histories', s);
drawPair(l, lab.time, 100 * lab.reversedRate, s);
drawPair(r, lab.time, lab.meanKept, s);
for ax = [l, r]
    xline(ax, lab.config.crossingTime, ':', 'Color', s.gray, 'HandleVisibility', 'off');
    xlim(ax, [min(lab.time) - 0.3, max(lab.time) + 0.3]);
end
ylim(l, [0, max(2, ceil(110 * max(lab.reversedRate, [], 'all', 'omitnan')))]);
ylim(r, [0, max(2, ceil(1.1 * max(lab.meanKept, [], 'all')))]);
key = panelLegend(r, s);
key.Layout.Tile = 'south';
end

function drawPair(ax, time, values, s)
plot(ax, time, values(:, 1), '--o', 'Color', s.rust, 'MarkerSize', 4.8, ...
    'LineWidth', 1.2, 'MarkerFaceColor', 'white', 'DisplayName', 'GNN');
plot(ax, time, values(:, 2), '-d', 'Color', s.blue, 'MarkerSize', 3.6, ...
    'LineWidth', 1.2, 'MarkerFaceColor', 'white', 'DisplayName', 'MHT');
end

function fig = makeFigure(name, height)
fig = figure('Name', name, 'NumberTitle', 'off', 'Color', 'white', ...
    'Units', 'inches', 'Position', [1, 1, 7.16, height]);
end

function ax = panel(layout, name, horizontal, vertical, s)
ax = nexttile(layout);
hold(ax, 'on');
set(ax, 'Box', 'on', 'TickDir', 'out', 'FontName', s.font, 'FontSize', 10.2, ...
    'XColor', s.ink, 'YColor', s.ink, 'XGrid', 'on', 'YGrid', 'on', ...
    'GridAlpha', 0.12);
xlabel(ax, horizontal);
ylabel(ax, vertical);
title(ax, name, 'Color', s.ink);
end

function key = panelLegend(ax, s)
key = legend(ax, 'show', 'Location', 'best', 'Orientation', 'horizontal', ...
    'Box', 'off', 'FontName', s.font, 'FontSize', 8.5);
key.ItemTokenSize = [12, 7];
end
