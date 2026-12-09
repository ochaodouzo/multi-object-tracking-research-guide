function figures = ch08_pdaf_figures(lab, outputDir)
%CH08_PDAF_FIGURES Draw the association example and three paired comparisons.
%   Use ch08_pdaf to generate the experiment data and select the export folder.

s.ink = [0.14, 0.20, 0.25];
s.blue = [0.10, 0.34, 0.61];
s.red = [0.73, 0.20, 0.15];
s.grid = [0.86, 0.89, 0.91];
s.font = 'Times New Roman';
s.size = 9.5;
figures = gobjects(1, 4);
figures(1) = plotHand(lab.hand, s);
figures(2) = plotSweep(lab, true, s);
figures(3) = plotSweep(lab, false, s);
figures(4) = plotSpread(lab, s);
if strlength(outputDir) > 0
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    names = ["ch08-association", "ch08-clutter", "ch08-detection", "ch08-spread"];
    pdf = fullfile(outputDir, 'ch08-pdaf.pdf');
    for k = 1:numel(figures)
        exportPage(figures(k), fullfile(outputDir, names(k) + ".png"), pdf, k > 1);
    end
end
end

function fig = plotHand(hand, s)
[fig, layout] = panels('One gate and four position reports', 3.18);
left = panel(layout, s, '(a) Validation gate', 'x position (m)', 'y position (m)');
right = panel(layout, s, '(b) Weight on each event', 'Association event', 'Weight (%)');
d = hand.info;
t = linspace(0, 2 * pi, 401);
ellipse = d.predictedState(1:2) + sqrt(d.gamma) * chol(d.S, 'lower') * [cos(t); sin(t)];
plot(left, ellipse(1, :), ellipse(2, :), '-', 'Color', s.blue, 'LineWidth', 1.1);
plot(left, 0, 0, '+', 'Color', s.ink, 'MarkerSize', 8, 'LineWidth', 1.4);
Z = hand.reports;
plot(left, Z(1, d.inGate), Z(2, d.inGate), 'o', 'Color', s.blue, ...
    'MarkerFaceColor', 'white', 'MarkerSize', 5.5, 'LineWidth', 1.15);
plot(left, Z(1, ~d.inGate), Z(2, ~d.inGate), 'x', 'Color', s.red, ...
    'MarkerSize', 6.5, 'LineWidth', 1.4);
text(left, Z(1, :) + [0, 0.2, 0, 0.4], Z(2, :) + [0.75, 0.75, -0.75, 0.65], ...
    {'A', 'B', 'C', 'D'}, 'HorizontalAlignment', 'center', ...
    'FontName', s.font, 'FontSize', s.size, 'Color', s.ink);
axis(left, 'equal');
xlim(left, [-7.6, 7.6]);
ylim(left, [-5.7, 5.7]);
xticks(left, -6:2:6);
yticks(left, -4:2:4);
[~, index] = min(d.d2);
hard = zeros(1, numel(d.beta) + 1);
hard(index + 1) = 1;
weights = [hard; d.beta0, d.beta].';
bars = bar(right, 1:5, 100 * weights, 'grouped');
set(bars(1), 'FaceColor', [0.96, 0.78, 0.73], 'EdgeColor', s.red, ...
    'LineWidth', 0.75, 'DisplayName', 'Nearest neighbor');
set(bars(2), 'FaceColor', s.blue, 'EdgeColor', s.blue, 'DisplayName', 'PDA');
xticks(right, 1:5);
xticklabels(right, {'None', 'A', 'B', 'C', 'D'});
ylim(right, [0, 105]);
yticks(right, 0:20:100);
sharedKey(right, bars, s);
end

function fig = plotSweep(lab, changeClutter, s)
c = lab.config;
if changeClutter
    ids = find(c.cases(:, 1) == c.PD);
    [x, order] = sort(100 * c.cases(ids, 2));
    label = 'Mean clutter count per 100 m^{2}';
    caption = 'Clutter intensity';
else
    ids = find(c.cases(:, 2) == c.lambda);
    [x, order] = sort(100 * c.cases(ids, 1));
    label = 'Detection probability (%)';
    caption = 'Missed detections';
end
rmse = zeros(numel(ids), 3);
lost = zeros(numel(ids), 3);
for k = 1:numel(ids)
    row = lab.results(ids(order(k))).summary;
    rmse(k, :) = row.positionRMSE_m(1:3).';
    lost(k, :) = 100 * row.lossRate(1:3).';
end
[fig, layout] = panels(caption, 3.1);
left = panel(layout, s, '(a) Position error', label, 'Position RMSE (m)');
right = panel(layout, s, '(b) Track loss', label, 'Rides with loss (%)');
names = ["Known source", "NNKF", "PDAF"];
keys = drawCurves(left, x, rmse, names, s);
drawCurves(right, x, lost, names, s);
pad = 0.06 * (max(x) - min(x));
for ax = [left, right]
    xlim(ax, [min(x) - pad, max(x) + pad]);
    xticks(ax, x);
end
ylim(left, [0, max(2, ceil(max(rmse, [], 'all') * 1.07))]);
ylim(right, [-2, max(10, 10 * ceil(1.03 * max(lost, [], 'all') / 10))]);
sharedKey(left, keys, s);
end

function fig = plotSpread(lab, s)
[fig, layout] = panels('Effect of the innovation spread', 3.1);
left = panel(layout, s, '(a) Position error', 'Scan', 'Position RMSE (m)');
right = panel(layout, s, '(b) Covariance check', 'Scan', 'Mean NEES');
data = lab.results(lab.config.baseline);
x = (1:lab.config.scans).';
names = ["Known source", "Without spread", "PDAF"];
keys = drawCurves(left, x, data.rmseByScan_m(:, [1, 4, 3]), names, s);
set(right, 'YScale', 'log', 'YMinorGrid', 'off');
yline(right, 4, ':', 'LineWidth', 1, 'Color', s.ink);
drawCurves(right, x, data.neesByScan(:, [1, 4, 3]), names, s);
for ax = [left, right]
    xticks(ax, [1, 5:5:lab.config.scans]);
    xlim(ax, [0.5, lab.config.scans + 0.5]);
end
ylim(left, [0, max(2, ceil(1.06 * max(data.rmseByScan_m(:, [1, 4, 3]), [], 'all')))]);
ys = data.neesByScan(:, [1, 4, 3]);
ylim(right, [min(2, 0.85 * min(ys, [], 'all')), max(10, 1.2 * max(ys, [], 'all'))]);
yticks(right, [1, 2, 4, 10, 20, 40, 100, 200, 400, 1000, 2000]);
sharedKey(left, keys, s);
end

function keys = drawCurves(ax, x, y, names, s)
colors = [s.ink; s.red; s.blue];
styles = {':s', '--d', '-o'};
keys = gobjects(1, 3);
markers = 1:max(1, floor(numel(x) / 8)):numel(x);
for j = 1:3
    keys(j) = plot(ax, x, y(:, j), styles{j}, 'Color', colors(j, :), ...
        'LineWidth', 1.25, 'MarkerSize', 4.4, 'MarkerIndices', markers, ...
        'MarkerFaceColor', 'white', 'DisplayName', names(j));
end
end

function [fig, layout] = panels(name, height)
page = [7.16, height];
fig = figure('Name', name, 'NumberTitle', 'off', 'Color', 'white', ...
    'Units', 'inches', 'Position', [1, 1, page], 'PaperUnits', 'inches', ...
    'PaperSize', page, 'PaperPosition', [0, 0, page], 'PaperPositionMode', 'manual');
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
end

function ax = panel(layout, s, heading, horizontal, vertical)
ax = nexttile(layout);
hold(ax, 'on');
set(ax, 'FontName', s.font, 'FontSize', s.size, 'Color', 'white', 'Box', 'on', ...
    'LineWidth', 0.65, 'TickDir', 'in', 'TickLength', [0.014, 0.014], ...
    'XColor', s.ink, 'YColor', s.ink, 'GridColor', s.grid, 'GridAlpha', 1, ...
    'LabelFontSizeMultiplier', 1, 'TitleFontSizeMultiplier', 1, 'TitleFontWeight', 'normal');
grid(ax, 'on');
xlabel(ax, horizontal);
ylabel(ax, vertical);
title(ax, heading, 'Color', s.ink);
end

function sharedKey(ax, lines, s)
key = legend(ax, lines, 'Orientation', 'horizontal', 'Box', 'off', ...
    'FontName', s.font, 'FontSize', s.size, 'TextColor', s.ink);
key.ItemTokenSize = [22, 8];
key.Layout.Tile = 'south';
end

function exportPage(fig, png, pdf, append)
frame = annotation(fig, 'rectangle', [0.002, 0.005, 0.996, 0.990], ...
    'Color', 'white', 'FaceColor', 'none', 'LineWidth', 0.1);
removeFrame = onCleanup(@() delete(frame));
exportgraphics(fig, png, 'Resolution', 400, 'BackgroundColor', 'white');
exportgraphics(fig, pdf, 'ContentType', 'vector', 'BackgroundColor', 'white', ...
    'Append', append);
end
