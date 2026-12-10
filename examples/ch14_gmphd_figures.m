function figures = ch14_gmphd_figures(lab, outputDir)
%CH14_GMPHD_FIGURES Plot one report, one merge and paired position errors.
%   Pass the output of ch14_gmphd. A directory argument also writes three
%   PNGs and a vector PDF containing the same three pages.

arguments
    lab (1,1) struct
    outputDir (1,1) string = ""
end
s.blue = [0.08, 0.35, 0.61];
s.rust = [0.65, 0.24, 0.12];
s.gray = [0.33, 0.38, 0.43];
s.ink = [0.12, 0.19, 0.25];
figures = [oneReport(lab.hand, s), mergeFigure(lab.merge, s), rideFigure(lab.rides, s)];
if strlength(outputDir) == 0
    return
end
if ~isfolder(outputDir)
    mkdir(outputDir);
end
names = ["ch14-report-branches", "ch14-merge-resolution", "ch14-paired-rides"];
book = fullfile(outputDir, "ch14-gmphd.pdf");
for j = 1:numel(figures)
    fig = figures(j);
    frame = annotation(fig, 'rectangle', [0.002, 0.005, 0.996, 0.990], ...
        'Color', 'white', 'FaceColor', 'none', 'LineWidth', 0.1);
    removeFrame = onCleanup(@() delete(frame));
    exportgraphics(fig, fullfile(outputDir, names(j) + ".png"), 'Resolution', 360, 'BackgroundColor', 'white');
    exportgraphics(fig, book, 'ContentType', 'vector', 'Append', j > 1, 'BackgroundColor', 'white');
    clear removeFrame
end
end

function fig = oneReport(h, s)
[fig, tiles] = sheet('One report between two predicted components');
a = panel(tiles, '(a) Continuous position intensity', 'Position (m)', 'Expected riders per metre', s);
b = panel(tiles, '(b) Origin of the report', 'Source', 'Probability', s);
x = -4:0.025:6;
curve(a, x, intensity(h.info.predicted, x), '--', s.gray, 'Prediction');
curve(a, x, intensity(h.post, x), '-', s.blue, 'Update');
xline(a, h.z, ':', 'Color', s.rust, 'LineWidth', 1.35, 'DisplayName', 'Report');
xlim(a, [x(1), x(end)]);
weights = [h.info.reportWeights; h.info.clutterProbability];
colors = [s.blue; s.rust; s.gray];
for j = 1:3
    bar(b, j, weights(j), 0.58, 'FaceColor', colors(j, :), 'EdgeColor', 'none');
    text(b, j, weights(j) + 0.022, sprintf('%.2f', weights(j)), ...
        'FontName', 'Times New Roman', 'FontSize', 10, 'HorizontalAlignment', 'center');
end
set(b, 'XTick', 1:3, 'XTickLabel', {'Survivor','Birth','Clutter'}, 'XGrid', 'off');
xlim(b, [0.45, 3.55]);
ylim(b, [0, 0.61]);
sharedKey(a);
end

function fig = mergeFigure(m, s)
[fig, tiles] = sheet('Mass and spatial resolution after a merge');
a = panel(tiles, '(a) Position intensity', 'Position (m)', 'Expected riders per metre', s);
b = panel(tiles, '(b) Count inside a central interval', 'Interval half-width (m)', 'Expected riders', s);
x = -6:0.025:6;
y = intensity(m.original, x);
top = ceil(10 * max(y)) / 10;
patch(a, m.interval([1,2,2,1]), [0,0,top,top], [0.93,0.93,0.93], ...
    'EdgeColor', 'none', 'HandleVisibility', 'off');
curve(a, x, y, '-', s.blue, 'Two components');
curve(a, x, intensity(m.merged, x), '--', s.rust, 'Merged component');
curve(b, m.halfWidth, m.enclosed(:, 1), '-', s.blue, 'Two components');
curve(b, m.halfWidth, m.enclosed(:, 2), '--', s.rust, 'Merged component');
plot(b, 0.5, m.localMass(1), 'o', 'MarkerSize', 5, 'Color', s.blue, 'MarkerFaceColor', 'white');
plot(b, 0.5, m.localMass(2), 's', 'MarkerSize', 5, 'Color', s.rust, 'MarkerFaceColor', 'white');
xlim(a, [x(1), x(end)]);
ylim(a, [0, top]);
xlim(b, [0, 5]);
ylim(b, [0, 2]);
sharedKey(a);
end

function fig = rideFigure(r, s)
[fig, tiles] = sheet('Position extraction and paired set errors');
a = panel(tiles, '(a) One paired ride', 'Scan', 'Offset from midpoint (m)', s);
b = panel(tiles, '(b) All paired rides', 'Scan', 'Mean position OSPA (m)', s);
midpoint = mean(r.truth, 1);
curve(a, r.scan, r.truth(1, :) - midpoint, ':', s.gray, 'True offsets');
plot(a, r.scan, r.truth(2, :) - midpoint, ':', 'Color', s.gray, ...
    'LineWidth', 1.5, 'HandleVisibility', 'off');
colors = [s.blue; s.rust];
symbols = {'o', '+'};
styles = {'-', '--'};
names = {'U = 4', 'U = 64'};
for j = 1:2
    scans = repelem(r.scan, cellfun(@numel, r.example(:, j)).');
    offsets = [r.example{:, j}] - midpoint(scans);
    plot(a, scans, offsets, symbols{j}, 'Color', colors(j, :), ...
        'LineWidth', 1.05, 'MarkerSize', 5, 'DisplayName', names{j});
    err = mean(r.ospa(:, :, j), 2);
    plot(b, r.scan, err, styles{j}, 'Color', colors(j, :), 'LineWidth', 1.5, ...
        'Marker', symbols{j}, 'MarkerSize', 4, 'MarkerIndices', 1:3:numel(r.scan));
end
xlim(a, [0.5, r.scan(end)+0.5]);
xlim(b, [0.5, r.scan(end)+0.5]);
ylim(b, [0, max(7, ceil(max(mean(r.ospa, 2), [], 'all')))]);
set([a, b], 'XTick', [1,5,10,15,20]);
sharedKey(a);
end

function y = intensity(g, x)
% Evaluate the position marginal with the scalar Gaussian sum from Chapter 7.
marginal = struct('w', g.w, 'm', g.m(1,:), 'P', reshape(g.P(1,1,:), 1, []));
y = ch07_density(marginal, x);
end

function [fig, tiles] = sheet(name)
fig = figure('Name', name, 'NumberTitle', 'off', 'Color', 'white', ...
    'Units', 'inches', 'Position', [1, 1, 7.16, 3.12]);
tiles = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
end

function ax = panel(tiles, heading, horizontal, vertical, s)
ax = nexttile(tiles);
hold(ax, 'on');
set(ax, 'FontName', 'Times New Roman', 'FontSize', 10, 'Box', 'on', 'TickDir', 'out', ...
    'XColor', s.ink, 'YColor', s.ink, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12);
title(ax, heading, 'Color', s.ink);
xlabel(ax, horizontal);
ylabel(ax, vertical);
end

function curve(ax, x, y, style, color, name)
plot(ax, x, y, style, 'Color', color, 'LineWidth', 1.6, 'DisplayName', name);
end

function sharedKey(ax)
leg = legend(ax, 'show', 'Orientation', 'horizontal', 'Box', 'off', ...
    'FontName', 'Times New Roman', 'FontSize', 9);
leg.ItemTokenSize = [22, 8];
leg.Layout.Tile = 'south';
end
