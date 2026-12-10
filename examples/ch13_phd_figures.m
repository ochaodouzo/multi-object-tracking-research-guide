function figures = ch13_phd_figures(lab, outputDir)
%CH13_PHD_FIGURES Plot the hand example, count laws and paired route study.
%   Supply the output of ch13_phd. An optional directory receives three
%   PNGs and the same three figures in a vector PDF.

arguments
    lab (1, 1) struct
    outputDir (1, 1) string = ""
end
s.blue = [0.08, 0.35, 0.61];
s.rust = [0.65, 0.24, 0.12];
s.violet = [0.42, 0.31, 0.56];
s.gray = [0.40, 0.45, 0.49];
s.ink = [0.12, 0.19, 0.25];
figures = [handFigure(lab.hand, s), countLawFigure(lab.empty, s), routeFigure(lab.route, s)];
if strlength(outputDir) == 0
    return
end
if ~isfolder(outputDir)
    mkdir(outputDir);
end
names = ["ch13-cell-mass", "ch13-count-priors", "ch13-route-intensity"];
book = fullfile(outputDir, "ch13-phd.pdf");
for j = 1:numel(figures)
    fig = figures(j);
    frame = annotation(fig, 'rectangle', [0.002, 0.005, 0.996, 0.990], ...
        'Color', 'white', 'FaceColor', 'none', 'LineWidth', 0.1);
    removeFrame = onCleanup(@() delete(frame));
    exportgraphics(fig, fullfile(outputDir, names(j) + ".png"), ...
        'Resolution', 360, 'BackgroundColor', 'white');
    exportgraphics(fig, book, 'ContentType', 'vector', 'BackgroundColor', 'white', ...
        'Append', j > 1);
    clear removeFrame
end
end

function fig = handFigure(h, s)
[fig, tiles] = sheet('Expected counts and the source of a report', 3.10);
left = panel(nexttile(tiles), '(a) Expected number in each cell', 'State cell', 'Expected riders', s);
right = panel(nexttile(tiles), '(b) Origin of one left-bin report', 'Source', 'Probability', s);
bars = bar(left, [h.info.predicted, h.mass, h.twoReports], 'grouped', 'EdgeColor', 'none');
colors = [s.gray; s.blue; s.rust];
names = ["Prediction", "One report", "Two reports"];
for j = 1:3
    bars(j).FaceColor = colors(j, :);
    bars(j).DisplayName = names(j);
end
set(left, 'XTick', 1:2, 'XTickLabel', {'Left','Right'}, 'XGrid', 'off');
xlim(left, [0.5, 2.5]);
ylim(left, [0, 1.9]);
key(left);
p = [h.info.cellGivenReport(1, :), h.info.clutterGivenReport(1)];
bar(right, 1:3, p, 0.55, 'FaceColor', s.violet, 'EdgeColor', 'none');
fractions = {'3/4','1/8','1/8'};
for j = 1:3
    text(right, j, p(j) + 0.045, fractions{j}, 'FontName', 'Times New Roman', ...
        'FontSize', 10.5, 'HorizontalAlignment', 'center');
end
set(right, 'XTick', 1:3, 'XTickLabel', {'Left rider','Right rider','Clutter'}, 'XGrid', 'off');
xlim(right, [0.45, 3.55]);
ylim(right, [0, 0.92]);
end

function fig = countLawFigure(study, s)
[fig, tiles] = sheet('Three priors with one expected rider', 3.14);
left = panel(nexttile(tiles), '(a) Prior distribution', 'Number of riders', 'Probability', s);
right = panel(nexttile(tiles), '(b) After an empty scan', 'Detection probability', 'Expected riders', s);
bars = bar(left, 0:5, study.countLaw.', 'grouped', 'EdgeColor', 'none');
colors = [s.blue; s.rust; s.violet];
names = ["Exactly one", "Zero or two", "Poisson(1)"];
styles = {'-o', '--s', '-.^'};
for j = 1:3
    bars(j).FaceColor = colors(j, :);
    curve(right, study.detection, study.meanAfterEmpty(:, j), styles{j}, colors(j, :), names(j));
end
set(left, 'XTick', 0:5, 'XTickLabel', {'0','1','2','3','4','5+'}, 'XGrid', 'off');
xlim(left, [-0.5, 5.5]);
xlim(right, [0, 1]);
ylim(left, [0, 1.07]);
ylim(right, [0, 1.07]);
leg = key(right);
leg.Layout.Tile = 'south';
end

function fig = routeFigure(study, s)
fig = figure('Name', 'Intensity along the route', 'NumberTitle', 'off', 'Color', 'white', ...
    'Units', 'inches', 'Position', [1, 1, 7.16, 3.35]);
left = panel(axes(fig, 'Position', [0.076, 0.225, 0.347, 0.665]), ...
    '(a) Mean cell intensity', 'Scan', 'Route cell (10 m each)', s);
right = panel(axes(fig, 'Position', [0.61, 0.225, 0.35, 0.665]), ...
    '(b) Whole route', 'Scan', 'Mean rider count', s);
[n, scans] = size(study.meanCells);
palette = parula(64);
limit = ceil(5 * max(study.meanCells(:))) / 5;
levels = min(size(palette, 1), 1 + floor(study.meanCells / limit * size(palette, 1)));
scale = axes(fig, 'Position', [0.44, 0.225, 0.020, 0.665], 'YAxisLocation', 'right', ...
    'XLim', [0, 1], 'YLim', [0, limit], 'XTick', [], 'YTick', 0:0.2:limit, ...
    'Box', 'on', 'TickDir', 'out', 'Layer', 'top', 'FontName', 'Times New Roman', 'FontSize', 9);
ylabel(scale, 'Riders per cell');
hold(scale, 'on');
% Draw equal-valued cells together and keep the color key as vector patches.
for j = 1:size(palette, 1)
    [row, col] = find(levels == j);
    if ~isempty(row)
        x = col.' + [-0.5; 0.5; 0.5; -0.5];
        y = row.' + [-0.5; -0.5; 0.5; 0.5];
        patch(left, x, y, palette(j, :), 'EdgeColor', 'none');
    end
    band = limit * [j-1, j-1, j, j] / size(palette, 1);
    patch(scale, [0, 1, 1, 0], band, palette(j, :), 'EdgeColor', 'none');
end
set(left, 'XGrid', 'off', 'YGrid', 'off', 'YDir', 'normal', 'YTick', [1,4,8,12]);
xlim(left, [0.5, scans+0.5]);
ylim(left, [0.5, n+0.5]);
start = study.sideOpen(1) - 0.5;
stop = study.sideOpen(end) + 0.5;
rectangle(left, 'Position', [start, study.sideCell-0.5, stop-start, 1], ...
    'FaceColor', 'none', 'EdgeColor', 'white', 'LineWidth', 1.3);
top = ceil(max(study.meanCount(:))) + 0.5;
patch(right, [start, stop, stop, start], [0, 0, top, top], [0.94, 0.94, 0.94], ...
    'EdgeColor', 'none', 'HandleVisibility', 'off');
curve(right, study.scan, study.meanCount(:, 2), '-o', s.blue, 'Both entrances');
curve(right, study.scan, study.meanCount(:, 3), '--s', s.rust, 'Main entrance only');
curve(right, study.scan, study.meanCount(:, 1), ':d', s.ink, 'Simulated truth');
xlim(right, [0.5, scans+0.5]);
ylim(right, [0, top]);
set([left, right], 'XTick', [1,5,10,15,20,24]);
leg = legend(right, 'show', 'Orientation', 'horizontal', 'Box', 'off', ...
    'FontName', 'Times New Roman', 'FontSize', 9);
leg.ItemTokenSize = [17, 8];
leg.Units = 'normalized';
leg.Position = [0.21, 0.010, 0.62, 0.072];
end

function curve(ax, x, y, style, color, name)
plot(ax, x, y, style, 'Color', color, 'LineWidth', 1.35, 'MarkerFaceColor', 'white', ...
    'MarkerSize', 4, 'MarkerIndices', 1:max(1, floor(numel(x)/8)):numel(x), 'DisplayName', name);
end

function [fig, tiles] = sheet(name, height)
fig = figure('Name', name, 'NumberTitle', 'off', 'Color', 'white', ...
    'Units', 'inches', 'Position', [1, 1, 7.16, height]);
tiles = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
end

function ax = panel(ax, heading, horizontal, vertical, s)
hold(ax, 'on');
set(ax, 'FontName', 'Times New Roman', 'FontSize', 10, 'Box', 'on', 'TickDir', 'out', ...
    'XColor', s.ink, 'YColor', s.ink, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12);
xlabel(ax, horizontal);
ylabel(ax, vertical);
title(ax, heading, 'Color', s.ink);
end

function leg = key(ax)
leg = legend(ax, 'show', 'Orientation', 'horizontal', 'Location', 'southoutside', ...
    'FontName', 'Times New Roman', 'FontSize', 9, 'Box', 'off');
leg.ItemTokenSize = [17, 8];
end
