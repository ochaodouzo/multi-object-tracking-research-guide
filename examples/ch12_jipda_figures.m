function figures = ch12_jipda_figures(lab, outputDir)
%CH12_JIPDA_FIGURES Plot report origins, competition and rider counts.
%   LAB is the output of ch12_jipda. Supply a folder to export three PNGs
%   and a three-page vector PDF.

arguments
    lab (1, 1) struct
    outputDir (1, 1) string = ""
end
s.blue = [0.08, 0.35, 0.61];
s.rust = [0.65, 0.24, 0.12];
s.gray = [0.33, 0.39, 0.43];
s.ink = [0.12, 0.19, 0.25];
figures = [eventsFigure(lab.hand, s), separationFigure(lab.geometry, s), countFigure(lab.rides, s)];
if strlength(outputDir) == 0
    return
end
if ~isfolder(outputDir)
    mkdir(outputDir);
end
names = ["ch12-origins-and-counts", "ch12-report-competition", "ch12-paired-rides"];
book = fullfile(outputDir, "ch12-jipda.pdf");
for j = 1:numel(figures)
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

function fig = eventsFigure(h, s)
[fig, tiles] = sheet('One report and two tentative tracks', 2.75);
left = panel(tiles, '(a) Origin of the report', 'Origin', 'Posterior probability', s);
right = panel(tiles, '(b) How many riders?', 'Number present', 'Posterior probability', s);
p = [h.info.assignment(:, 2); h.info.clutterProbability].';
massBars(left, p, {'A','B','Clutter'}, 11, s.rust);
massBars(right, h.info.cardinality, {'0','1','2'}, 132, s.blue);
end

function massBars(ax, p, labels, denominator, color)
bar(ax, 1:3, p, 0.56, 'FaceColor', color, 'EdgeColor', 'none');
for j = 1:3
    fraction = sprintf('%d/%d', round(denominator * p(j)), denominator);
    text(ax, j, p(j) + 0.035, fraction, 'FontName', 'Times New Roman', ...
        'FontSize', 10.5, 'HorizontalAlignment', 'center');
end
set(ax, 'XTick', 1:3, 'XTickLabel', labels, 'XGrid', 'off');
xlim(ax, [0.45, 3.55]);
ylim(ax, [0, 0.85]);
end

function fig = separationFigure(study, s)
[fig, tiles] = sheet('One report at the prediction for A', 3.15);
left = panel(tiles, '(a) Joint report probabilities', 'Distance from B to report (m)', 'Probability', s);
right = panel(tiles, '(b) Sum of the two hit probabilities', 'Distance from B to report (m)', 'Sum', s);
x = study.distance;
curve(left, x, study.jointHit(:, 1), '-o', s.blue, 'A');
curve(left, x, study.jointHit(:, 2), '--s', s.rust, 'B');
curve(left, x, study.clutter, '-.^', s.gray, 'Clutter');
curve(right, x, sum(study.independentHit, 2), '--s', s.rust, 'Separate IPDA');
curve(right, x, sum(study.jointHit, 2), '-o', s.blue, 'JIPDA');
yline(right, 1, ':', 'Color', s.gray, 'LineWidth', 1.4, 'HandleVisibility', 'off');
ylim(left, [0, 0.82]);
ylim(right, [0.58, 1.52]);
key(left);
key(right);
end

function fig = countFigure(study, s)
[fig, tiles] = sheet('Presence and count in paired rides', 3.22);
left = panel(tiles, '(a) One rider is present', 'Scan', 'Mean estimated count', s);
right = panel(tiles, '(b) Final scan', 'True number of riders', 'Mean estimated count', s);
curve(left, study.scan, study.meanCount(:, 1, 2), '--s', s.rust, study.method(1));
curve(left, study.scan, study.meanCount(:, 2, 2), '-o', s.blue, study.method(2));
plot(left, study.scan, ones(size(study.scan)), ':', 'Color', s.ink, ...
    'LineWidth', 1.7, 'DisplayName', 'True count');
last = reshape(study.meanCount(end, :, :), 2, 3).';
bars = bar(right, 0:2, last, 'grouped', 'EdgeColor', 'none');
bars(1).FaceColor = s.rust;
bars(2).FaceColor = s.blue;
plot(right, 0:2, 0:2, ':', 'Color', s.ink, 'LineWidth', 1.7);
xlim(right, [-0.45, 2.45]);
set(right, 'XTick', 0:2, 'XGrid', 'off');
ylim(left, [0.87, 2.08]);
ylim(right, [0, 2.12]);
leg = key(left);
leg.Layout.Tile = 'south';
end

function curve(ax, x, y, style, color, name)
plot(ax, x, y, style, 'Color', color, 'MarkerFaceColor', 'white', 'LineWidth', 1.35, ...
    'MarkerSize', 4, 'MarkerIndices', 1:max(1, floor(numel(x)/8)):numel(x), 'DisplayName', name);
end

function [fig, tiles] = sheet(name, height)
fig = figure('Name', name, 'NumberTitle', 'off', 'Color', 'white', ...
    'Units', 'inches', 'Position', [1, 1, 7.16, height]);
tiles = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
end

function ax = panel(tiles, heading, horizontal, vertical, s)
ax = nexttile(tiles);
hold(ax, 'on');
set(ax, 'FontName', 'Times New Roman', 'FontSize', 10, 'Box', 'on', 'TickDir', 'out', ...
    'XColor', s.ink, 'YColor', s.ink, 'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.12, 'Layer', 'top');
xlabel(ax, horizontal);
ylabel(ax, vertical);
title(ax, heading, 'Color', s.ink);
end

function leg = key(ax)
leg = legend(ax, 'show', 'Location', 'southoutside', 'Orientation', 'horizontal', ...
    'FontName', 'Times New Roman', 'FontSize', 9, 'Box', 'off');
leg.ItemTokenSize = [17, 8];
end
