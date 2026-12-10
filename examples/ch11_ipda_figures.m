function figures = ch11_ipda_figures(lab, outputDir)
%CH11_IPDA_FIGURES Draw posterior event masses, empty scans and track decisions.
%   LAB is the output from ch11_ipda. Specify a folder to also export PNGs
%   and a three-page vector PDF.

arguments
    lab (1, 1) struct
    outputDir (1, 1) string = ""
end
colors = [0.10 0.34 0.54; 0.65 0.26 0.12; 0.84 0.87 0.89];
figures = [eventsPlot(lab.hand, colors), gapPlot(lab.empty, colors), ...
    decisionsPlot(lab.candidates, colors)];
if strlength(outputDir) == 0
    return
end
if ~isfolder(outputDir)
    mkdir(outputDir);
end
names = ["ch11-event-probabilities", "ch11-empty-scans", "ch11-candidate-decisions"];
book = fullfile(outputDir, "ch11-ipda.pdf");
for j = 1:numel(figures)
    fig = figures(j);
    frame = annotation(fig, 'rectangle', [0.002 0.005 0.996 0.990], ...
        'Color', 'white', 'FaceColor', 'none', 'LineWidth', 0.1);
    removeFrame = onCleanup(@() delete(frame));
    exportgraphics(fig, fullfile(outputDir, names(j) + ".png"), ...
        'Resolution', 360, 'BackgroundColor', 'white');
    exportgraphics(fig, book, 'ContentType', 'vector', 'BackgroundColor', 'white', ...
        'Append', j > 1);
    clear removeFrame
end
end

function fig = eventsPlot(h, colors)
[fig, tiles] = sheet('Whose probability is it?', 1, 2.55);
ax = panel(tiles, 'One report, two probability distributions');
p = [h.info.jointHit, h.info.jointNoHit, h.info.absent; ...
     h.info.beta, h.info.beta0, 0];
blocks = barh(ax, 1:2, p, 0.48, 'stacked', 'EdgeColor', 'none');
labels = {'Report from rider', 'Present, no validated hit', 'Absent'};
for j = 1:3
    blocks(j).FaceColor = colors(j, :);
    blocks(j).DisplayName = labels{j};
end
den = [72, 47];
for row = 1:2
    for col = find(p(row, :) > 0)
        middle = sum(p(row, 1:col)) - p(row, col) / 2;
        ink = [1 1 1];
        if col == 3
            ink = [0.12 0.19 0.25];
        end
        text(ax, middle, row, sprintf('%d/%d', round(p(row, col) * den(row)), den(row)), ...
            'HorizontalAlignment', 'center', 'Color', ink, ...
            'FontName', 'Times New Roman', 'FontSize', 10.5);
    end
end
set(ax, 'YTick', 1:2, 'YTickLabel', {'All explanations', 'Given presence'}, ...
    'YDir', 'reverse', 'YGrid', 'off');
xlim(ax, [0 1]);
ylim(ax, [0.5 2.5]);
xlabel(ax, 'Posterior probability');
bottomLegend(ax);
end

function fig = gapPlot(study, colors)
[fig, tiles] = sheet('Four scans without a validated report', 1, 2.75);
ax = panel(tiles, 'Four scans without a validated report');
plot(ax, study.scan, study.existence(:, 1), '-o', 'Color', colors(1, :), ...
    'DisplayName', 'Operating sensor', 'MarkerFaceColor', 'white', 'LineWidth', 1.6);
plot(ax, study.scan, study.existence(:, 2), '--s', 'Color', colors(2, :), ...
    'DisplayName', 'Known sensor outage', 'MarkerFaceColor', 'white', 'LineWidth', 1.6);
set(ax, 'XTick', study.scan);
xlim(ax, [-0.1 4.1]);
ylim(ax, [0 1]);
xlabel(ax, 'Scan');
ylabel(ax, 'Existence probability');
bottomLegend(ax);
end

function fig = decisionsPlot(study, colors)
[fig, tiles] = sheet('Evidence and first decisions', 2, 3.02);
left = panel(tiles, '(a) Mean existence probability');
styles = {'-o', '--s'};
for j = 1:2
    plot(left, study.scan, study.meanExistence(:, j), styles{j}, ...
        'Color', colors(j, :), 'LineWidth', 1.35, 'MarkerSize', 4, ...
        'MarkerFaceColor', 'white', 'DisplayName', study.decisions.truth(j));
end
xlabel(left, 'Scan');
ylabel(left, 'Mean probability');
xlim(left, [0, study.scan(end)]);
ylim(left, [0 1.03]);
right = panel(tiles, '(b) First decision by scan 12');
counts = study.decisions{:, 2:4}.';
bars = bar(right, 1:3, 100 * counts / study.pairs, 'grouped', 'EdgeColor', 'none');
for j = 1:2
    bars(j).FaceColor = colors(j, :);
end
set(right, 'XTick', 1:3, 'XTickLabel', {'Confirm','Reject','Pending'}, 'XGrid', 'off');
xlim(right, [0.5 3.5]);
ylim(right, [0 104]);
ylabel(right, 'Candidates (%)');
bottomLegend(left);
end

function [fig, tiles] = sheet(name, columns, height)
fig = figure('Name', name, 'NumberTitle', 'off', 'Color', 'white', ...
    'Units', 'inches', 'Position', [1 1 7.16 height]);
tiles = tiledlayout(fig, 1, columns, 'TileSpacing', 'compact', 'Padding', 'compact');
end

function ax = panel(tiles, heading)
ax = nexttile(tiles);
hold(ax, 'on');
ink = [0.12 0.19 0.25];
set(ax, 'FontName', 'Times New Roman', 'FontSize', 10, 'Box', 'on', ...
    'TickDir', 'out', 'XColor', ink, 'YColor', ink, 'XGrid', 'on', 'YGrid', 'on', ...
    'GridAlpha', 0.12, 'Layer', 'top');
title(ax, heading, 'Color', ink);
end

function bottomLegend(ax)
key = legend(ax, 'show', 'Orientation', 'horizontal', 'Box', 'off', ...
    'FontName', 'Times New Roman', 'FontSize', 9.3);
key.ItemTokenSize = [19 8];
key.Layout.Tile = 'south';
end
