function [distances, fig] = ch01_association(pdfFile)
%CH01_ASSOCIATION Compare two ways to link six 2-D detections.
%   [DISTANCES, FIG] = ch01_association() returns a table and a figure.
%   Each distance is in meters. The example uses base MATLAB.
%   ch01_association('tracks.pdf') also saves the two panels as a vector PDF.

time = [0, 1, 2];
% Each column holds one [x; y] detection. Column order can change each scan.
points = {[-3, 3; 0, 0], [1, -1; 1, 1], [-1, 1; 2, 2]};
for k = 1:numel(points)
    % Sort by x so we can refer to the left and right points in each scan.
    [~, order] = sort(points{k}(1, :));
    points{k} = points{k}(:, order);
end

% Assume the left point at 0 s matches the left point at 1 s.
first = points{1}(:, 1);
last = points{2}(:, 1);
velocity = (last - first) / (time(2) - time(1));
predicted = last + velocity * (time(3) - time(2));

candidates = points{3};
fromLast = vecnorm(candidates - last, 2, 1);
fromPrediction = vecnorm(candidates - predicted, 2, 1);
distances = table(candidates(1, :).', candidates(2, :).', fromLast.', fromPrediction.', ...
    'VariableNames', {'x_m', 'y_m', 'fromLast_m', 'fromPrediction_m'});

fig = plotAssociations(points);
if nargin > 0
    % Keep a margin around the labels when R2023b crops the vector export.
    frame = annotation(fig, 'rectangle', [0.002, 0.069, 0.996, 0.862], ...
        'Color', 'white', 'FaceColor', 'none', 'LineWidth', 0.1);
    removeFrame = onCleanup(@() delete(frame));
    exportgraphics(fig, pdfFile, 'ContentType', 'vector', 'BackgroundColor', 'white');
end
end

function fig = plotAssociations(points)
pageSize = [7.16, 2.64];  % Width and height in inches for a two-column figure.
fig = figure('Name', 'Two ways to link the same detections', 'NumberTitle', 'off', ...
    'Color', 'white', 'Units', 'inches', 'Position', [1, 1, pageSize], ...
    'PaperUnits', 'inches', 'PaperSize', pageSize, 'PaperPosition', [0, 0, pageSize], ...
    'PaperPositionMode', 'manual');
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ink = [0.14, 0.20, 0.25];
blue = [0.13, 0.34, 0.55];
red = [0.70, 0.22, 0.18];
allPoints = [points{:}];
leftStart = [points{1}(:, 1), points{2}(:, 1)];
rightStart = [points{1}(:, 2), points{2}(:, 2)];
% Each column specifies a panel. The rows give the two tracks' final points.
finalPoint = [2, 1; 1, 2];
headings = {'(a) Constant velocity', '(b) Horizontal motion stops at 1 s'};

for j = 1:2
    ax = nexttile(layout);
    hold(ax, 'on');
    left = [leftStart, points{3}(:, finalPoint(1, j))];
    right = [rightStart, points{3}(:, finalPoint(2, j))];
    leftLine = plot(ax, left(1, :), left(2, :), '-', 'Color', blue, ...
        'LineWidth', 1.25, 'DisplayName', 'Track from left');
    rightLine = plot(ax, right(1, :), right(2, :), '--', 'Color', red, ...
        'LineWidth', 1.25, 'DisplayName', 'Track from right');
    circles = plot(ax, allPoints(1, :), allPoints(2, :), 'o', 'LineStyle', 'none', ...
        'MarkerSize', 4.8, 'MarkerFaceColor', 'white', 'MarkerEdgeColor', ink, ...
        'LineWidth', 0.9, 'DisplayName', 'Detection');
    axis(ax, 'equal');
    xlim(ax, [-3.5, 3.5]);
    ylim(ax, [-0.45, 2.45]);
    xticks(ax, -3:3);
    yticks(ax, 0:2);
    set(ax, 'FontName', 'Times New Roman', 'FontSize', 9.5, 'Box', 'on', ...
        'Color', 'white', 'LineWidth', 0.65, 'TickDir', 'in', 'TickLength', [0.014, 0.014], ...
        'XColor', ink, 'YColor', ink, 'GridColor', [0.86, 0.89, 0.91], 'GridAlpha', 1, ...
        'LabelFontSizeMultiplier', 1, 'TitleFontSizeMultiplier', 1, 'TitleFontWeight', 'normal');
    grid(ax, 'on');
    xlabel(ax, 'x position (m)');
    ylabel(ax, 'y position (m)');
    title(ax, headings{j}, 'Color', ink);
    if j == 1
        key = legend(ax, [circles, leftLine, rightLine], 'Box', 'off', ...
            'Orientation', 'horizontal', 'FontName', 'Times New Roman', 'FontSize', 9.5, ...
            'TextColor', ink);
        key.ItemTokenSize = [21, 8];
        key.Layout.Tile = 'south';
    end
end
end
