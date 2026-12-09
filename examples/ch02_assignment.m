function [results, fig] = ch02_assignment(pdfFile)
%CH02_ASSIGNMENT Weigh the two assignments of the last scan in Chapter 1.
%   [RESULTS, FIG] = ch02_assignment() returns a table and a two-panel plot.
%   Each row gives the assumed horizontal speed (m/s), the measurement
%   standard deviation (m), and the probability that A produced the point on the right.
%   ch02_assignment('assignment.pdf') also writes a vector PDF.
%
%   Condition on fixed positions. Assume independent Gaussian errors and
%   equal prior weights for the two assignments. Each target gives one report.

% At 1 s, A is on the left and B is on the right. The speeds below are hypotheses.
dt = 1;                           % s
speed = (0:200).' / 100;          % m/s, one speed per row
sigma = [0.5, 1, 2];              % m, one noise level per column
predictedA = -1 + speed * dt;
predictedB = 1 - speed * dt;

% Both reports have the same y coordinate. Only x affects the likelihood ratio.
left = -1;                        % m
right = 1;                        % m
costRight = (right - predictedA).^2 + (left - predictedB).^2;
costLeft = (left - predictedA).^2 + (right - predictedB).^2;

% Work with the log likelihood ratio before converting it to a probability.
logOdds = (costLeft - costRight) ./ (2 * sigma.^2);
pRight = 1 ./ (1 + exp(-logOdds));
[speeds, sigmas] = ndgrid(speed, sigma);
results = table(speeds(:), sigmas(:), pRight(:), ...
    'VariableNames', {'speed_mps', 'sigma_m', 'pRight'});

fig = plotAssignments(speed, costRight, costLeft, sigma, pRight);
if nargin > 0
    % Keep the same outer margins when MATLAB crops the vector export.
    frame = annotation(fig, 'rectangle', [0.002, 0.005, 0.996, 0.990], ...
        'Color', 'white', 'FaceColor', 'none', 'LineWidth', 0.1);
    removeFrame = onCleanup(@() delete(frame));
    exportgraphics(fig, pdfFile, 'ContentType', 'vector', 'BackgroundColor', 'white');
end
end

function fig = plotAssignments(speed, costRight, costLeft, sigma, pRight)
pageSize = [7.16, 3.00];          % inches
fig = figure('Name', 'Two assignments under measurement noise', ...
    'NumberTitle', 'off', 'Color', 'white', 'Units', 'inches', ...
    'Position', [1, 1, pageSize], 'PaperUnits', 'inches', 'PaperSize', pageSize, ...
    'PaperPosition', [0, 0, pageSize], 'PaperPositionMode', 'manual');
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ink = [0.14, 0.20, 0.25];
blue = [0.13, 0.34, 0.55];
red = [0.70, 0.22, 0.18];
green = [0.05, 0.43, 0.35];

ax = nexttile(layout);
hold(ax, 'on');
plot(ax, speed, costRight, '-', 'Color', blue, 'LineWidth', 1.35, ...
    'DisplayName', 'A to right');
plot(ax, speed, costLeft, '--', 'Color', red, 'LineWidth', 1.35, ...
    'DisplayName', 'A to left');
formatAxes(ax, ink, [0, 8], 0:2:8);
ylabel(ax, 'Sum of squared errors (m²)', 'Interpreter', 'none');
title(ax, '(a) Two possible assignments', 'Color', ink);

ax = nexttile(layout);
hold(ax, 'on');
colors = [blue; green; red];
styles = {'-', '--', '-.'};
for k = 1:numel(sigma)
    plot(ax, speed, pRight(:, k), styles{k}, 'Color', colors(k, :), ...
        'LineWidth', 1.35, 'DisplayName', sprintf('σ = %g m', sigma(k)));
end
formatAxes(ax, ink, [-0.035, 1.035], 0:0.25:1);
ylabel(ax, 'Posterior probability');
title(ax, '(b) Did A produce the point on the right?', 'Color', ink);
end

function formatAxes(ax, ink, limits, ticks)
set(ax, 'FontName', 'Times New Roman', 'FontSize', 9.5, 'Box', 'on', ...
    'Color', 'white', 'LineWidth', 0.65, 'TickDir', 'in', 'TickLength', [0.014, 0.014], ...
    'XColor', ink, 'YColor', ink, 'GridColor', [0.86, 0.89, 0.91], 'GridAlpha', 1, ...
    'LabelFontSizeMultiplier', 1, 'TitleFontSizeMultiplier', 1, 'TitleFontWeight', 'normal');
grid(ax, 'on');
xlim(ax, [0, 2]);
xticks(ax, 0:0.5:2);
ylim(ax, limits);
yticks(ax, ticks);
xlabel(ax, 'Assumed horizontal speed (m/s)');
key = legend(ax, 'Location', 'southoutside', 'Orientation', 'horizontal', ...
    'Box', 'off', 'FontName', 'Times New Roman', 'FontSize', 9.5, ...
    'Interpreter', 'none', 'TextColor', ink);
key.ItemTokenSize = [18, 8];
end
