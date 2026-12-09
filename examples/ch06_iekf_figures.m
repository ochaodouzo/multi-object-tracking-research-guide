function figures = ch06_iekf_figures(lab, outputDir)
%CH06_IEKF_FIGURES Plot the hand calculation and paired trials in Chapter 6.
%   Call ch06_iterated_ekf to prepare LAB and choose the export directory.

s.ink = [0.14, 0.20, 0.25];
s.blue = [0.13, 0.34, 0.55];
s.red = [0.70, 0.22, 0.18];
s.grid = [0.86, 0.89, 0.91];
s.font = 'Times New Roman';
s.size = 9.5;
figures = gobjects(1, 3);
figures(1) = plotHand(lab.hand, lab.tolerance_m, s);
figures(2) = plotConvergence(lab, s);
figures(3) = plotAccuracy(lab.cases(2), lab.nominal, s);
if strlength(outputDir) > 0
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    names = ["ch06-iterations", "ch06-convergence", "ch06-calibration"];
    pdf = fullfile(outputDir, 'ch06-iterated-ekf.pdf');
    for k = 1:numel(figures)
        exportPage(figures(k), fullfile(outputDir, names(k) + ".png"), pdf, k > 1);
    end
end
end

function fig = plotHand(hand, tolerance, s)
[fig, layout] = panels('One prior and one range and bearing report', 3.20);
ax = panel(layout, s, '(a) Iterates and cost contours', 'x position (m)', 'y position (m)');
[x, y] = meshgrid(linspace(0.8, 4, 251), linspace(-0.3, 2.9, 251));
% In this window the angle difference stays on one continuous branch.
dr = hand.report(1) - hypot(x, y);
da = hand.report(2) - atan2(y, x);
J = 0.5 * ((x - 3).^2 + y.^2 + dr.^2 / hand.R(1, 1) + da.^2 / hand.R(2, 2));
contour(ax, x, y, J, [4, 12, 35, 100], 'LineWidth', 0.85, ...
    'LineColor', [0.56, 0.68, 0.77]);
p = hand.info.states(1:2, :);
plot(ax, p(1, :), p(2, :), '-', 'Color', s.blue, 'LineWidth', 1.45);
plot(ax, p(1, 1), p(2, 1), 's', 'Color', s.ink, 'MarkerSize', 5, ...
    'MarkerFaceColor', 'white', 'LineWidth', 1.1);
plot(ax, p(1, 2), p(2, 2), 'o', 'Color', s.blue, 'MarkerSize', 5, ...
    'MarkerFaceColor', 'white', 'LineWidth', 1.1);
plot(ax, p(1, end), p(2, end), 'd', 'Color', s.red, 'MarkerSize', 5.5, ...
    'MarkerFaceColor', s.red);
label(ax, 3.16, 0.05, 'Prior', s);
label(ax, 3.16, 2.35, 'EKF', s);
label(ax, 1.26, 2.10, 'IEKF', s);
axis(ax, 'equal');
xlim(ax, [0.8, 4]);
ylim(ax, [-0.3, 2.9]);
xticks(ax, 1:0.5:4);
yticks(ax, 0:0.5:2.5);

ax = panel(layout, s, '(b) Change in the estimate', 'Iteration', 'Step length (m)');
set(ax, 'YScale', 'log', 'YMinorGrid', 'off');
n = hand.info.iterations;
plot(ax, 1:n, hand.info.step_m, '-o', 'Color', s.blue, 'MarkerFaceColor', ...
    'white', 'LineWidth', 1.25, 'MarkerSize', 4.8);
yline(ax, tolerance, '--', 'Color', s.red, 'LineWidth', 1.1);
label(ax, 1.25, tolerance * 2.9, 'Tolerance', s);
xlim(ax, [0.7, n + 0.3]);
xticks(ax, 1:n);
ylim(ax, [1e-7, 10]);
yticks(ax, 10.^(-6:2:0));
end

function fig = plotConvergence(lab, s)
[fig, layout] = panels('Stopping the iteration', 3.20);
left = panel(layout, s, '(a) Cost at each iterate', 'Iteration', 'Cost J');
set(left, 'YScale', 'log', 'YMinorGrid', 'off');
a = lab.hand.trace;
b = lab.stress.trace;
h1 = plot(left, a.iteration, a.cost, '-o', 'Color', s.blue, 'LineWidth', 1.2, ...
    'MarkerSize', 4.4, 'MarkerFaceColor', 'white', 'DisplayName', 'Hand example');
h2 = plot(left, b.iteration, b.cost, '--d', 'Color', s.red, 'LineWidth', 1.2, ...
    'MarkerSize', 4.4, 'MarkerFaceColor', 'white', 'DisplayName', 'Stress case');
xlim(left, [-0.4, lab.maxIterations + 0.4]);
xticks(left, 0:2:lab.maxIterations);
ylim(left, [1, 1e4]);
yticks(left, 10.^(0:4));
bottomKey(left, [h1, h2], s);

right = panel(layout, s, '(b) Steps used per report', 'Number of linearizations', ...
    'Share of trials (%)');
n = lab.maxIterations;
counts = zeros(n, 2);
for j = 1:2
    counts(:, j) = histcounts(lab.cases(j).iterations, 0.5:(n + 0.5)).';
end
bars = bar(right, 1:n, 100 * counts / lab.trials, 0.98, 'grouped');
set(bars(1), 'FaceColor', [0.74, 0.84, 0.92], 'EdgeColor', s.blue, ...
    'LineWidth', 0.75, 'DisplayName', '30 m');
set(bars(2), 'FaceColor', s.red, 'EdgeColor', s.red, ...
    'LineWidth', 0.5, 'DisplayName', '3 m');
xlim(right, [0.5, n + 0.5]);
xticks(right, 1:n);
ylim(right, [0, 55]);
yticks(right, 0:10:50);
bottomKey(right, bars, s);
end

function fig = plotAccuracy(data, nominal, s)
[fig, layout] = panels('Accuracy and ellipse coverage at 3 m', 3.1);
left = panel(layout, s, '(a) Position error at 3 m', 'Error threshold (m)', ...
    'Trials within threshold (%)');
right = panel(layout, s, '(b) Ellipse coverage at 3 m', 'Nominal coverage (%)', ...
    'Observed coverage (%)');
styles = {'-', '--'};
markers = {'o', 'd'};
colors = [s.blue; s.red];
names = {'EKF', 'IEKF'};
keys = gobjects(1, 2);
plot(right, [0, 100], [0, 100], ':', 'Color', s.ink, 'LineWidth', 1.2);
for j = 1:2
    errors = sqrt(sort(data.squaredError(j, :)));
    fraction = (1:numel(errors)) / numel(errors);
    keys(j) = plot(left, errors, 100 * fraction, styles{j}, 'Color', colors(j, :), ...
        'LineWidth', 1.3, 'Marker', markers{j}, 'MarkerIndices', 500:1000:numel(errors), ...
        'MarkerFaceColor', 'white', 'MarkerSize', 4.3, 'DisplayName', names{j});
    plot(right, 100 * nominal, 100 * data.coverage(j, :), styles{j}, ...
        'Color', colors(j, :), 'LineWidth', 1.2, 'Marker', markers{j}, ...
        'MarkerFaceColor', 'white', 'MarkerSize', 4.3);
end
xlim(left, [0, 1.2]);
xticks(left, 0:0.2:1.2);
xlim(right, [0, 102]);
xticks(right, 0:20:100);
for ax = [left, right]
    ylim(ax, [0, 103]);
    yticks(ax, 0:20:100);
end
sharedKey(left, keys, s);
end

function label(ax, x, y, caption, s)
text(ax, x, y, caption, 'FontName', s.font, 'FontSize', s.size, ...
    'Color', s.ink, 'BackgroundColor', 'white', 'Margin', 0.7);
end

function bottomKey(ax, lines, s)
key = legend(ax, lines, 'Location', 'southoutside', 'Orientation', 'horizontal', ...
    'Box', 'off', 'FontName', s.font, 'FontSize', s.size, 'TextColor', s.ink);
key.ItemTokenSize = [17, 8];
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
