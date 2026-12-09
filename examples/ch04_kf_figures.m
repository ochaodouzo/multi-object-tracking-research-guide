function figures = ch04_kf_figures(lab, outputDir)
%CH04_KF_FIGURES Draw the three Kalman filter figures in reading order.
%   Use ch04_kalman_filter to prepare LAB and choose the output directory.

s.ink = [0.14, 0.20, 0.25];
s.blue = [0.13, 0.34, 0.55];
s.red = [0.70, 0.22, 0.18];
s.green = [0.04, 0.43, 0.35];
s.grid = [0.86, 0.89, 0.91];
s.font = 'Times New Roman';
s.size = 9.5;
figures = gobjects(1, 3);
figures(1) = plotUpdate(lab.hand, s);
figures(2) = plotGap(lab.gap, s);
figures(3) = plotErrors(lab.replay, lab.matched, s);
if strlength(outputDir) > 0
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    names = ["ch04-gain", "ch04-missing-reports", "ch04-model-check"];
    pdf = fullfile(outputDir, 'ch04-kalman-filter.pdf');
    for k = 1:numel(figures)
        png = fullfile(outputDir, names(k) + ".png");
        exportPage(figures(k), png, pdf, k > 1);
    end
end
end

function fig = plotUpdate(hand, s)
[fig, layout] = panels('How uncertainty determines the correction', 3.12);
left = panel(layout, s, '(a) Error after correction', 'Position gain', ...
    'Mean squared error (m^2)');
colors = [s.blue; s.red];
styles = {'-', '--'};
curves = gobjects(1, 2);
for j = 1:2
    g = hand.bestGain(j);
    y = g * hand.R_m2(j);
    curves(j) = plot(left, hand.gain, hand.mse_m2(j, :), styles{j}, ...
        'Color', colors(j, :), 'LineWidth', 1.3, ...
        'DisplayName', sprintf('R = %g m^2', hand.R_m2(j)));
    plot(left, [g, g], [0, y], ':', 'Color', colors(j, :), 'LineWidth', 1);
    plot(left, g, y, 'o', 'Color', colors(j, :), 'LineWidth', 1.2, ...
        'MarkerFaceColor', 'white', 'MarkerSize', 5);
end
xlim(left, [0, 1]);
ylim(left, [0, 4.2]);
xticks(left, [0, 0.2, 0.5, 0.75, 1]);
yticks(left, 0:1:4);
key(left, curves, s, 2);

right = panel(layout, s, '(b) Position and velocity at 2 s', 'Position (m)', ...
    'Velocity (m/s)');
% The joint Gaussian 95% contour has squared radius -2*log(0.05).
angle = linspace(0, 2 * pi, 361);
circle = sqrt(-2 * log(0.05)) * [cos(angle); sin(angle)];
prior = hand.predictedState(:, 1) + chol(hand.predictedP(:, :, 1), 'lower') * circle;
posterior = hand.state(:, 1) + chol(hand.P(:, :, 1), 'lower') * circle;
reading = xline(right, 1.6, ':', 'LineWidth', 1.2, 'Color', s.red, 'DisplayName', 'Report');
p1 = plot(right, prior(1, :), prior(2, :), '--', 'Color', s.ink, ...
    'LineWidth', 1.2, 'DisplayName', 'Prior');
p2 = plot(right, posterior(1, :), posterior(2, :), '-', 'Color', s.blue, ...
    'LineWidth', 1.3, 'DisplayName', 'Posterior');
plot(right, hand.predictedState(1, 1), hand.predictedState(2, 1), 's', ...
    'Color', s.ink, 'MarkerFaceColor', 'white', 'MarkerSize', 4.5, 'LineWidth', 1.1);
plot(right, hand.state(1, 1), hand.state(2, 1), 'o', ...
    'Color', s.blue, 'MarkerFaceColor', s.blue, 'MarkerSize', 4.7);
xlim(right, [-1.8, 3.8]);
ylim(right, [0.2, 3.8]);
xticks(right, -1:3);
yticks(right, 0.5:0.5:3.5);
key(right, [p1, p2, reading], s, 3);
end

function fig = plotGap(gap, s)
[fig, layout] = panels('A noisier sensor and three missing reports', 3.10);
left = panel(layout, s, '(a) Gains at each update', 'Time (s)', 'Effective gain');
right = panel(layout, s, '(b) Position uncertainty', 'Time (s)', ...
    'Position standard deviation (m)');
t = gap.time_s;
for ax = [left, right]
    yMax = 0.8;
    if ax == right
        yMax = 3;
    end
    patch(ax, [11.5, 14.5, 14.5, 11.5], [0, 0, yMax, yMax], ...
        [0.91, 0.93, 0.95], 'EdgeColor', 'none');
    xline(ax, 8.5, '--', 'Color', [0.47, 0.51, 0.56], 'LineWidth', 0.9);
    xlim(ax, [0.5, 22.5]);
    xticks(ax, [1, 4, 8, 12, 15, 18, 22]);
    ylim(ax, [0, yMax]);
    text(ax, 13, 0.93 * yMax, 'Gap', 'HorizontalAlignment', 'center', ...
        'FontName', s.font, 'FontSize', s.size, 'Color', s.ink);
end
yticks(left, 0:0.2:0.8);
yticks(right, 0:0.5:3);
% The scan interval is one second, so the numerical beta equals Kv.
a = trace(left, t, gap.gain(1, :), '-o', s.blue, 'K_p', 4.1);
b = trace(left, t, gap.gain(2, :), '--d', s.red, '\Delta t K_v', 4.1);
key(left, [a, b], s, 2);
c = trace(right, t, gap.priorSD_m, '--s', s.ink, 'Before update', 4.7);
d = trace(right, t, gap.posteriorSD_m, '-o', s.blue, 'After update', 3.4);
key(right, [c, d], s, 2);
end

function fig = plotErrors(replay, matched, s)
[fig, layout] = panels('Testing the motion model', 3.34);
left = panel(layout, s, '(a) Same 500 rides', 'Time (s)', 'Velocity RMSE (m/s)');
right = panel(layout, s, '(b) Model check at \sigma_a = 0.1 m/s^2', 'Time (s)', ...
    'Velocity error scale (m/s)');
t = replay.time_s;
for ax = [left, right]
    xline(ax, replay.change_s + 0.5, '--', 'Color', [0.47, 0.51, 0.56], 'LineWidth', 0.9);
    xlim(ax, [0.5, 16.5]);
    xticks(ax, [1, 4, 8, 12, 16]);
    ylim(ax, [-0.03, 0.55]);
    yticks(ax, 0:0.1:0.5);
end
labels = {'Fixed gains', '\sigma_a = 0', '\sigma_a = 0.1', '\sigma_a = 0.5'};
colors = [s.green; s.ink; s.blue; s.red];
styles = {'-.^', '--s', '-o', ':d'};
curves = gobjects(1, 4);
for j = 1:4
    curves(j) = trace(left, t, replay.velocityRMSE_mps(j, :), styles{j}, ...
        colors(j, :), labels{j}, 4.1);
    curves(j).MarkerIndices = (1 + mod(j, 2)):2:numel(t);
end
key(left, curves, s, 2);
row = 1 + find(replay.accelSD_mps2 == replay.checkSD_mps2, 1);
a = trace(right, t, replay.velocityRMSE_mps(row, :), '-o', s.blue, 'Speed change', 3.8);
b = plot(right, t, replay.velocitySD_mps(row, :), '-', 'Color', s.ink, ...
    'LineWidth', 1.3, 'DisplayName', 'Filter SD');
c = plot(right, t, matched.rmse(2, :), 'd', 'Color', s.red, 'MarkerSize', 4.5, ...
    'LineWidth', 1.0, 'DisplayName', 'Matched model');
key(right, [a, b, c], s, 2);
end

function line = trace(ax, t, y, style, color, name, markerSize)
line = plot(ax, t, y, style, 'Color', color, 'MarkerFaceColor', 'white', ...
    'LineWidth', 1.15, 'MarkerSize', markerSize, 'DisplayName', name);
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

function key(ax, lines, s, columns)
obj = legend(ax, lines, 'Location', 'southoutside', 'NumColumns', columns, ...
    'Box', 'off', 'FontName', s.font, 'FontSize', s.size, 'TextColor', s.ink);
obj.ItemTokenSize = [18, 8];
end

function exportPage(fig, png, pdf, append)
frame = annotation(fig, 'rectangle', [0.002, 0.005, 0.996, 0.990], ...
    'Color', 'white', 'FaceColor', 'none', 'LineWidth', 0.1);
removeFrame = onCleanup(@() delete(frame));
exportgraphics(fig, png, 'Resolution', 400, 'BackgroundColor', 'white');
exportgraphics(fig, pdf, 'ContentType', 'vector', 'BackgroundColor', 'white', ...
    'Append', append);
end
