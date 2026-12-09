function figures = ch05_ekf_figures(lab, outputDir)
%CH05_EKF_FIGURES Plot the nonlinear sensor, angle residuals and coverage.
%   Call ch05_extended_kalman_filter to prepare LAB and specify outputDir.

s.ink = [0.14, 0.20, 0.25];
s.blue = [0.13, 0.34, 0.55];
s.red = [0.70, 0.22, 0.18];
s.grid = [0.86, 0.89, 0.91];
s.font = 'Times New Roman';
s.size = 9.5;
figures = gobjects(1, 3);
figures(1) = plotTangent(lab.tangent, s);
figures(2) = plotRide(lab.ride, s);
figures(3) = plotCoverage(lab.coverage, s);
if strlength(outputDir) > 0
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    names = ["ch05-linearization", "ch05-bearing-wrap", "ch05-coverage"];
    pdf = fullfile(outputDir, 'ch05-extended-kalman-filter.pdf');
    for k = 1:numel(figures)
        png = fullfile(outputDir, names(k) + ".png");
        exportPage(figures(k), png, pdf, k > 1);
    end
end
end

function fig = plotTangent(curve, s)
[fig, layout] = panels('The exact sensor and its first-order approximation', 3.08);
d = curve.offset_m;
exact = curve.exact;
linear = curve.linear;
exact(2, :) = rad2deg(exact(2, :) - curve.reference(2));
linear(2, :) = rad2deg(linear(2, :) - curve.reference(2));
headings = {'(a) Range', '(b) Change in bearing'};
units = {'Range (m)', 'Bearing change (deg)'};
for j = 1:2
    ax = panel(layout, s, headings{j}, 'Tangential displacement (m)', units{j});
    a = plot(ax, d, exact(j, :), '-', 'Color', s.blue, ...
        'LineWidth', 1.4, 'DisplayName', 'Exact sensor model');
    b = plot(ax, d, linear(j, :), '--', 'Color', s.red, ...
        'LineWidth', 1.25, 'DisplayName', 'First-order approximation');
    c = plot(ax, 0, exact(j, d == 0), 'o', 'Color', s.ink, ...
        'MarkerFaceColor', 'white', 'MarkerSize', 5, 'LineWidth', 1.1, ...
        'DisplayName', 'Expansion point');
    xlim(ax, [-5, 5]);
    xticks(ax, -4:2:4);
    if j == 1
        ylim(ax, [4.8, 7.3]);
        yticks(ax, 5:0.5:7);
        sharedKey(ax, [a, b, c], s);
    else
        ylim(ax, [-65, 65]);
        yticks(ax, -60:20:60);
    end
end
end

function fig = plotRide(ride, s)
[fig, layout] = panels('Crossing the bearing boundary', 3.35);
ax = panel(layout, s, '(a) Cyclist crossing the negative x-axis', ...
    'x position (m)', 'y position (m)');
% Convert reports only for this plot. The update uses polar observations.
[x, y] = pol2cart(ride.reports(2, :), ride.reports(1, :));
yline(ax, 0, ':', 'Color', s.ink, 'LineWidth', 0.9);
a = plot(ax, ride.truth_m(1, :), ride.truth_m(2, :), '--', 'Color', s.ink, ...
    'LineWidth', 1.3, 'DisplayName', 'True path');
b = plot(ax, x, y, 'o', 'Color', s.red, 'MarkerSize', 4.6, 'LineWidth', 0.9, ...
    'DisplayName', 'Report');
c = plot(ax, ride.state(1, :), ride.state(2, :), '-', 'Color', s.blue, ...
    'LineWidth', 1.15, 'Marker', '.', 'MarkerSize', 7, 'DisplayName', 'EKF estimate');
axis(ax, 'equal');
xlim(ax, [-31, -9]);
ylim(ax, [-11, 11]);
xticks(ax, -30:5:-10);
yticks(ax, -10:5:10);

right = panel(layout, s, '(b) Innovation after wrapping', 'Time (s)', ...
    'Bearing innovation (deg)');
angle = rad2deg(ride.innovation(2, :));
yline(right, 0, ':', 'Color', s.ink, 'LineWidth', 0.9);
plot(right, ride.time_s, angle, '-o', 'LineWidth', 1.1, 'Color', s.blue, ...
    'MarkerFaceColor', 'white', 'MarkerSize', 4);
k = ride.demoScan;
d = plot(right, ride.time_s(k), angle(k), 'd', 'Color', s.red, ...
    'MarkerSize', 6, 'MarkerFaceColor', 'white', 'LineWidth', 1.25, ...
    'DisplayName', sprintf('Scan %d', k));
text(right, ride.time_s(k), angle(k) + 0.7, sprintf('%+.2f°', angle(k)), ...
    'FontName', s.font, 'FontSize', s.size, 'HorizontalAlignment', 'center', ...
    'Color', s.red);
xlim(right, [0.4, 20.6]);
ylim(right, [-3.8, 3.8]);
xticks(right, [1, 5, 10, 15, 20]);
yticks(right, -3:3);
key = legend(ax, [a, b, c], 'Orientation', 'horizontal', 'Box', 'off', ...
    'FontName', s.font, 'FontSize', s.size, 'TextColor', s.ink);
key.ItemTokenSize = [17, 8];
key.Location = 'southoutside';
key = legend(right, d, 'Location', 'southoutside', 'Box', 'off', ...
    'FontName', s.font, 'FontSize', s.size, 'TextColor', s.ink);
key.ItemTokenSize = [17, 8];
end

function fig = plotCoverage(data, s)
[fig, layout] = panels('How often does the position ellipse cover the truth?', 3.62);
angle = linspace(0, 2 * pi, 361);
circle = sqrt(data.threshold) * [cos(angle); sin(angle)];
for j = 1:2
    heading = sprintf('(%c) %g m, %.2f%% coverage', 'a' + j - 1, ...
        data.summary.distance_m(j), 100 * data.summary.coverage95(j));
    ax = panel(layout, s, heading, 'x error (m)', 'y error (m)');
    errors = data.errors_m(:, :, j);
    inside = data.inside(j, :);
    ellipse = chol(data.positionP(:, :, j), 'lower') * circle;
    a = plot(ax, errors(1, inside), errors(2, inside), '.', 'MarkerSize', 4.5, ...
        'Color', [0.36, 0.54, 0.69], 'DisplayName', 'Inside');
    b = plot(ax, errors(1, ~inside), errors(2, ~inside), 'x', 'Color', s.red, ...
        'MarkerSize', 3.5, 'LineWidth', 0.7, 'DisplayName', 'Outside');
    c = plot(ax, ellipse(1, :), ellipse(2, :), '-', 'Color', s.ink, ...
        'LineWidth', 1.2, 'DisplayName', 'Nominal 95% ellipse');
    axis(ax, 'equal');
    xlim(ax, [-2.7, 2.7]);
    ylim(ax, [-3.3, 3.3]);
    xticks(ax, -2:2);
    yticks(ax, -3:3);
    if j == 1
        sharedKey(ax, [a, b, c], s);
    end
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
