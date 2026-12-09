function figures = ch02_figures(lab, outputDir)
%CH02_FIGURES Draw the seven figures in Fundamentals of Tracking and Filtering.
%   Call ch02_fundamentals to construct LAB. Passing a folder writes one
%   vector PDF in reading order, with a separate page for each figure.

s.ink = [0.14, 0.20, 0.25];
s.blue = [0.13, 0.34, 0.55];
s.red = [0.70, 0.22, 0.18];
s.green = [0.04, 0.43, 0.35];
s.grid = [0.86, 0.89, 0.91];
s.font = 'Times New Roman';
s.size = 9.5;

figures = gobjects(1, 7);
figures(1) = plotTrajectory(lab.trajectory, s);
figures(2) = plotTransition(s);
figures(3) = plotMotion(lab.motion, s);
figures(4) = plotProcess(lab.process, s);
figures(5) = plotSensor(lab.sensor, s);
figures(6) = plotEllipses(lab.ellipse, s);
figures(7) = plotCorrection(lab.step, lab.experiment.summary, s);
if strlength(outputDir) > 0
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    file = fullfile(outputDir, 'ch02-fundamentals.pdf');
    for k = 1:numel(figures)
        exportPage(figures(k), file, k > 1);
    end
end
end

function fig = plotTrajectory(path, s)
[fig, layout] = panels('Position reports and velocity estimates', 3.03);
ax = panel(layout, s, '(a) One cyclist, eleven scans', 'x position (m)', 'y position (m)');
plot(ax, path.true_m(1, :), path.true_m(2, :), '-', 'Color', s.blue, ...
    'LineWidth', 1.3, 'DisplayName', 'True path');
plot(ax, path.reports_m(1, :), path.reports_m(2, :), 'o', 'Color', s.red, ...
    'MarkerFaceColor', 'white', 'MarkerSize', 4.6, 'LineWidth', 1, 'DisplayName', 'Reports');
axis(ax, 'equal');
xlim(ax, [-5, 20]);
ylim(ax, [-3, 13]);
xticks(ax, -5:5:20);
yticks(ax, -2:2:12);
key(ax, s);

ax = panel(layout, s, '(b) Velocity from adjacent reports', 'Time (s)', 'x velocity (m/s)');
t = path.time_s;
speed = diff(path.reports_m(1, :)) ./ diff(t);
plot(ax, t, 2 * ones(size(t)), '-', 'Color', s.blue, 'LineWidth', 1.3, ...
    'DisplayName', 'True velocity');
plot(ax, t(2:end), speed, '--o', 'Color', s.red, 'MarkerFaceColor', 'white', ...
    'MarkerSize', 4.3, 'LineWidth', 1, 'DisplayName', 'From reports');
xlim(ax, [0, 10.4]);
xticks(ax, 0:2:10);
ylim(ax, [min(0, floor(min(speed) - 0.1)), max(4, ceil(max(speed) + 0.1))]);
key(ax, s);
end

function fig = plotTransition(s)
[fig, layout] = panels('How velocity changes position', 2.64);
ax = panel(layout, s, '(a) Position over time', 'Time (s)', 'x position (m)');
plot(ax, [1, 2, 2], [-1, -1, 1], '--', 'Color', s.red, 'LineWidth', 1);
plot(ax, 0:2, [-3, -1, 1], '-o', 'Color', s.blue, 'LineWidth', 1.3, ...
    'MarkerSize', 5, 'MarkerFaceColor', 'white');
label(ax, 1.51, -1.32, '1 s', s);
label(ax, 1.77, -0.12, '2 m', s);
ylim(ax, [-3.5, 1.5]);
yticks(ax, -3:1);
xlim(ax, [-0.1, 2.1]);
xticks(ax, 0:0.5:2);

ax = panel(layout, s, '(b) Displacement over one second', 'Time (s)', 'x velocity (m/s)');
patch(ax, [1, 2, 2, 1], [0, 0, 2, 2], [0.85, 0.92, 0.96], 'EdgeColor', 'none');
plot(ax, [1, 1, 2, 2], [0, 2, 2, 0], '--', 'LineWidth', 1, 'Color', s.red);
plot(ax, [0, 2], [2, 2], '-', 'LineWidth', 1.3, 'Color', s.blue);
label(ax, 1.5, 1.03, 'Area = 2 m', s);
xlim(ax, [-0.1, 2.1]);
xticks(ax, 0:0.5:2);
ylim(ax, [0, 2.5]);
yticks(ax, 0:0.5:2.5);
end

function fig = plotMotion(motion, s)
[fig, layout] = panels('Three motion models', 3.03);
xy = panel(layout, s, '(a) A common starting state', 'x position (m)', 'y position (m)');
angle = panel(layout, s, '(b) Change in heading', 'Time (s)', 'Heading (deg)');
colors = [s.blue; s.red; s.green];
styles = {'-o', '--s', '-.d'};
names = {'CV', 'CA', 'CT'};
for j = 1:3
    options = {'Color', colors(j, :), 'LineWidth', 1.25, 'MarkerSize', 4, ...
        'MarkerFaceColor', 'white', 'DisplayName', names{j}, ...
        'MarkerIndices', find(mod(motion.time_s, 1) == 0)};
    plot(xy, motion.x_m(j, :), motion.y_m(j, :), styles{j}, options{:});
    plot(angle, motion.time_s, motion.heading_deg(j, :), styles{j}, options{:});
end
axis(xy, 'equal');
xlim(xy, [-0.6, 12.6]);
ylim(xy, [-0.65, 9.65]);
xticks(xy, 0:2:12);
yticks(xy, 0:2:8);
xlim(angle, [-0.2, 6.2]);
xticks(angle, 0:6);
ylim(angle, [-5, 95]);
yticks(angle, 0:15:90);
legendHandle = key(xy, s);
legendHandle.Layout.Tile = 'south';
end

function fig = plotProcess(process, s)
[fig, layout] = panels('Motion uncertainty accumulates', 2.97);
t = process.time_s;
for j = 1:2
    heading = sprintf('(%c) Acceleration SD = %g m/s²', 'a' + j - 1, process.accelSD_mps2(j));
    ax = panel(layout, s, heading, 'Time (s)', 'Position deviation (m)');
    traces = plot(ax, t, process.error_m(:, :, j).', 'Color', [0.42, 0.59, 0.72], ...
        'LineWidth', 0.7);
    bound = 1.95996398454 * process.sd_m(j, :);
    limits = plot(ax, t, [bound; -bound].', '--', 'Color', s.red, 'LineWidth', 1.15);
    xlim(ax, [0, 10]);
    xticks(ax, 0:2:10);
    ylim(ax, [-10, 10]);
    yticks(ax, -10:5:10);
    if j == 1
        set(traces(1), 'DisplayName', 'Sample path');
        set(limits(1), 'DisplayName', 'Pointwise 95% limits');
        legendHandle = key(ax, s, [traces(1), limits(1)]);
        legendHandle.Layout.Tile = 'south';
    end
end
end

function fig = plotSensor(sensor, s)
[fig, layout] = panels('Repeated measurements at one position', 3.3);
for j = 1:2
    heading = sprintf('(%c) Sensor SD = %g m', 'a' + j - 1, sensor.sigma_m(j));
    ax = panel(layout, s, heading, 'Reported x (m)', 'Reported y (m)');
    plot(ax, sensor.reports_m(1, :, j), sensor.reports_m(2, :, j), 'o', ...
        'Color', s.blue, 'MarkerSize', 2.8, 'LineWidth', 0.55, 'DisplayName', 'Report');
    plot(ax, sensor.position_m(1), sensor.position_m(2), 'd', 'MarkerSize', 6.5, ...
        'LineWidth', 1.1, 'Color', s.ink, 'MarkerFaceColor', [0.98, 0.77, 0.35], ...
        'DisplayName', 'True position');
    axis(ax, 'equal');
    xlim(ax, [-3.5, 5.5]);
    ylim(ax, [-2.5, 6.5]);
    xticks(ax, -3:2:5);
    yticks(ax, -2:2:6);
    if j == 1
        legendHandle = key(ax, s);
        legendHandle.Layout.Tile = 'south';
    end
end
end

function fig = plotEllipses(region, s)
[fig, layout] = panels('Covariance and probability ellipses', 2.97);
headings = {'(a) Uncorrelated errors', '(b) Correlation = 0.75'};
for j = 1:2
    ax = panel(layout, s, headings{j}, 'x error (m)', 'y error (m)');
    cloud = region.samples_m(:, :, j);
    inside = region.inside(j, :);
    plot(ax, cloud(1, inside), cloud(2, inside), '.', 'Color', [0.36, 0.51, 0.63], ...
        'MarkerSize', 5, 'DisplayName', 'Inside');
    plot(ax, cloud(1, ~inside), cloud(2, ~inside), 'x', 'Color', s.red, ...
        'MarkerSize', 4, 'LineWidth', 0.85, 'DisplayName', 'Outside');
    plot(ax, region.contour_m(1, :, j), region.contour_m(2, :, j), '-', ...
        'Color', s.blue, 'LineWidth', 1.25, 'DisplayName', '95% boundary');
    axis(ax, 'equal');
    xlim(ax, [-6.5, 6.5]);
    ylim(ax, [-4.6, 4.6]);
    xticks(ax, -6:2:6);
    yticks(ax, -4:2:4);
    if j == 1
        legendHandle = key(ax, s);
        legendHandle.Layout.Tile = 'south';
    end
end
end

function fig = plotCorrection(step, summary, s)
[fig, layout] = panels('Position correction and its cost', 3.02);
g = summary.gain;
ax = panel(layout, s, '(a) One report at 2 s', 'Position gain', 'Position (m)');
p = ch02_correct(step.prediction_m, step.report_m, g);
plot(ax, g, p, '-', 'Color', s.blue, 'LineWidth', 1.35, 'DisplayName', 'Corrected');
plot(ax, [0, step.gain, step.gain], [step.corrected_m, step.corrected_m, 0.95], ...
    ':', 'Color', s.ink, 'HandleVisibility', 'off');
plot(ax, step.gain, step.corrected_m, 'o', 'MarkerSize', 5, 'Color', s.red, ...
    'MarkerFaceColor', 'white', 'LineWidth', 1.1, 'DisplayName', 'Halfway');
label(ax, 0.72, 1.58, 'Report', s);
label(ax, 0.32, 1.03, 'Prediction', s);
xlim(ax, [0, 1]);
xticks(ax, 0:0.25:1);
ylim(ax, [0.95, 1.65]);
yticks(ax, 1:0.1:1.6);
key(ax, s);

ax = panel(layout, s, '(b) Error across 500 trials', 'Position gain', 'Position RMSE (m)');
plot(ax, g, summary.steadyRMSE_m, '-o', 'Color', s.blue, 'LineWidth', 1.2, ...
    'MarkerIndices', 1:5:numel(g), 'MarkerSize', 4.1, 'MarkerFaceColor', 'white', ...
    'DisplayName', 'Before speedup');
plot(ax, g, summary.changedRMSE_m, '--d', 'Color', s.red, 'LineWidth', 1.2, ...
    'MarkerIndices', 1:5:numel(g), 'MarkerSize', 4.1, 'MarkerFaceColor', 'white', ...
    'DisplayName', 'After speedup');
xlim(ax, [-0.025, 1.025]);
xticks(ax, 0:0.25:1);
ylim(ax, [-0.08, 2.7]);
yticks(ax, 0:0.5:2.5);
key(ax, s);
end

function [fig, layout] = panels(name, heightInches)
page = [7.16, heightInches];
fig = figure('Name', name, 'NumberTitle', 'off', 'Color', 'white', ...
    'Units', 'inches', 'Position', [1, 1, page], 'PaperUnits', 'inches', ...
    'PaperSize', page, 'PaperPosition', [0, 0, page], 'PaperPositionMode', 'manual');
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
end

function ax = panel(layout, s, heading, horizontal, vertical)
ax = nexttile(layout);
hold(ax, 'on');
set(ax, 'FontName', s.font, 'FontSize', s.size, 'Box', 'on', 'Color', 'white', ...
    'LineWidth', 0.65, 'TickDir', 'in', 'TickLength', [0.014, 0.014], ...
    'XColor', s.ink, 'YColor', s.ink, 'GridColor', s.grid, 'GridAlpha', 1, ...
    'LabelFontSizeMultiplier', 1, 'TitleFontSizeMultiplier', 1, 'TitleFontWeight', 'normal');
grid(ax, 'on');
xlabel(ax, horizontal);
ylabel(ax, vertical);
title(ax, heading, 'Color', s.ink, 'Interpreter', 'none');
end

function object = key(ax, s, handles)
if nargin < 3
    handles = flipud(findobj(ax, 'Type', 'line', 'HandleVisibility', 'on'));
end
object = legend(ax, handles, 'Location', 'southoutside', 'Orientation', 'horizontal', ...
    'Box', 'off', 'FontName', s.font, 'FontSize', s.size, ...
    'Interpreter', 'none', 'TextColor', s.ink);
object.ItemTokenSize = [18, 8];
end

function label(ax, x, y, str, s)
text(ax, x, y, str, 'FontName', s.font, 'FontSize', s.size, ...
    'HorizontalAlignment', 'center', 'Color', s.ink, 'Interpreter', 'none');
end

function exportPage(fig, file, append)
% Fix the margin so that MATLAB's content cropping preserves the labels.
frame = annotation(fig, 'rectangle', [0.002, 0.005, 0.996, 0.990], ...
    'Color', 'white', 'FaceColor', 'none', 'LineWidth', 0.1);
removeFrame = onCleanup(@() delete(frame));
exportgraphics(fig, file, 'ContentType', 'vector', 'BackgroundColor', 'white', ...
    'Append', append);
end
