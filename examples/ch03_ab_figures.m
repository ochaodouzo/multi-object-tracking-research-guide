function figures = ch03_ab_figures(lab, outputDir)
%CH03_AB_FIGURES Plot the Alpha-Beta Filter examples in reading order.
%   Call ch03_alpha_beta to prepare LAB and select the output directory.

s.ink = [0.14, 0.20, 0.25];
s.blue = [0.13, 0.34, 0.55];
s.red = [0.70, 0.22, 0.18];
s.green = [0.04, 0.43, 0.35];
s.grid = [0.86, 0.89, 0.91];
s.font = 'Times New Roman';
s.size = 9.5;

figures = gobjects(1, 3);
figures(1) = plotRides(lab.rides, s);
figures(2) = plotErrors(lab.experiment, s);
figures(3) = plotConvergence(lab.convergence, s);
if strlength(outputDir) > 0
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    names = ["ch03-two-rides", "ch03-gain-errors", "ch03-convergence"];
    pdf = fullfile(outputDir, 'ch03-alpha-beta.pdf');
    for k = 1:numel(figures)
        png = fullfile(outputDir, names(k) + ".png");
        exportPage(figures(k), png, pdf, k > 1);
    end
end
end

function fig = plotRides(rides, s)
[fig, layout] = panels('Two rides with the same first report');
left = panel(layout, s, '(a) Distance ahead of the old path', 'Reported offset (m)');
right = panel(layout, s, '(b) Velocity after correction', 'Velocity estimate (m/s)');
t = rides.time_s;
labels = {'One sensor error', 'Sustained speed change'};
styles = {'--o', '-d'};
colors = [s.blue; s.red];
lines = gobjects(1, 2);
for j = 1:2
    % Concentric markers show the shared first report and first update.
    options = {'Color', colors(j, :), 'LineWidth', 1.2, 'MarkerSize', 7.5 - 1.8 * j, ...
        'MarkerFaceColor', 'white', 'DisplayName', labels{j}};
    lines(j) = plot(left, t, rides.offset_m(j, :), styles{j}, options{:});
    plot(right, t, rides.velocity_mps(j, :), styles{j}, options{:});
end
for ax = [left, right]
    xlim(ax, [1.7, 10.3]);
    xticks(ax, 2:10);
end
ylim(left, [-0.35, 5.8]);
yticks(left, 0:5);
ylim(right, [1.91, 2.71]);
yticks(right, 2:0.2:2.6);
sharedKey(left, lines, s);
end

function fig = plotErrors(data, s)
[fig, layout] = panels('Error across 500 rides');
left = panel(layout, s, '(a) Position error', 'Position RMSE (m)');
right = panel(layout, s, '(b) Velocity error', 'Velocity RMSE (m/s)');
styles = {'--s', '-o', '-.^', ':d'};
colors = [s.ink; s.blue; s.green; s.red];
t = data.time_s;
beta = data.summary.beta;
lines = gobjects(1, numel(beta));
for ax = [left, right]
    % Place the divider between the last slow and first fast interval.
    xline(ax, data.change_s + 0.5, '--', 'Color', [0.50, 0.54, 0.57], ...
        'LineWidth', 0.9, 'HandleVisibility', 'off');
    xlim(ax, [0.5, 16.5]);
    xticks(ax, [1, 4, 8, 12, 16]);
end
for j = 1:numel(beta)
    options = {'Color', colors(j, :), 'LineWidth', 1.2, 'MarkerSize', 4.0, ...
        'MarkerFaceColor', 'white', 'MarkerIndices', (1 + mod(j, 2)):2:numel(t), ...
        'DisplayName', sprintf('\\beta = %g', beta(j))};
    lines(j) = plot(left, t, data.positionRMSE_m(j, :), styles{j}, options{:});
    plot(right, t, data.velocityRMSE_mps(j, :), styles{j}, options{:});
end
ylim(left, [0.4, 0.9]);
yticks(left, 0.4:0.1:0.9);
ylim(right, [-0.05, 0.9]);
yticks(right, 0:0.2:0.8);
sharedKey(left, lines, s);
end

function fig = plotConvergence(data, s)
[fig, layout] = panels('Decay of an initial velocity error');
left = panel(layout, s, '(a) Which gains give convergence?', 'Velocity gain \beta');
xlabel(left, 'Position gain \alpha');
right = panel(layout, s, '(b) Exact reports with \alpha = 1', 'Velocity error (m/s)');
patch(left, [0, 0, 2], [0, 4, 0], [0.88, 0.94, 0.98], ...
    'EdgeColor', s.blue, 'LineStyle', '--', 'LineWidth', 1.05, 'FaceAlpha', 1);
text(left, 0.55, 1.35, 'Errors decay', 'Color', s.ink, 'FontName', s.font, ...
    'FontSize', s.size, 'HorizontalAlignment', 'center');
xlim(left, [-0.1, 2.1]);
xticks(left, 0:0.5:2);
ylim(left, [-0.25, 4.25]);
yticks(left, 0:4);
xlim(right, [-0.3, 8.3]);
xticks(right, 0:8);
ylim(right, [-1.2, 1.2]);
yticks(right, -1:0.5:1);
styles = {'--s', '-o', ':d'};
colors = [s.ink; s.blue; s.red];
lines = gobjects(1, numel(data.beta));
for j = 1:numel(data.beta)
    beta = data.beta(j);
    style = styles{j};
    options = {'Color', colors(j, :), 'LineWidth', 1.2, 'MarkerFaceColor', 'white'};
    plot(left, data.alpha, beta, style(end), 'MarkerSize', 5.5, options{:});
    lines(j) = plot(right, data.time_s, data.error_mps(j, :), style, options{:}, ...
        'MarkerSize', 6.5 - j, 'DisplayName', sprintf('\\beta = %g', beta));
end
sharedKey(right, lines, s);
end

function [fig, layout] = panels(name)
page = [7.16, 3.05];
fig = figure('Name', name, 'NumberTitle', 'off', 'Color', 'white', ...
    'Units', 'inches', 'Position', [1, 1, page], 'PaperUnits', 'inches', ...
    'PaperSize', page, 'PaperPosition', [0, 0, page], 'PaperPositionMode', 'manual');
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
end

function ax = panel(layout, s, heading, vertical)
ax = nexttile(layout);
hold(ax, 'on');
set(ax, 'FontName', s.font, 'FontSize', s.size, 'Color', 'white', 'Box', 'on', ...
    'LineWidth', 0.65, 'TickDir', 'in', 'TickLength', [0.014, 0.014], ...
    'XColor', s.ink, 'YColor', s.ink, 'GridColor', s.grid, 'GridAlpha', 1, ...
    'LabelFontSizeMultiplier', 1, 'TitleFontSizeMultiplier', 1, 'TitleFontWeight', 'normal');
grid(ax, 'on');
xlabel(ax, 'Time (s)');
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
% Keep a small margin around the labels in both export formats.
frame = annotation(fig, 'rectangle', [0.002, 0.005, 0.996, 0.990], ...
    'Color', 'white', 'FaceColor', 'none', 'LineWidth', 0.1);
removeFrame = onCleanup(@() delete(frame));
exportgraphics(fig, png, 'Resolution', 400, 'BackgroundColor', 'white');
exportgraphics(fig, pdf, 'ContentType', 'vector', 'BackgroundColor', 'white', ...
    'Append', append);
end
