function figures = ch07_gsf_figures(lab, outputDir)
%CH07_GSF_FIGURES Plot the three experiments in Chapter 7.
%   Call ch07_gaussian_sum_filter to prepare LAB and choose the export folder.

s.ink = [0.14, 0.20, 0.25];
s.blue = [0.10, 0.34, 0.61];
s.red = [0.73, 0.20, 0.15];
s.grid = [0.86, 0.89, 0.91];
s.font = 'Times New Roman';
s.size = 9.5;
figures = gobjects(1, 3);
figures(1) = plotLinear(lab.linear, s);
figures(2) = plotRange(lab.range, s);
figures(3) = plotReduction(lab.reduction, s);
if strlength(outputDir) > 0
    if ~isfolder(outputDir)
        mkdir(outputDir);
    end
    names = ["ch07-priors", "ch07-range", "ch07-reduction"];
    pdf = fullfile(outputDir, 'ch07-gaussian-sum-filter.pdf');
    for k = 1:numel(figures)
        exportPage(figures(k), fullfile(outputDir, names(k) + ".png"), pdf, k > 1);
    end
end
end

function fig = plotLinear(data, s)
[fig, layout] = panels('Two priors with equal moments', 3.1);
left = panel(layout, s, '(a) Prior densities', 'Position (m)', 'Density (1/m)');
right = panel(layout, s, '(b) After a position report', 'Position (m)', 'Density (1/m)');
x = -8:0.01:8;
h1 = plot(left, x, ch07_density(data.matched, x), '--', 'Color', s.blue, ...
    'LineWidth', 1.35, 'DisplayName', 'Single Gaussian');
h2 = plot(left, x, ch07_density(data.prior, x), '-', 'Color', s.red, ...
    'LineWidth', 1.35, 'DisplayName', 'Gaussian sum');
xlim(left, [-8, 8]);
xticks(left, -8:2:8);
ylim(left, [0, 0.45]);
yticks(left, 0:0.1:0.4);
plot(right, x, ch07_density(data.single, x), '--', 'LineWidth', 1.35, 'Color', s.blue);
plot(right, x, ch07_density(data.post, x), '-', 'LineWidth', 1.35, 'Color', s.red);
xline(right, data.z, ':', 'Color', s.ink, 'LineWidth', 1.1);
text(right, 0.75, 0.71, 'z = 1 m', 'HorizontalAlignment', 'right', ...
    'Color', s.ink, 'FontName', s.font, 'FontSize', s.size);
xlim(right, [-4, 5]);
xticks(right, -4:1:5);
ylim(right, [0, 0.97]);
yticks(right, 0:0.2:0.8);
sharedKey(left, [h1, h2], s);
end

function fig = plotRange(data, s)
[fig, layout] = panels('A sensor that reports distance only', 3.1);
titles = ["(a) Range report of 5 m", "(b) Range report of 0.5 m"];
bounds = [7, 2.5];
spacing = [125, 50];
for j = 1:2
    ax = panel(layout, s, titles(j), 'Position (m)', 'Density (1/m)');
    d = data(j);
    inside = abs(d.x) <= bounds(j);
    x = d.x(inside);
    reference = d.reference(inside);
    h1 = plot(ax, x, ch07_density(d.ekf, x), '--', 'Color', s.blue, ...
        'LineWidth', 1.35, 'DisplayName', 'EKF and IEKF');
    h2 = plot(ax, x, ch07_density(d.gsf, x), '-', 'Color', s.red, ...
        'LineWidth', 1.35, 'DisplayName', 'Gaussian sum');
    % Sample the independent grid so that coincident curves remain visible.
    index = 1:spacing(j):numel(x);
    index = index(reference(index) > 0.004);
    h3 = plot(ax, x(index), reference(index), 'o', 'Color', s.ink, ...
        'LineWidth', 0.85, 'MarkerSize', 3.8, 'DisplayName', 'Grid reference');
    xlim(ax, [-bounds(j), bounds(j)]);
    ylim(ax, [0, 0.87]);
    yticks(ax, 0:0.2:0.8);
    if j == 1
        xticks(ax, -6:2:6);
        sharedKey(ax, [h1, h2, h3], s);
    else
        xticks(ax, -2:1:2);
    end
end
end

function fig = plotReduction(data, s)
[fig, layout] = panels('Compression of a two-mode posterior', 3.1);
left = panel(layout, s, '(a) Density after merging', 'Position (m)', 'Density (1/m)');
right = panel(layout, s, '(b) Error after reduction', ...
    'Components retained', 'Total variation distance');
x = -10:0.01:10;
two = data.mixtures{data.summary.components == 2};
one = data.mixtures{data.summary.components == 1};
h1 = plot(left, x, ch07_density(two, x), '-', 'Color', s.red, ...
    'LineWidth', 1.35, 'DisplayName', 'Two components');
h2 = plot(left, x, ch07_density(one, x), '--', 'Color', s.blue, ...
    'LineWidth', 1.35, 'DisplayName', 'One component');
points = [-6.5:0.25:-3.5, 3.5:0.25:6.5];
h3 = plot(left, points, ch07_density(data.full, points), 'o', 'Color', s.ink, ...
    'LineWidth', 0.85, 'MarkerSize', 3.8, 'DisplayName', 'Original sum');
xlim(left, [-10, 10]);
xticks(left, -10:5:10);
ylim(left, [0, 0.51]);
yticks(left, 0:0.1:0.5);
set(right, 'YScale', 'log', 'YMinorGrid', 'off');
n = height(data.summary);
plot(right, 1:n, data.summary.TV, '-o', 'Color', s.ink, ...
    'LineWidth', 1.15, 'MarkerSize', 4.5, 'MarkerFaceColor', 'white');
plot(right, n - 1, data.summary.TV(end - 1), 'd', 'Color', s.red, ...
    'MarkerSize', 5.5, 'MarkerFaceColor', s.red);
plot(right, n, data.summary.TV(end), 's', 'Color', s.blue, ...
    'MarkerSize', 5, 'MarkerFaceColor', s.blue);
xlim(right, [0.6, n + 0.4]);
xticks(right, 1:n);
xticklabels(right, string(data.summary.components));
ylim(right, [1e-10, 3]);
yticks(right, 10.^(-10:2:0));
sharedKey(left, [h3, h1, h2], s);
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
