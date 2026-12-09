function [lab, figures] = ch07_gaussian_sum_filter(outputDir)
%CH07_GAUSSIAN_SUM_FILTER Run three scalar Gaussian sum experiments.
%   LAB = ch07_gaussian_sum_filter() computes the results without figures.
%   [LAB, FIGURES] = ch07_gaussian_sum_filter() also draws three figures.
%   ch07_gaussian_sum_filter('figures') exports PNG files and a vector PDF.
%   Run ch07_benchmark separately to measure machine-dependent timings.

arguments
    outputDir (1, 1) string = ""
end

lab.linear = comparePriors();
lab.range(1) = compareRange(5);
lab.range(2) = compareRange(0.5);
lab.reduction = compareReductions(lab.range(1).gsf);
if nargout ~= 1 || strlength(outputDir) > 0
    figures = ch07_gsf_figures(lab, outputDir);
end
end

function data = comparePriors()
data.prior = ch07_mixture([0.5, 0.5], [-3, 3], [0.25, 0.25]);
[m, P] = ch07_moments(data.prior);
data.matched = ch07_mixture(1, m, P);
data.z = 1;
data.R = 1;
[data.post, data.info] = ch07_gsf_step(data.prior, data.z, 1, 0, data.R);
data.single = ch07_gsf_step(data.matched, data.z, 1, 0, data.R);
[meanSum, varSum] = ch07_moments(data.post);
data.summary = table(["Single Gaussian"; "Gaussian sum"], ...
    [data.single.m; meanSum], [data.single.P; varSum], ...
    'VariableNames', {'prior', 'mean_m', 'variance_m2'});
end

function data = compareRange(z)
% A nonzero prior mean gives the single EKF a well-defined derivative.
data.prior = ch07_mixture(1, 0.5, 16);
data.R = 0.5^2;
data.z = z;
data.ekf = ch07_gsf_step(data.prior, z, 1, 0, data.R, 'range');
[data.iekf, data.steps] = iteratedRange(data.prior, z, data.R);

% Approximate the same prior by quadrature over a Gaussian center variable.
% The split is fixed before seeing z. The centers are all off the cusp.
offsets = -24:24;
within = 1;
between = data.prior.P - within;
w = exp(-0.5 * offsets.^2 / between);
data.split = ch07_mixture(w, data.prior.m + offsets, within * ones(size(w)));
data.gsf = ch07_gsf_step(data.split, z, 1, 0, data.R, 'range');

% This independent reference uses the actual absolute value at every node.
x = -32:0.002:32;
priorDensity = ch07_density(data.prior, x);
joint = priorDensity .* exp(-0.5 * (z - abs(x)).^2 / data.R);
reference = joint / trapz(x, joint);
data.x = x;
data.reference = reference;
data.priorTV = 0.5 * trapz(x, abs(priorDensity - ch07_density(data.split, x)));
curves = [reference; ch07_density(data.ekf, x); ch07_density(data.iekf, x); ...
    ch07_density(data.gsf, x)];
left = x <= 0;
probLeft = trapz(x(left), curves(:, left), 2);
meanX = trapz(x, x .* curves, 2);
tv = 0.5 * trapz(x, abs(curves - reference), 2);
data.summary = table(["Grid"; "EKF"; "IEKF"; "GSF"], probLeft, meanX, tv, ...
    'VariableNames', {'method', 'probLeft', 'mean_m', 'TV'});
end

function [g, steps] = iteratedRange(prior, z, R)
% Chapter 6 in one dimension. Keep the prediction fixed on every iteration.
u = prior.m;
for steps = 1:12
    if u == 0
        error('ch07:Origin', 'The derivative of abs(x) is undefined at zero.');
    end
    H = sign(u);
    adjusted = z - abs(u) + H * (u - prior.m);
    K = prior.P * H / (H^2 * prior.P + R);
    candidate = prior.m + K * adjusted;
    if abs(candidate - u) <= 1e-10
        break
    end
    u = candidate;
end
P = (1 - K * H)^2 * prior.P + K^2 * R;
g = ch07_mixture(1, candidate, P);
end

function data = compareReductions(full)
% Compare every reduced density to the same unreduced posterior.
data.full = full;
data.minWeight = 1e-8;
limits = [0; 1e-5; 1e-3; 1e-2; 0.05; 3];
x = -40:0.002:40;
baseline = ch07_density(full, x);
count = zeros(size(limits));
tv = zeros(size(limits));
data.mixtures = cell(size(limits));
data.diagnostics = cell(size(limits));
for k = 1:numel(limits)
    [g, info] = ch07_reduce(full, data.minWeight, limits(k));
    data.mixtures{k} = g;
    data.diagnostics{k} = info;
    count(k) = numel(g.w);
    tv(k) = 0.5 * trapz(x, abs(ch07_density(g, x) - baseline));
end
data.summary = table(limits, count, tv, ...
    'VariableNames', {'maxCost_nats', 'components', 'TV'});
end
