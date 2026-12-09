function [summary, samples_us] = ch07_benchmark()
%CH07_BENCHMARK Time mixture reduction and subsequent density evaluation.
%   Each pass measures average microseconds per call over 100 repetitions.
%   SAMPLES_US has dimensions [pass, configuration, operation]. Operation 1
%   reduces the 49-component posterior. Operation 2 evaluates a saved result.
%   The first row is the unreduced baseline, with no threshold or reduction time.

lab = ch07_gaussian_sum_filter();
data = lab.reduction;
limits = data.summary.maxCost_nats;
x = linspace(-10, 10, 1001);
passes = 7;
n = numel(limits) + 1;
samples_us = zeros(passes, n, 2);
for k = 1:n
    timePair(data, k, x, 20);
end
for p = 1:passes
    order = circshift(1:n, p - 1);
    for k = order
        samples_us(p, k, :) = timePair(data, k, x, 100);
    end
end
original = table(NaN, numel(data.full.w), 0, ...
    'VariableNames', data.summary.Properties.VariableNames);
summary = [original; data.summary];
summary.reduce_us = median(samples_us(:, :, 1), 1).';
summary.density_us = median(samples_us(:, :, 2), 1).';
end

function times = timePair(data, k, x, repeats)
full = data.full;
if k == 1
    g = full;
    reduceTime = NaN;
else
    g = data.mixtures{k - 1};
    minWeight = data.minWeight;
    limit = data.summary.maxCost_nats(k - 1);
    start = tic;
    for j = 1:repeats
        reduced = ch07_reduce(full, minWeight, limit);
    end
    reduceTime = toc(start);
    assert(isequal(reduced, g));
end
start = tic;
for j = 1:repeats
    density = ch07_density(g, x);
end
densityTime = toc(start);
assert(all(isfinite(density)));
times = 1e6 * [reduceTime, densityTime] / repeats;
end
