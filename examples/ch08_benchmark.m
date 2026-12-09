function [summary, samples_us] = ch08_benchmark()
%CH08_BENCHMARK Time four filters at the shared Chapter 8 baseline.
%   Generate scans before timing. The reference KF receives labelled input.
%   Each other method receives the same unlabelled report matrices. Rows
%   of SAMPLES_US are passes, and columns follow the order in SUMMARY.

c = ch08_pdaf_config();
stream = RandStream('mt19937ar', 'Seed', c.seed);
rides = 12;
scans = cell(c.scans, rides);
known = cell(c.scans, rides);
for r = 1:rides
    data = ch08_pdaf_trial(stream, c);
    scans(:, r) = data.reports(:, c.baseline);
    known(:, r) = data.known(:, c.baseline);
end

methods = ["Known"; "NNKF"; "PDAF"; "NoSpread"];
inputs = {known, scans, scans, scans};
passes = 8;
samples_us = zeros(passes, numel(methods));
for j = 1:numel(methods)
    timePass(inputs{j}, c, methods(j));
end
for p = 1:passes
    order = circshift(1:numel(methods), p - 1);
    for j = order
        samples_us(p, j) = timePass(inputs{j}, c, methods(j));
    end
end

counts = cellfun(@(z) size(z, 2), scans);
labelled = cellfun(@(z) size(z, 2), known);
average = [mean(labelled, 'all'); repmat(mean(counts, 'all'), 3, 1)];
summary = table(methods, average, median(samples_us, 1).', ...
    'VariableNames', {'method', 'reportsPerScan', 'timePerScan_us'});
end

function us = timePass(inputs, c, method)
start = tic;
for r = 1:size(inputs, 2)
    [states, covariances] = ch08_pdaf_track(inputs(:, r), c, method);
end
us = 1e6 * toc(start) / numel(inputs);
assert(all(isfinite(states), 'all') && all(isfinite(covariances), 'all'));
end
