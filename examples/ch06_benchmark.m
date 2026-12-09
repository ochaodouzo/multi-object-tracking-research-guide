function [summary, samples_us] = ch06_benchmark()
%CH06_BENCHMARK Time paired single-report EKF and IEKF calls in base MATLAB.
%   Each timed pass includes prediction, correction and covariance output.
%   Exclude sample generation, diagnostics, scoring, figures and file I/O.
%   SAMPLES_US has dimensions [pass, method, distance]. Method 1 is EKF.

chapter5 = ch05_extended_kalman_filter();
cases = chapter5.coverage.cases;
n = chapter5.coverage.trials;
passes = 8;
samples_us = zeros(passes, 2, numel(cases));
for j = 1:numel(cases)
    for method = 1:2
        timePass(cases(j), 1000, method);
    end
end
% Balance both method and distance order over each group of four passes.
for k = 1:passes
    distances = [1, 2];
    if mod(k - 1, 4) >= 2
        distances = [2, 1];
    end
    order = [1, 2];
    if mod(k, 2) == 0
        order = [2, 1];
    end
    for j = distances
        for method = order
            samples_us(k, method, j) = timePass(cases(j), n, method);
        end
    end
end
typical = reshape(median(samples_us, 1), 2, []).';
summary = table(chapter5.coverage.summary.distance_m, typical(:, 1), typical(:, 2), ...
    typical(:, 2) ./ typical(:, 1), 'VariableNames', ...
    {'distance_m', 'ekf_us', 'iekf_us', 'timeRatio'});
end

function average_us = timePass(data, n, method)
Q = zeros(4);
x = data.prior;
P = data.priorP;
R = data.R;
reports = data.reports;
start = tic;
if method == 1
    for k = 1:n
        [state, covariance] = ch05_ekf_step(x, P, reports(:, k), 1, Q, R);
    end
else
    for k = 1:n
        [state, covariance] = ch06_iekf_step(x, P, reports(:, k), 1, Q, R);
    end
end
average_us = 1e6 * toc(start) / n;
assert(all(isfinite(state)) && all(isfinite(covariance), 'all'));
end
