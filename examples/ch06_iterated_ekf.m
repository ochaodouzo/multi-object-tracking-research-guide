function [lab, figures] = ch06_iterated_ekf(outputDir)
%CH06_ITERATED_EKF Explore relinearization, convergence and uncertainty.
%   LAB = ch06_iterated_ekf() returns the examples without opening figures.
%   [LAB, FIGURES] = ch06_iterated_ekf() also draws all three figures.
%   ch06_iterated_ekf('figures') exports three PNGs and one vector PDF.
%   Use ch06_benchmark separately to time the two single-report filters.

arguments
    outputDir (1, 1) string = ""
end

lab.maxIterations = 12;
lab.tolerance_m = 1e-6;
chapter5 = ch05_extended_kalman_filter();
data = chapter5.coverage;
near = data.cases(2);
lab.hand = traceReport(near, [3; pi / 4], lab.maxIterations, lab.tolerance_m);
lab.stress = traceReport(near, [0.1; 0.9 * pi], lab.maxIterations, lab.tolerance_m);
lab.trials = data.trials;
lab.seed = data.seed;
lab.nominal = [0.1:0.1:0.9, 0.95, 0.99];
for j = 1:numel(data.cases)
    lab.cases(j) = compareUpdates(data.cases(j), lab.maxIterations, ...
        lab.tolerance_m, lab.nominal);
end
lab.summary = vertcat(lab.cases.summary);
if nargout ~= 1 || strlength(outputDir) > 0
    figures = ch06_iekf_figures(lab, outputDir);
end
end

function example = traceReport(data, report, maxIterations, tolerance_m)
% The velocity is known exactly, so the objective lives in the position plane.
example.report = report;
example.R = data.R;
[x, P, info] = ch06_iekf_step(data.prior, data.priorP, report, 1, zeros(4), ...
    data.R, maxIterations, tolerance_m);
example.state = x;
example.P = P;
example.info = info;
p = info.states(1:2, :);
offset = p - data.prior(1:2);
dr = report(1) - hypot(p(1, :), p(2, :));
dtheta = report(2) - atan2(p(2, :), p(1, :));
residual = [dr; mod(dtheta + pi, 2 * pi) - pi];
cost = 0.5 * (sum(offset.^2, 1) + sum(residual .* (data.R \ residual), 1));
example.trace = table((0:info.iterations).', p(1, :).', p(2, :).', cost.', ...
    [NaN; info.step_m.'], 'VariableNames', {'iteration', 'x_m', 'y_m', 'cost', 'step_m'});
end

function result = compareUpdates(data, maxIterations, tolerance_m, nominal)
% Every column represents a new trial with the same prior. The EKF shares
% one covariance across columns. Each IEKF trial follows its own iterates.
n = size(data.reports, 2);
Q = zeros(4);
[ekf, P] = ch05_ekf_step(data.prior, data.priorP, data.reports, 1, Q, data.R);
errors = ekf(1:2, :) - data.truth_m;
squaredError = zeros(2, n);
squaredDistance = zeros(2, n);
squaredError(1, :) = sum(errors.^2, 1);
scaled = chol(P(1:2, 1:2), 'lower') \ errors;
squaredDistance(1, :) = sum(scaled.^2, 1);
iterations = zeros(1, n);
converged = false(1, n);
for k = 1:n
    [x, C, info] = ch06_iekf_step(data.prior, data.priorP, data.reports(:, k), ...
        1, Q, data.R, maxIterations, tolerance_m);
    errorXY = x(1:2) - data.truth_m(:, k);
    scaled = chol(C(1:2, 1:2), 'lower') \ errorXY;
    squaredError(2, k) = errorXY.' * errorXY;
    squaredDistance(2, k) = scaled.' * scaled;
    iterations(k) = info.iterations;
    converged(k) = info.converged;
end

% The 2-D chi-square quantile has a closed form. Keep capped trials in both scores.
result.coverage = zeros(2, numel(nominal));
for k = 1:numel(nominal)
    result.coverage(:, k) = mean(squaredDistance <= -2 * log(1 - nominal(k)), 2);
end
result.distance_m = data.prior(1);
result.iterations = iterations;
result.converged = converged;
result.squaredError = squaredError;
result.squaredDistance = squaredDistance;
result.summary = table(repmat(result.distance_m, 2, 1), ["EKF"; "IEKF"], ...
    sqrt(mean(squaredError, 2)), mean(squaredDistance <= -2 * log(0.05), 2), ...
    [1; mean(iterations)], [NaN; nnz(~converged)], 'VariableNames', ...
    {'distance_m', 'method', 'positionRMSE_m', 'coverage95', 'meanSteps', 'limitCount'});
end
