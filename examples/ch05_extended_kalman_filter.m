function [lab, figures] = ch05_extended_kalman_filter(outputDir)
%CH05_EXTENDED_KALMAN_FILTER Explore a nonlinear position sensor in 2-D.
%   LAB = ch05_extended_kalman_filter() returns all numerical results.
%   [LAB, FIGURES] = ch05_extended_kalman_filter() also opens three plots.
%   ch05_extended_kalman_filter('figures') saves three PNGs and a vector PDF.
%   The lab uses base MATLAB and local random streams.

arguments
    outputDir (1, 1) string = ""
end

lab.hand = oneScan();
lab.tangent = tangentExample(lab.hand.step);
lab.ride = crossingRide();
lab.coverage = checkCoverage();

if nargout ~= 1 || strlength(outputDir) > 0
    figures = ch05_ekf_figures(lab, outputDir);
end
end

function hand = oneScan()
hand.initial = [2; 4; 1; 0];
hand.initialP = 0.5 * eye(4);
hand.R = diag([1, 0.1^2]);
hand.report = [5.4; atan2(4, 3) + 0.05];
[hand.state, hand.P, hand.step] = ch05_ekf_step(hand.initial, hand.initialP, ...
    hand.report, 1, zeros(4), hand.R);
end

function curve = tangentExample(step)
% Move sideways along the tangent at (3,4), keeping the reference fixed.
d = linspace(-5, 5, 201);
direction = [-0.8; 0.6; 0; 0];
points = step.predictedState + direction * d;
curve.offset_m = d;
curve.exact = [hypot(points(1, :), points(2, :)); atan2(points(2, :), points(1, :))];
curve.linear = step.predictedReport + (step.H * direction) * d;
curve.reference = step.predictedReport;
end

function ride = crossingRide()
% The cyclist passes the negative x-axis. Fix one reading on the other
% side of the angle boundary to make the wrapping example reproducible.
ride.seed = 17;
stream = RandStream('mt19937ar', 'Seed', ride.seed);
ride.time_s = 1:20;
ride.dt = 1;
ride.initial = [-29.5; 10; 0.9; -0.9];
ride.initialP = diag([1, 1, 0.2^2, 0.2^2]);
G = [0.5 * eye(2); eye(2)];
ride.Q = 0.05^2 * (G * G.');
ride.R = diag([0.35^2, deg2rad(1.5)^2]);
t = ride.time_s;
ride.truth_m = [-30 + t; 10.5 - t];
ideal = [hypot(ride.truth_m(1, :), ride.truth_m(2, :)); ...
    atan2(ride.truth_m(2, :), ride.truth_m(1, :))];
ride.reports = ideal + chol(ride.R, 'lower') * randn(stream, 2, numel(t));
ride.reports(2, :) = mod(ride.reports(2, :) + pi, 2 * pi) - pi;
ride.demoScan = 10;
ride.reports(2, ride.demoScan) = deg2rad(-179);

x = ride.initial;
P = ride.initialP;
ride.state = zeros(4, numel(t));
ride.P = zeros(4, 4, numel(t));
ride.predicted = zeros(2, numel(t));
ride.innovation = zeros(2, numel(t));
for k = 1:numel(t)
    z = ride.reports(:, k);
    [x, P, step] = ch05_ekf_step(x, P, z, ride.dt, ride.Q, ride.R);
    ride.state(:, k) = x;
    ride.P(:, :, k) = P;
    ride.predicted(:, k) = step.predictedReport;
    ride.innovation(:, k) = step.innovation;
    if k == ride.demoScan
        % Counterfactual for this scan only. Never feed it back to the track.
        raw = z - step.predictedReport;
        ride.unwrappedState = step.predictedState + step.K * raw;
    end
end
ride.rawAngle_rad = ride.reports(2, :) - ride.predicted(2, :);
end

function coverage = checkCoverage()
% Independent one-scan trials. Only the distance of the prior mean changes.
coverage.trials = 10000;
coverage.seed = 42;
stream = RandStream('mt19937ar', 'Seed', coverage.seed);
offsets = randn(stream, 2, coverage.trials);
R = diag([0.2^2, deg2rad(2)^2]);
noise = chol(R, 'lower') * randn(stream, 2, coverage.trials);
initialP = diag([1, 1, 0, 0]);
distance = [30; 3];
coverage.threshold = -2 * log(0.05);
fraction = zeros(2, 1);
predictedRMS = zeros(2, 1);
observedRMS = zeros(2, 1);
coverage.negativeRanges = zeros(2, 1);
coverage.coverageGivenNonnegative = zeros(2, 1);
for j = 1:2
    prior = [distance(j); 0; 0; 0];
    truth = prior(1:2) + offsets;
    reports = [hypot(truth(1, :), truth(2, :)); atan2(truth(2, :), truth(1, :))] + noise;
    reports(2, :) = mod(reports(2, :) + pi, 2 * pi) - pi;
    % Chapter 6 replays these exact trials. Truth is used only for scoring.
    coverage.cases(j) = struct('prior', prior, 'priorP', initialP, 'R', R, ...
        'reports', reports, 'truth_m', truth);
    [estimate, P] = ch05_ekf_step(prior, initialP, reports, 1, zeros(4), R);
    C = P(1:2, 1:2);
    errors = estimate(1:2, :) - truth;
    scaled = chol(C, 'lower') \ errors;
    inside = sum(scaled.^2, 1) <= coverage.threshold;
    fraction(j) = mean(inside);
    % A Gaussian range error is unbounded. Keep the model intact and
    % report how much the result changes if negative readings are excluded.
    nonnegative = reports(1, :) >= 0;
    coverage.negativeRanges(j) = nnz(~nonnegative);
    coverage.coverageGivenNonnegative(j) = mean(inside(nonnegative));
    predictedRMS(j) = sqrt(trace(C));
    observedRMS(j) = sqrt(mean(sum(errors.^2, 1)));
    coverage.positionP(:, :, j) = C;
    coverage.errors_m(:, :, j) = errors(:, 1:400);
    coverage.inside(j, :) = inside(1:400);
end
coverage.summary = table(distance, predictedRMS, observedRMS, fraction, ...
    'VariableNames', {'distance_m', 'predictedRMS_m', 'observedRMS_m', 'coverage95'});
end
