function tests = test_ch06_iterated_ekf
%TEST_CH06_ITERATED_EKF Verify the one-report iteration and paired experiments.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'examples')));
testCase.TestData.lab = ch06_iterated_ekf();
end

function testFirstIterationIsEKF(testCase)
chapter5 = ch05_extended_kalman_filter();
ride = chapter5.ride;
x = ride.initial;
P = ride.initialP;
for k = 1:numel(ride.time_s)
    [x, P, info] = ch06_iekf_step(x, P, ride.reports(:, k), ride.dt, ...
        ride.Q, ride.R, 1);
    verifyEqual(testCase, x, ride.state(:, k), 'AbsTol', 1e-12);
    verifyEqual(testCase, P, ride.P(:, :, k), 'AbsTol', 1e-12);
    verifyEqual(testCase, info.iterations, 1);
end
end

function testOneReportOnly(testCase)
% On the positive x-axis the range update is a scalar linear correction.
% A second linearization must leave its mean and variance unchanged.
P0 = diag([1, 1, 0, 0]);
[x, P, info] = ch06_iekf_step([3; 0; 0; 0], P0, [4; 0], 1, zeros(4), ...
    diag([0.2^2, 0.1^2]));
verifyEqual(testCase, info.iterations, 2);
verifyEqual(testCase, x(1), 3 + 1 / 1.04, 'AbsTol', 1e-13);
verifyEqual(testCase, P(1, 1), 0.04 / 1.04, 'AbsTol', 1e-13);
verifyEqual(testCase, info.adjusted(1, :), [1, 1], 'AbsTol', 1e-13);
end

function testHandIterations(testCase)
hand = testCase.TestData.lab.hand;
verifyEqual(testCase, hand.info.states(1:2, 2:3), ...
    [3, 2.08333705326209; 2.33063620426023, 2.16876107511655], 'AbsTol', 1e-11);
verifyEqual(testCase, hand.info.adjusted(:, 2), [0.630911531388703; 0.609392543040788], ...
    'AbsTol', 1e-12);
verifyTrue(testCase, hand.info.converged);
verifyEqual(testCase, hand.info.status, "tolerance");
verifyEqual(testCase, hand.info.iterations, 6);
verifyLessThan(testCase, hand.info.step_m(end), 1e-6);
verifyGreaterThan(testCase, hand.info.step_m(end - 1), 1e-6);
end

function testIndependentPolarSolution(testCase)
% Minimize the hand objective over range at fixed angle. Find the remaining
% angular stationary point in the first quadrant without using the EKF.
hand = testCase.TestData.lab.hand;
r = @(a) (hand.report(1) + 3 * hand.R(1, 1) * cos(a)) / (1 + hand.R(1, 1));
slope = @(a) 3 * r(a) * sin(a) + (a - hand.report(2)) / hand.R(2, 2);
theta = fzero(slope, [0, hand.report(2)]);
position = r(theta) * [cos(theta); sin(theta)];
verifyEqual(testCase, hand.state(1:2), position, 'AbsTol', 1e-7);
end

function testNormalEquationsAndFinalCovariance(testCase)
% A full-rank prior with position-velocity correlation tests all four rows.
x0 = [2; 4; 1; -0.5];
P0 = diag([1, 2, 0.4, 0.6]);
R = [0.16, 0.002; 0.002, 0.005];
z = [5.3; 1.1];
[x, P, info] = ch06_iekf_step(x0, P0, z, 0.5, 0.01 * eye(4), R);
m = info.predictedState;
priorPrecision = info.predictedP \ eye(4);
for i = 1:info.iterations
    point = info.states(:, i);
    [prediction, H] = ch05_range_bearing(point);
    % These reports stay away from the angular branch cut.
    precision = priorPrecision + H.' * (R \ H);
    rhs = priorPrecision * (m - point) + H.' * (R \ (z - prediction));
    verifyEqual(testCase, info.states(:, i + 1), point + (precision \ rhs), ...
        'AbsTol', 1e-11);
end
verifyEqual(testCase, x, info.states(:, end));
verifyEqual(testCase, P, precision \ eye(4), 'AbsTol', 1e-11);
verifyEqual(testCase, P, P.', 'AbsTol', 1e-14);
verifyGreaterThan(testCase, min(eig(P)), 0);
end

function testPeriodicReports(testCase)
x0 = [-5; 0.05; 0; 0];
R = diag([0.2^2, deg2rad(2)^2]);
z = [5.5; deg2rad(-179)];
[a, C, info] = ch06_iekf_step(x0, eye(4), z, 1, zeros(4), R);
[b, D] = ch06_iekf_step(x0, eye(4), z + [0; 2 * pi], 1, zeros(4), R);
verifyLessThan(testCase, max(abs(info.innovation(2, :))), deg2rad(2));
verifyEqual(testCase, a, b, 'AbsTol', 1e-12);
verifyEqual(testCase, C, D, 'AbsTol', 1e-12);
end

function testNoReport(testCase)
F = [eye(2), 0.5 * eye(2); zeros(2), eye(2)];
x0 = [-1; 0; 2; 0];
[x, P, info] = ch06_iekf_step(x0, eye(4), [], 0.5, eye(4), eye(2));
verifyEqual(testCase, x, F * x0);
verifyEqual(testCase, P, F * F.' + eye(4));
verifyEqual(testCase, info.status, "missing");
verifyEqual(testCase, info.iterations, 0);
verifyEmpty(testCase, info.K);
end

function testIterationLimit(testCase)
lab = testCase.TestData.lab;
bad = lab.stress;
verifyEqual(testCase, bad.info.status, "limit");
verifyFalse(testCase, bad.info.converged);
verifyEqual(testCase, bad.info.iterations, lab.maxIterations);
verifyGreaterThan(testCase, bad.info.step_m(end), lab.tolerance_m);
verifyTrue(testCase, any(diff(bad.trace.cost) > 0));
verifyEqual(testCase, bad.state, bad.info.states(:, end));
end

function testChapterFiveBaselineAndScoring(testCase)
lab = testCase.TestData.lab;
chapter5 = ch05_extended_kalman_filter();
old = chapter5.coverage.summary;
verifyEqual(testCase, lab.summary.positionRMSE_m([1, 3]), old.observedRMS_m, ...
    'AbsTol', 1e-12);
verifyEqual(testCase, lab.summary.coverage95([1, 3]), old.coverage95);
for j = 1:2
    data = lab.cases(j);
    verifySize(testCase, data.squaredError, [2, lab.trials]);
    verifyTrue(testCase, all(isfinite(data.squaredDistance), 'all'));
    verifyEqual(testCase, data.summary.positionRMSE_m, sqrt(mean(data.squaredError, 2)));
    verifyEqual(testCase, data.summary.coverage95, ...
        mean(data.squaredDistance <= chapter5.coverage.threshold, 2));
    verifyTrue(testCase, all(data.iterations(~data.converged) == lab.maxIterations));
    verifyEqual(testCase, data.summary.limitCount(2), nnz(~data.converged));
end
end

function testInputChecks(testCase)
x = [2; 3; 0; 0];
verifyError(testCase, @() ch06_iekf_step(x, eye(4), ones(2), 1, eye(4), eye(2)), ...
    'ch06:ReportSize');
verifyError(testCase, @() ch06_iekf_step(x, eye(4), [2; 0], 1, eye(4), eye(2), 0), ...
    'MATLAB:validators:mustBePositive');
verifyError(testCase, @() ch06_iekf_step(zeros(4, 1), eye(4), [1; 0], 1, eye(4), eye(2)), ...
    'ch05:Origin');
end

function testReproducibility(testCase)
before = rng;
repeat = ch06_iterated_ekf();
verifyEqual(testCase, rng, before);
verifyEqual(testCase, repeat, testCase.TestData.lab);
end
