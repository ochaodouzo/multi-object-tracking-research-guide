function tests = test_ch05_extended_kalman_filter
%TEST_CH05_EXTENDED_KALMAN_FILTER Check the Chapter 5 lab in base MATLAB.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'examples')));
testCase.TestData.lab = ch05_extended_kalman_filter();
end

function testHandCalculation(testCase)
hand = testCase.TestData.lab.hand;
step = hand.step;
verifyEqual(testCase, step.predictedState, [3; 4; 1; 0]);
verifyEqual(testCase, step.H, [0.6, 0.8, 0, 0; -0.16, 0.12, 0, 0], 'AbsTol', 1e-14);
verifyEqual(testCase, step.H * step.predictedState, [5; 0], 'AbsTol', 1e-14);
verifyEqual(testCase, step.predictedReport, [5; atan2(4, 3)], 'AbsTol', 1e-14);
verifyEqual(testCase, step.innovation, [0.4; 0.05], 'AbsTol', 1e-14);
verifyEqual(testCase, step.S, diag([2, 0.05]), 'AbsTol', 1e-14);
verifyEqual(testCase, step.K, [0.3, -3.2; 0.4, 2.4; 0.15, -1.6; 0.2, 1.2], ...
    'AbsTol', 1e-13);
verifyEqual(testCase, hand.state, [2.96; 4.28; 0.98; 0.14], 'AbsTol', 1e-13);
verifyEqual(testCase, hand.P(1:2, 1:2), [0.308, 0.144; 0.144, 0.392], 'AbsTol', 1e-13);
verifyEqual(testCase, hand.P, step.predictedP - step.K * step.S * step.K.', ...
    'AbsTol', 1e-13);
end

function testMeasurementJacobian(testCase)
% Centered differences also work at the branch cut if the angle is wrapped.
positions = [3, -3, -3, 3, -4, 0; 4, 4, -4, -4, 0, -5];
delta = 1e-5;
for p = positions
    x = [p; 1; 2];
    [~, H] = ch05_range_bearing(x);
    numeric = zeros(2, 4);
    for j = 1:4
        dx = zeros(4, 1);
        dx(j) = delta;
        dz = ch05_range_bearing(x + dx) - ch05_range_bearing(x - dx);
        dz(2) = atan2(sin(dz(2)), cos(dz(2)));
        numeric(:, j) = dz / (2 * delta);
    end
    verifyEqual(testCase, H, numeric, 'AbsTol', 1e-8);
end
end

function testTangentGeometry(testCase)
curve = testCase.TestData.lab.tangent;
d = curve.offset_m;
verifyEqual(testCase, curve.exact(1, :), hypot(5, d), 'AbsTol', 1e-13);
verifyEqual(testCase, curve.linear(1, :), 5 * ones(size(d)), 'AbsTol', 1e-13);
verifyEqual(testCase, curve.exact(2, :) - curve.reference(2), atan(d / 5), ...
    'AbsTol', 1e-13);
verifyEqual(testCase, curve.linear(2, :) - curve.reference(2), d / 5, 'AbsTol', 1e-13);
end

function testBoundaryBothWays(testCase)
for side = [-1, 1]
    angle = side * deg2rad(179);
    x = [10 * cos(angle); 10 * sin(angle); 0; 0];
    reports = [10, 10; -angle, -angle + 4 * pi];
    [updated, ~, step] = ch05_ekf_step(x, eye(4), reports, 1, zeros(4), eye(2));
    verifyEqual(testCase, step.innovation(2, :), side * deg2rad([2, 2]), 'AbsTol', 1e-13);
    verifyEqual(testCase, updated(:, 1), updated(:, 2), 'AbsTol', 1e-12);
end
end

function testRotationEquivariance(testCase)
% Rotate the coordinate system by a quarter turn. Only bearing shifts.
rotation = [0, -1; 1, 0];
T = blkdiag(rotation, rotation);
x = [3; 4; 1; -0.3];
P = diag([1, 2, 0.4, 0.2]);
Q = diag([0.1, 0.2, 0.02, 0.05]);
R = [0.2, 0.003; 0.003, 0.01];
z = [5.2; 0.9];
[a, C] = ch05_ekf_step(x, P, z, 0.5, Q, R);
[b, D] = ch05_ekf_step(T * x, T * P * T.', z + [0; pi / 2], 0.5, T * Q * T.', R);
verifyEqual(testCase, b, T * a, 'AbsTol', 1e-12);
verifyEqual(testCase, D, T * C * T.', 'AbsTol', 1e-12);
end

function testPredictionOnlyAtOrigin(testCase)
x = [-1; 0; 2; 0];
Q = diag([0, 0, 1, 2]);
F = [eye(2), 0.5 * eye(2); zeros(2), eye(2)];
[y, P, step] = ch05_ekf_step(x, eye(4), [], 0.5, Q, eye(2));
verifyEqual(testCase, y, [0; 0; 2; 0]);
verifyEqual(testCase, P, F * F.' + Q);
verifyEmpty(testCase, step.K);
verifyEmpty(testCase, step.innovation);
verifyError(testCase, @() ch05_ekf_step(x, eye(4), [1; 0], 0.5, Q, eye(2)), ...
    'ch05:Origin');
end

function testAlternativeReports(testCase)
hand = testCase.TestData.lab.hand;
z = [hand.report, [4; 1.2], [6; -0.1]];
[states, P] = ch05_ekf_step(hand.initial, hand.initialP, z, 1, zeros(4), hand.R);
for k = 1:3
    [x, C] = ch05_ekf_step(hand.initial, hand.initialP, z(:, k), 1, zeros(4), hand.R);
    verifyEqual(testCase, states(:, k), x, 'AbsTol', 1e-13);
    verifyEqual(testCase, P, C);
end
end

function testCrossingRide(testCase)
ride = testCase.TestData.lab.ride;
k = ride.demoScan;
verifyLessThan(testCase, ride.rawAngle_rad(k), -pi);
verifyEqual(testCase, ride.innovation(2, k), ride.rawAngle_rad(k) + 2 * pi, ...
    'AbsTol', 1e-13);
verifyLessThan(testCase, norm(ride.state(1:2, k) - ride.truth_m(:, k)), 1);
verifyGreaterThan(testCase, norm(ride.unwrappedState(1:2) - ride.truth_m(:, k)), 40);
for j = 1:numel(ride.time_s)
    P = ride.P(:, :, j);
    verifyEqual(testCase, P, P.', 'AbsTol', 1e-14);
    verifyGreaterThan(testCase, min(eig(P)), 0);
end
end

function testCoverage(testCase)
data = testCase.TestData.lab.coverage;
for j = 1:2
    d = data.summary.distance_m(j);
    variance = [0.2^2, (d * deg2rad(2))^2];
    C = diag(variance ./ (1 + variance));
    verifyEqual(testCase, data.positionP(:, :, j), C, 'AbsTol', 1e-13);
    errors = data.errors_m(:, :, j);
    inside = sum(errors .* (C \ errors), 1) <= data.threshold;
    verifyEqual(testCase, data.inside(j, :), inside);
end
verifyLessThan(testCase, abs(data.summary.coverage95(1) - 0.95), 0.015);
verifyLessThan(testCase, data.summary.coverage95(2), 0.65);
change = abs(data.coverageGivenNonnegative - data.summary.coverage95);
verifyLessThanOrEqual(testCase, change, data.negativeRanges / data.trials + eps);
end

function testInputChecks(testCase)
x = [1; 2; 0; 0];
z = [2; 1];
verifyError(testCase, @() ch05_ekf_step(x, eye(4), z.', 1, zeros(4), eye(2)), ...
    'ch05:ReportSize');
verifyError(testCase, @() ch05_ekf_step(x, eye(4), z, 1, zeros(4), diag([1, 0])), ...
    'ch05:Noise');
verifyError(testCase, @() ch05_ekf_step(x, eye(4), z, 1, -eye(4), eye(2)), ...
    'ch05:Covariance');
verifyError(testCase, @() ch05_ekf_step(x, eye(4), z, 0, eye(4), eye(2)), ...
    'MATLAB:validators:mustBePositive');
end

function testReproducibility(testCase)
before = rng;
repeat = ch05_extended_kalman_filter();
verifyEqual(testCase, rng, before);
verifyEqual(testCase, repeat, testCase.TestData.lab);
end
