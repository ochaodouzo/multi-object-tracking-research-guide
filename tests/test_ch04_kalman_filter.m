function tests = test_ch04_kalman_filter
%TEST_CH04_KALMAN_FILTER Verify the derivation, examples and simulation.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'examples')));
testCase.TestData.lab = ch04_kalman_filter();
end

function testTwoHandUpdates(testCase)
hand = testCase.TestData.lab.hand;
verifyEqual(testCase, hand.predictedP(:, :, 1), [1, 0.4; 0.4, 0.4], 'AbsTol', 1e-13);
verifyEqual(testCase, hand.summary{1, :}, [2, 1, 0.6, 2, 0.5, 0.2, 1.3, 2.12], ...
    'AbsTol', 1e-13);
verifyEqual(testCase, hand.P(:, :, 1), [0.5, 0.2; 0.2, 0.32], 'AbsTol', 1e-13);
verifyEqual(testCase, hand.predictedP(:, :, 2), [1.22, 0.52; 0.52, 0.32], 'AbsTol', 1e-13);
gain = [1.22; 0.52] / 2.22;
verifyEqual(testCase, hand.state(:, 2), [3.42; 2.12] - gain * 0.22, 'AbsTol', 1e-13);
end

function testNoisierMeasurement(testCase)
hand = testCase.TestData.lab.hand;
[~, index] = min(hand.mse_m2, [], 2);
verifyEqual(testCase, hand.gain(index).', hand.bestGain, 'AbsTol', 1e-13);
[x, P, step] = ch04_kf_step([-1; 2], diag([0.6, 0.4]), 1.6, 1, zeros(2), 4);
verifyEqual(testCase, step.K, [0.2; 0.08], 'AbsTol', 1e-13);
verifyEqual(testCase, x, [1.12; 2.048], 'AbsTol', 1e-13);
verifyEqual(testCase, P, [0.8, 0.32; 0.32, 0.368], 'AbsTol', 1e-13);
end

function testBatchConditioning(testCase)
% Compare sequential updates with one independent least-squares solution
% for the initial state, then propagate that solution to the last scan.
x0 = [-1; 2];
P0 = [0.7, -0.1; -0.1, 0.4];
times = [0.5; 1.5; 3];
z = [0.3; 2.1; 4.7];
R = diag([0.4, 1, 0.6]);
design = [ones(size(times)), times];
precision = (P0 \ eye(2)) + design.' * (R \ design);
rhs = (P0 \ x0) + design.' * (R \ z);
F = [1, times(end); 0, 1];
dt = diff([0; times]);
x = x0;
P = P0;
for k = 1:numel(times)
    [x, P] = ch04_kf_step(x, P, z(k), dt(k), zeros(2), R(k, k));
end
verifyEqual(testCase, x, F * (precision \ rhs), 'AbsTol', 1e-12);
verifyEqual(testCase, P, F * (precision \ F.'), 'AbsTol', 1e-12);
end

function testCommonCovarianceAcrossTrials(testCase)
initial = [-1, 0, 1; 2, 0, -2];
Q = 0.04 * [0.25, 0.5; 0.5, 1];
reports = [2, 0, -2];
[x, P, step] = ch04_kf_step(initial, eye(2), reports, 1, Q, 1);
verifyEqual(testCase, step.innovation, [1, 0, -1]);
for k = 1:3
    [single, singleP] = ch04_kf_step(initial(:, k), eye(2), reports(k), 1, Q, 1);
    verifyEqual(testCase, x(:, k), single, 'AbsTol', 1e-13);
    verifyEqual(testCase, P, singleP);
end
% The compact covariance update gives the same result in exact arithmetic.
compact = step.predictedP - step.K * step.S * step.K.';
verifyEqual(testCase, P, compact, 'AbsTol', 1e-13);
end

function testMissingVersusZeroInnovation(testCase)
x0 = [-1; 2];
P0 = diag([0.6, 0.4]);
[x, P, absent] = ch04_kf_step(x0, P0, [], 1, zeros(2), 1);
[observed, updatedP, seen] = ch04_kf_step(x0, P0, 1, 1, zeros(2), 1);
verifyEmpty(testCase, absent.K);
verifyEmpty(testCase, absent.innovation);
verifyEqual(testCase, seen.innovation, 0);
verifyEqual(testCase, x, observed);
verifyEqual(testCase, P, [1, 0.4; 0.4, 0.4], 'AbsTol', 1e-13);
verifyLessThan(testCase, updatedP(1, 1), P(1, 1));
end

function testSensorSchedule(testCase)
gap = testCase.TestData.lab.gap;
verifyEqual(testCase, find(~gap.hasReport), 12:14);
verifyTrue(testCase, all(isnan(gap.gain(:, 12:14)), 'all'));
verifyEqual(testCase, gap.priorSD_m(12:14), gap.posteriorSD_m(12:14));
verifyGreaterThan(testCase, diff(gap.posteriorSD_m(11:14)), zeros(1, 3));
verifyLessThan(testCase, gap.gain(1, 9), gap.gain(1, 8));
verifyGreaterThan(testCase, gap.gain(1, 15), gap.gain(1, 11));
verifyLessThan(testCase, gap.posteriorSD_m(15), gap.priorSD_m(15));
end

function testLongRunCovariance(testCase)
x = [0; 1];
P = zeros(2);
for k = 1:150
    dt = 0.25 + mod(k, 4) / 2;
    G = [dt^2 / 2; dt];
    z = k;
    if mod(k, 6) == 0
        z = [];
    end
    [x, P] = ch04_kf_step(x, P, z, dt, 0.01 * (G * G.'), 1e-4);
    verifyEqual(testCase, P, P.', 'AbsTol', 1e-14);
    verifyGreaterThanOrEqual(testCase, min(eig(P)), -1e-13);
end
end

function testFixedGainsAndExactPrior(testCase)
prior = ch03_alpha_beta();
row = prior.experiment.summary.beta == 0.2;
replay = testCase.TestData.lab.replay;
verifyEqual(testCase, replay.summary{1, 2:end}, prior.experiment.summary{row, 2:end}, ...
    'AbsTol', 1e-13);
verifyEqual(testCase, replay.summary{2, 2:end}, ...
    [0, sqrt(mean((0.5:0.5:4).^2)), 0, 0.5], 'AbsTol', 1e-13);
verifyEqual(testCase, replay.velocitySD_mps(2, :), zeros(size(replay.time_s)));
end

function testMatchedModel(testCase)
lab = testCase.TestData.lab;
verifyEqual(testCase, lab.matched.sd(2, :), lab.replay.velocitySD_mps(3, :), ...
    'AbsTol', 1e-13);
relativeError = abs(lab.matched.rmse ./ lab.matched.sd - 1);
verifyLessThan(testCase, max(relativeError, [], 'all'), 0.05);
end

function testInputChecks(testCase)
x = [1; 2];
verifyError(testCase, @() ch04_kf_step(x, eye(2), 1, 1, 0.1, 1), 'ch04:CovarianceSize');
verifyError(testCase, @() ch04_kf_step(x, [1, 1; 0, 1], 1, 1, eye(2), 1), ...
    'ch04:Covariance');
verifyError(testCase, @() ch04_kf_step(x, eye(2), 1, 1, diag([1, -1]), 1), ...
    'ch04:Covariance');
verifyError(testCase, @() ch04_kf_step(x, eye(2), [1, 2], 1, eye(2), 1), ...
    'ch04:ReportCount');
verifyError(testCase, @() ch04_kf_step(x, eye(2), 1, 1, eye(2), 0), ...
    'MATLAB:validators:mustBePositive');
end

function testReproducibility(testCase)
before = rng;
repeat = ch04_kalman_filter();
verifyEqual(testCase, rng, before);
verifyEqual(testCase, repeat, testCase.TestData.lab);
end
