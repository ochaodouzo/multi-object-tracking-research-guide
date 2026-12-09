function tests = test_ch02_fundamentals
%TEST_CH02_FUNDAMENTALS Check the hand examples and the numerical experiment.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'examples')));
testCase.TestData.lab = ch02_fundamentals();
end

function testSingleReport(testCase)
step = testCase.TestData.lab.step;
verifyEqual(testCase, step{1, :}, [1, 1.6, 0.5, 0.6, 1.3, 0.3], 'AbsTol', 1e-12);
gains = [0; 0.25; 0.5; 1];
[p, nu, r] = ch02_correct(3, [2, 4], gains);
verifyEqual(testCase, p([1, end], :), [3, 3; 2, 4]);
verifyEqual(testCase, r, (1 - gains) .* nu, 'AbsTol', 1e-12);
end

function testMotionModels(testCase)
m = testCase.TestData.lab.motion;
verifyEqual(testCase, m.x_m(:, 1), zeros(3, 1));
verifyEqual(testCase, m.y_m(:, 1), zeros(3, 1));
verifyEqual(testCase, m.x_m(1:2, end), [12; 12]);
verifyEqual(testCase, m.y_m(1:2, end), [0; 9]);
verifyEqual(testCase, m.heading_deg(:, end), [0; atan2d(3, 2); 90], 'AbsTol', 1e-10);
radius = 24 / pi;
distance = hypot(m.x_m(3, :), m.y_m(3, :) - radius);
verifyEqual(testCase, distance, radius * ones(size(distance)), 'AbsTol', 1e-11);
end

function testNoiseScales(testCase)
p = testCase.TestData.lab.process;
s = testCase.TestData.lab.sensor;
verifyEqual(testCase, p.error_m(:, :, 2), 5 * p.error_m(:, :, 1), 'AbsTol', 1e-12);
verifyEqual(testCase, p.Q(:, :, 2), 0.25^2 * [0.25, 0.5; 0.5, 1], 'AbsTol', 1e-13);
% After n one-second steps the acceleration weights are n-1/2, ..., 1/2.
variance = [0, cumsum(((1:10) - 0.5).^2)];
verifyEqual(testCase, p.sd_m.^2, (p.accelSD_mps2(:).^2) * variance, 'AbsTol', 1e-12);
errors = s.reports_m - s.position_m;
verifyEqual(testCase, errors(:, :, 2), 4 * errors(:, :, 1), 'AbsTol', 1e-12);
end

function testJointProbabilityRegion(testCase)
e = testCase.TestData.lab.ellipse;
verifyEqual(testCase, e.threshold, 5.99146454710798, 'AbsTol', 1e-12);
for j = 1:2
    C = e.cov_m2(:, :, j);
    contour = e.contour_m(:, :, j);
    squared = sum(contour .* (C \ contour), 1);
    verifyEqual(testCase, squared, e.threshold * ones(size(squared)), 'AbsTol', 1e-11);
    points = e.samples_m(:, :, j);
    inside = sum(points .* (C \ points), 1) <= e.threshold;
    verifyEqual(testCase, inside, e.inside(j, :));
    verifyLessThan(testCase, abs(e.coverage(j) - 0.95), 0.01);
end
end

function testGainEndpoints(testCase)
experiment = testCase.TestData.lab.experiment;
summary = experiment.summary;
verifyEqual(testCase, summary.gain([1, end]), [0; 1]);
verifyEqual(testCase, summary.steadyRMSE_m(1), 0);
verifyEqual(testCase, summary.changedRMSE_m(1), sqrt(mean((0.5:0.5:4).^2)), ...
    'AbsTol', 1e-12);
noise = experiment.reports_m - experiment.truth_m;
verifyEqual(testCase, summary.steadyRMSE_m(end), ...
    sqrt(mean(noise(:, 1:8).^2, 'all')), 'AbsTol', 1e-12);
verifyEqual(testCase, summary.changedRMSE_m(end), ...
    sqrt(mean(noise(:, 9:16).^2, 'all')), 'AbsTol', 1e-12);
end

function testReproducibility(testCase)
before = rng;
repeat = ch02_fundamentals();
after = rng;
verifyEqual(testCase, after, before);
verifyEqual(testCase, repeat.experiment.summary, testCase.TestData.lab.experiment.summary);
end
