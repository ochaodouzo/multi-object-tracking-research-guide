function tests = test_ch03_alpha_beta
%TEST_CH03_ALPHA_BETA Check the recursion and the controlled experiments.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'examples')));
testCase.TestData.lab = ch03_alpha_beta();
end

function testTwoReports(testCase)
steps = testCase.TestData.lab.hand;
expected = [2, 1, 1.6, 0.6, 1.3, 2.12, 3.42; ...
            3, 3.42, 3.2, -0.22, 3.31, 2.076, 5.386];
verifyEqual(testCase, steps{:, :}, expected, 'AbsTol', 1e-12);
end

function testTimeScaleAndSharedInnovation(testCase)
% At alpha = 1 the post-fit residual vanishes. Velocity must still change.
for dt = [0.5, 1, 2]
    prior = [-1; 2];
    report = -1 + 2 * dt + 0.6;
    [state, nu, prediction] = ch03_ab_step(prior, report, dt, 1, 0.2);
    verifyEqual(testCase, prediction, [-1 + 2 * dt; 2], 'AbsTol', 1e-12);
    verifyEqual(testCase, nu, 0.6, 'AbsTol', 1e-12);
    verifyEqual(testCase, state, [report; 2 + 0.12 / dt], 'AbsTol', 1e-12);
end
end

function testIndependentColumns(testCase)
% The second ride has a negative innovation and the third has zero.
prior = [1, 1, -1; 2, -2, 0];
[state, nu] = ch03_ab_step(prior, [3, -1, -1], 0.5, 0.5, 0.2);
verifyEqual(testCase, nu, [1, -1, 0]);
verifyEqual(testCase, state, [2.5, -0.5, -1; 2.4, -2.4, 0], 'AbsTol', 1e-12);
verifyError(testCase, @() ch03_ab_step(prior, 3, 1, 0.5, 0.2), 'ch03:ReportCount');
verifyError(testCase, @() ch03_ab_step(prior, [3, -1, -1], 0, 0.5, 0.2), ...
    'MATLAB:validators:mustBePositive');
end

function testAmbiguousFirstReport(testCase)
rides = testCase.TestData.lab.rides;
verifyEqual(testCase, rides.reports_m(:, 1:2), [1.6, 3; 1.6, 4.2], 'AbsTol', 1e-12);
verifyEqual(testCase, rides.velocity_mps(:, 1:2), ...
    [2.12, 2.036; 2.12, 2.276], 'AbsTol', 1e-12);
end

function testChapterTwoBaseline(testCase)
chapter2 = ch02_fundamentals();
baseline = chapter2.experiment.summary;
data = testCase.TestData.lab.experiment;
row = data.summary(data.summary.beta == 0, :);
verifyEqual(testCase, row{1, 2:3}, baseline{baseline.gain == data.alpha, 2:3}, ...
    'AbsTol', 1e-12);
verifyEqual(testCase, row{1, 4:5}, [0, 0.5], 'AbsTol', 1e-12);
% Independently reproduce the position-only update at every scan.
p = -3;
for k = 1:numel(data.time_s)
    p = ch02_correct(p + 2, chapter2.experiment.reports_m(:, k), data.alpha);
    rmse = sqrt(mean((p - chapter2.experiment.truth_m(k)).^2));
    verifyEqual(testCase, data.positionRMSE_m(1, k), rmse, 'AbsTol', 1e-12);
end
end

function testPooledErrors(testCase)
data = testCase.TestData.lab.experiment;
early = data.time_s <= data.change_s;
errors = {data.positionRMSE_m, data.velocityRMSE_mps};
for j = 1:2
    perScan = errors{j};
    expected = [sqrt(mean(perScan(:, early).^2, 2)), sqrt(mean(perScan(:, ~early).^2, 2))];
    columns = (2 * j):(2 * j + 1);
    verifyEqual(testCase, data.summary{:, columns}, expected, 'AbsTol', 1e-12);
end
end

function testExactReportsAndBoundaryGains(testCase)
data = testCase.TestData.lab.convergence;
expected = -(1 - data.beta).^data.time_s;
verifyEqual(testCase, data.error_mps, expected, 'AbsTol', 1e-12);
end

function testReproducibility(testCase)
before = rng;
repeat = ch03_alpha_beta();
verifyEqual(testCase, rng, before);
verifyEqual(testCase, repeat.experiment, testCase.TestData.lab.experiment);
end
