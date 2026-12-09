function tests = test_ch08_pdaf
%TEST_CH08_PDAF Check probabilities, mixture moments and paired scoring.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'examples')));
testCase.TestData.lab = ch08_pdaf("", 4);
end

function testHandExample(testCase)
h = testCase.TestData.lab.hand;
d = h.info;
verifyEqual(testCase, d.d2, [1, 1.5, 2, 11], 'AbsTol', 1e-13);
verifyEqual(testCase, d.inGate, [true, true, true, false]);
verifyEqual(testCase, d.gateArea, 81.8409281865683, 'AbsTol', 1e-12);
verifyEqual(testCase, [d.beta0, d.beta], ...
    [0.028893762434189, 0.407115849876353, 0.317062142684484, 0.246928245004974, 0], ...
    'AbsTol', 1e-13);
verifyEqual(testCase, h.state(1:2), [-0.135080560787803; -0.088397173662732], ...
    'AbsTol', 1e-13);
verifyEqual(testCase, h.nn, [-1.5; 0; 0; 0], 'AbsTol', 1e-13);
verifyEqual(testCase, h.P(1:2, 1:2), ...
    [2.4261646908, 0.2258558672; 0.2258558672, 0.8328266016], 'AbsTol', 1e-10);
end

function testPoissonEventDensities(testCase)
% Use Poisson counts and uniform locations directly, without likelihood ratios.
c = ch08_pdaf_config();
c.R = [1, 0.3; 0.3, 2];
Z = [2.8, 3.7, 1, -10; 0.7, -0.1, 1, 20];
[~, ~, d] = ch08_pdaf_step(c.initial, c.initialP, Z, c);
v = d.gateArea;
n = nnz(d.inGate);
count = @(k) exp(-c.lambda * v) * (c.lambda * v)^k / factorial(k);
a0 = (1 - c.PD * c.PG) * count(n) / v^n;
residual = d.innovation(:, d.inGate);
d2 = sum(residual .* (d.S \ residual), 1);
density = exp(-d2 / 2) / (2 * pi * sqrt(det(d.S)));
a = c.PD * density * count(n - 1) / (n * v^(n - 1));
joint = [a0, a];
verifyEqual(testCase, [d.beta0, d.beta(d.inGate)], joint / sum(joint), 'AbsTol', 1e-13);
verifyEqual(testCase, d.beta(~d.inGate), 0);
end

function testFullMixtureMoments(testCase)
% Form a complete Kalman posterior for every association and average raw moments.
c = ch08_pdaf_config();
c.R = [0.8, 0.2; 0.2, 1.4];
Z = [4, 1, 2.9; 1.1, 2, -0.2];
[x, P, d] = ch08_pdaf_step(c.initial, c.initialP, Z, c);
m = c.F * c.initial;
C = c.F * c.initialP * c.F.' + c.Q;
H = [eye(2), zeros(2)];
precision = (C \ eye(4)) + H.' * (c.R \ H);
V = precision \ eye(4);
first = d.beta0 * m;
second = d.beta0 * (C + m * m.');
for j = 1:size(Z, 2)
    y = precision \ ((C \ m) + H.' * (c.R \ Z(:, j)));
    first = first + d.beta(j) * y;
    second = second + d.beta(j) * (V + y * y.');
end
verifyEqual(testCase, x, first, 'AbsTol', 1e-12);
verifyEqual(testCase, P, second - first * first.', 'AbsTol', 1e-12);
verifyGreaterThan(testCase, min(eig(P)), 0);
verifyGreaterThanOrEqual(testCase, min(eig(d.spread)), -1e-12);
end

function testEmptyAndRejectedScans(testCase)
c = ch08_pdaf_config();
for Z = {[], zeros(2, 0), [70; 70]}
    [x, P, d] = ch08_pdaf_step(c.initial, c.initialP, Z{1}, c);
    verifyEqual(testCase, x, c.F * c.initial);
    verifyEqual(testCase, P, c.F * c.initialP * c.F.' + c.Q, 'AbsTol', 1e-14);
    verifyEqual(testCase, d.beta0, 1);
    verifyEqual(testCase, sum(d.beta), 0);
    verifyEqual(testCase, d.spread, zeros(4));
end
end

function testOneReportAndNullBranch(testCase)
c = ch08_pdaf_config();
Z = [4; 0.5];
[x, P, d] = ch08_pdaf_step(c.initial, c.initialP, Z, c);
[y, C] = ch08_pdaf_step(c.initial, c.initialP, Z, c, 'Known');
delta = y - d.predictedState;
verifyEqual(testCase, x, d.beta0 * d.predictedState + d.beta * y, 'AbsTol', 1e-13);
verifyEqual(testCase, d.spread, d.beta * d.beta0 * (delta * delta.'), 'AbsTol', 1e-13);
verifyEqual(testCase, P, d.beta0 * d.predictedP + d.beta * C + d.spread, ...
    'AbsTol', 1e-13);
verifyGreaterThan(testCase, d.beta0, 0);
end

function testSymmetryAndAblation(testCase)
c = ch08_pdaf_config();
c.Q = zeros(4);
x0 = zeros(4, 1);
P0 = diag([1, 1, 0, 0]);
Z = [-2, 2; 0, 0];
[x, P, d] = ch08_pdaf_step(x0, P0, Z, c);
[y, V] = ch08_pdaf_step(x0, P0, Z, c, 'NoSpread');
verifyEqual(testCase, x, y);
verifyEqual(testCase, x, x0, 'AbsTol', 1e-15);
verifyEqual(testCase, d.beta(1), d.beta(2));
verifyEqual(testCase, P - V, d.spread, 'AbsTol', 1e-14);
verifyGreaterThan(testCase, P(1, 1), P0(1, 1));
verifyLessThan(testCase, V(1, 1), P0(1, 1));
end

function testPermutationAndGating(testCase)
c = ch08_pdaf_config();
Z = [2.8, 3.7, 1.3, -10; 0.7, -0.1, 1, 20];
p = [4, 1, 3, 2];
[x, P, d] = ch08_pdaf_step(c.initial, c.initialP, Z, c);
[y, C, t] = ch08_pdaf_step(c.initial, c.initialP, Z(:, p), c);
verifyEqual(testCase, [x, P], [y, C], 'AbsTol', 1e-13);
verifyEqual(testCase, d.beta(p), t.beta, 'AbsTol', 1e-13);
verifyEqual(testCase, d.beta(end), 0);
verifyEqual(testCase, t.beta0 + sum(t.beta), 1, 'AbsTol', 1e-14);
end

function testNearestUsesInnovationCovariance(testCase)
c = ch08_pdaf_config();
c.Q = zeros(4);
x = zeros(4, 1);
P = diag([8, 0, 0, 0]);
Z = [2, 0; 0, 1];
[~, ~, d] = ch08_pdaf_step(x, P, Z, c, 'NNKF');
verifyEqual(testCase, d.beta, [1, 0]);
[~, ~, t] = ch08_pdaf_step(x, P, [40; 10], c, 'Known');
verifyFalse(testCase, t.inGate);
verifyEqual(testCase, t.beta, 1);
end

function testDetectionAndClutterLimits(testCase)
c = ch08_pdaf_config();
Z = [2; 1];
c.PD = 0;
[x, P, d] = ch08_pdaf_step(c.initial, c.initialP, Z, c);
verifyEqual(testCase, [x, P], [d.predictedState, d.predictedP]);
c.PD = 1;
[~, ~, sparse] = ch08_pdaf_step(c.initial, c.initialP, Z, c);
verifyGreaterThan(testCase, sparse.beta0, 0);
c.lambda = 0.2;
[~, ~, dense] = ch08_pdaf_step(c.initial, c.initialP, Z, c);
verifyGreaterThan(testCase, dense.beta0, sparse.beta0);
c.lambda = realmin;
[~, ~, tiny] = ch08_pdaf_step(c.initial, c.initialP, Z, c);
verifyEqual(testCase, tiny.beta, 1, 'AbsTol', 1e-13);
end

function testInputChecks(testCase)
c = ch08_pdaf_config();
x = c.initial;
P = c.initialP;
verifyError(testCase, @() ch08_pdaf_step(x, P, [1, 2], c), 'ch08:ReportSize');
verifyError(testCase, @() ch08_pdaf_step(x, P, eye(2), c, 'Known'), 'ch08:KnownReport');
verifyError(testCase, @() ch08_pdaf_step(x, -P, [], c), 'ch08:Covariance');
c.lambda = 0;
verifyError(testCase, @() ch08_pdaf_step(x, P, [], c), 'ch08:Model');
c.lambda = 0.01;
c.PG = 1;
verifyError(testCase, @() ch08_pdaf_step(x, P, [], c), 'ch08:Model');
end

function testPairedInputs(testCase)
c = ch08_pdaf_config();
ride = ch08_pdaf_trial(RandStream('mt19937ar', 'Seed', c.seed), c);
ids = find(c.cases(:, 1) == c.PD);
for k = 1:c.scans
    for j = 2:numel(ids)
        low = ride.reports{k, ids(j - 1)};
        high = ride.reports{k, ids(j)};
        verifyTrue(testCase, all(ismember(low.', high.', 'rows')));
        verifyEqual(testCase, ride.known{k, ids(j - 1)}, ride.known{k, ids(j)});
    end
end
end

function testScoresAndGateWindow(testCase)
lab = testCase.TestData.lab;
c = lab.config;
d = lab.results(c.baseline);
ride = ch08_pdaf_trial(RandStream('mt19937ar', 'Seed', c.seed), c);
[x, P] = ch08_pdaf_track(ride.reports(:, c.baseline), c, 'PDAF');
err = x - ride.truth;
err2 = sum(err(1:2, :).^2, 1);
score = zeros(1, c.scans);
for k = 1:c.scans
    score(k) = err(:, k).' * (P(:, :, k) \ err(:, k));
end
runs = movsum(err2 > c.lossRadius^2, [c.lossScans - 1, 0]);
verifyEqual(testCase, d.lost(1, 3), any(runs == c.lossScans));
verifyEqual(testCase, d.mse(1, 3), mean(err2), 'AbsTol', 1e-12);
verifyEqual(testCase, d.nees(1, 3), mean(score), 'AbsTol', 1e-11);
verifyEqual(testCase, d.summary.positionRMSE_m, sqrt(mean(d.mse, 1)).');
verifyEqual(testCase, d.summary.lostRides, sum(d.lost, 1).');
verifyEqual(testCase, d.rmseByScan_m(1, 3), d.rmseByScan_m(1, 4));
verifyLessThanOrEqual(testCase, max([lab.results.maxGateExtent_m]), c.halfWidth);
end

function testReproducibility(testCase)
before = rng;
repeat = ch08_pdaf("", 4);
verifyEqual(testCase, rng, before);
verifyEqual(testCase, repeat, testCase.TestData.lab);
end
