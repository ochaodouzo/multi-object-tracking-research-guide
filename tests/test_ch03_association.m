function tests = test_ch03_association
%TEST_CH03_ASSOCIATION Check the two-track example from the repository root.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'examples')));
end

function testEqualPredictions(testCase)
P = repmat(diag([4, 0.04]), 1, 1, 2);
[xG, PG, p] = ch03_update(zeros(2), P, [1; -1], 1, "GNN");
[xJ, PJ] = ch03_update(zeros(2), P, [-1; 1], 1, "JPDA");
verifyEqual(testCase, p, 0.5);
verifyEqual(testCase, xG(1, :), [-0.8, 0.8], 'AbsTol', 1e-13);
verifyEqual(testCase, PG(1, 1, 1), 0.8, 'AbsTol', 1e-13);
verifyEqual(testCase, xJ, zeros(2), 'AbsTol', 1e-13);
verifyEqual(testCase, PJ(1, 1, 1), 1.44, 'AbsTol', 1e-13);
end

function testAsymmetricMixture(testCase)
% Enumerate both events and compute the raw second moment independently.
m = [-0.4, 1.6; 0.2, -0.3];
P = cat(3, [1.5, 0.2; 0.2, 0.4], [0.8, -0.1; -0.1, 0.3]);
z = [-1.1; 0.7];
R = 0.6;
[x, C, p] = ch03_update(m, P, z, R, "JPDA");
likelihood = @(v, s) exp(-v^2 / (2 * s)) / sqrt(2 * pi * s);
w = ones(1, 2);
means = zeros(2, 2, 2);
within = zeros(2, 2, 2);
for i = 1:2
    S = P(1, 1, i) + R;
    K = P(:, 1, i) / S;
    within(:, :, i) = P(:, :, i) - S * (K * K.');
    for event = 1:2
        j = 1 + (event ~= i);
        v = z(j) - m(1, i);
        w(event) = w(event) * likelihood(v, S);
        means(:, event, i) = m(:, i) + K * v;
    end
end
w = w / sum(w);
verifyEqual(testCase, p, w(1), 'AbsTol', 1e-13);
for i = 1:2
    M = means(:, :, i);
    mu = M * w.';
    V = within(:, :, i) + M * diag(w) * M.' - mu * mu.';
    verifyEqual(testCase, x(:, i), mu, 'AbsTol', 1e-13);
    verifyEqual(testCase, C(:, :, i), V, 'AbsTol', 1e-13);
end
[xSwap, CSwap] = ch03_update(m, P, flipud(z), R, "JPDA");
verifyEqual(testCase, xSwap, x);
verifyEqual(testCase, CSwap, C);
end

function testDecisiveAssignment(testCase)
% Both raw event likelihoods underflow. The relative probabilities survive.
m = [5, -5; 0, 0];
P = repmat(eye(2), 1, 1, 2);
[xG, PG, p] = ch03_update(m, P, [-100; 100], 1, "GNN");
[xJ, PJ] = ch03_update(m, P, [100; -100], 1, "JPDA");
verifyEqual(testCase, p, 0);
verifyEqual(testCase, xG(1, :), [52.5, -52.5]);
verifyEqual(testCase, xJ, xG);
verifyEqual(testCase, PJ, PG);
end

function testStudy(testCase)
before = rng;
s = ch03_association();
after = rng;
verifyEqual(testCase, after, before);
verifyEqual(testCase, s.crossing.trueGap_m, abs((1:32).' - 16));
verifyEqual(testCase, s.parallel.trueGap_m, ones(32, 1));
verifyGreaterThanOrEqual(testCase, s.parallel.pairedSE_m, zeros(32, 1));
verifyEqual(testCase, s.parallel.gapDifference_m, ...
    s.parallel.gnnGap_m - s.parallel.jpdaGap_m, 'AbsTol', 1e-12);
last = s.parallel(end, :);
verifyEqual(testCase, [last.gnnGap_m, last.jpdaGap_m, last.pairedSE_m], ...
    [2.423, 0.022, 0.043], 'AbsTol', 0.0005);
end
