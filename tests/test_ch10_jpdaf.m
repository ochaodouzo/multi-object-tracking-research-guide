function tests = test_ch10_jpdaf
%TEST_CH10_JPDAF Check joint events, marginal moments and paired experiments.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'examples')));
end

function testIntegerHandExample(testCase)
h = ch10_jpdaf_hand();
expected = [1, 1, 4; 4, 0, 16; 1, 1, 0];
ij = 1 + h.info.pairs;
eventGrid = accumarray(ij, h.info.eventProbability, [3, 3]);
verifyEqual(testCase, eventGrid, expected / 28, 'AbsTol', 1e-13);
verifyEqual(testCase, h.info.beta, [6, 20, 2; 6, 2, 20] / 28, 'AbsTol', 1e-13);
verifyEqual(testCase, h.info.clutterProbability, [6, 6] / 28, 'AbsTol', 1e-13);
verifyEqual(testCase, h.state(1, :), [-13, 13] * h.d / 14, 'AbsTol', 1e-13);
spread = 13 * log(2) / 196;
verifyEqual(testCase, h.P(1, 1, 1), 17/56 + spread, 'AbsTol', 1e-13);
verifyEqual(testCase, h.P(2, 2, 1), 17/56, 'AbsTol', 1e-13);
verifyEqual(testCase, h.info.crossCovariance(1, 1), -3 * log(2) / 98, 'AbsTol', 1e-13);
end

function testAgainstFullJointGaussianConditioning(testCase)
% Compare with an independent eight-state posterior for every assignment.
c = ch09_mht_config();
c.R = [0.8, 0.2; 0.2, 1.3];
prior = cat(3, diag([0.8, 0.3, 0.4, 0.1]), diag([1.1, 0.9, 0.2, 0.5]));
Z = [-2.4, 0.1, 2.0; -1.8, -3.2, -2.5];
[m, P, info] = ch10_jpdaf_step(c.start, prior, Z, c);
pred = reshape(c.F * c.start, [], 1);
prior8 = blkdiag(c.F * prior(:, :, 1) * c.F.' + c.Q, c.F * prior(:, :, 2) * c.F.' + c.Q);
kappa = c.clutterMean / prod(diff(c.clutterBox, 1, 2));
means = zeros(8, 0);
covs = zeros(8, 8, 0);
mass = zeros(0, 1);
for a = 0:size(Z, 2)
    for b = 0:size(Z, 2)
        if a > 0 && a == b
            continue
        end
        assignment = [a, b];
        hits = find(assignment > 0);
        n = numel(hits);
        x = pred;
        V = prior8;
        density = 1;
        if n > 0
            H = zeros(2*n, 8);
            for j = 1:n
                H(2*j-1:2*j, 4*hits(j)-3:4*hits(j)) = c.H;
            end
            noise = kron(eye(n), c.R);
            obs = reshape(Z(:, assignment(hits)), [], 1);
            res = obs - H * pred;
            S = H * prior8 * H.' + noise;
            density = exp(-0.5 * res.' * (S \ res)) / ((2*pi)^n * sqrt(det(S)));
            V = (prior8 \ eye(8) + H.' * (noise \ H)) \ eye(8);
            x = V * (prior8 \ pred + H.' * (noise \ obs));
        end
        idx = numel(mass) + 1;
        mass(idx, 1) = c.PD^n * (1 - c.PD)^(2 - n) * kappa^(size(Z, 2) - n) * density;
        means(:, idx) = x;
        covs(:, :, idx) = V;
    end
end
weight = mass / sum(mass);
fullMean = means * weight;
delta = means - fullMean;
V = sum(covs .* reshape(weight, 1, 1, []), 3) + (delta .* weight.') * delta.';
verifyEqual(testCase, m(:), fullMean, 'AbsTol', 2e-12);
verifyEqual(testCase, P, cat(3, V(1:4, 1:4), V(5:8, 5:8)), 'AbsTol', 2e-12);
verifyEqual(testCase, info.crossCovariance, V(1:4, 5:8), 'AbsTol', 2e-12);
end

function testSymmetryAndReportExclusivity(testCase)
c = ch09_mht_config();
c.PD = 0.8;
c.Q = zeros(4);
c.R = 0.5 * eye(2);
c.clutterMean = prod(diff(c.clutterBox, 1, 2)) / (2*pi);
P = repmat(diag([0.5, 0.5, 0, 0]), 1, 1, 2);
[m, ~, d] = ch10_jpdaf_step(zeros(4, 2), P, [0; 0], c);
verifyEqual(testCase, d.beta, [5, 4; 5, 4] / 9, 'AbsTol', 1e-13);
verifyEqual(testCase, d.clutterProbability, 1/9, 'AbsTol', 1e-13);
verifyEqual(testCase, m(:, 1), m(:, 2));
end

function testPermutationsAndConservation(testCase)
c = ch09_mht_config();
P = cat(3, c.initialP, 2 * c.initialP);
Z = [-1, 0.5, 2; -2, 0, -3];
[m, V, d] = ch10_jpdaf_step(c.start, P, Z, c);
order = [3, 1, 2];
[n, W, e] = ch10_jpdaf_step(fliplr(c.start), P(:, :, [2, 1]), Z(:, order), c);
verifyEqual(testCase, n, fliplr(m), 'AbsTol', 1e-12);
verifyEqual(testCase, W, V(:, :, [2, 1]), 'AbsTol', 1e-12);
verifyEqual(testCase, e.beta, d.beta([2, 1], [1, 1 + order]), 'AbsTol', 1e-12);
verifyEqual(testCase, sum(d.beta, 2), [1; 1], 'AbsTol', 1e-12);
verifyEqual(testCase, sum(d.beta(:, 2:end), 1) + d.clutterProbability, ones(1, 3), ...
    'AbsTol', 1e-12);
verifyTrue(testCase, all(d.pairs(:, 1) == 0 | d.pairs(:, 1) ~= d.pairs(:, 2)));
end

function testEmptyScanAndZeroLikelihoods(testCase)
c = ch09_mht_config();
P = repmat(c.initialP, 1, 1, 2);
[m, V, d] = ch10_jpdaf_step(c.start, P, [], c);
verifyEqual(testCase, m, c.F * c.start, 'AbsTol', 1e-13);
verifyEqual(testCase, V(:, :, 1), c.F * c.initialP * c.F.' + c.Q, 'AbsTol', 1e-13);
verifyEqual(testCase, d.beta, ones(2, 1));
verifyEmpty(testCase, d.clutterProbability);
[~, ~, o] = ch10_jpdaf_step(c.start, P, [10; 0], c);
verifyEqual(testCase, o.clutterProbability, 0);
c.PD = 0;
[~, ~, d] = ch10_jpdaf_step(c.start, P, [0; 0], c);
verifyEqual(testCase, d.beta, [1, 0; 1, 0]);
c.PD = 1;
verifyError(testCase, @() ch10_jpdaf_step(c.start, P, [], c), 'ch10:ImpossibleScan');
c.clutterMean = 0;
[~, ~, d] = ch10_jpdaf_step(c.start, P, [-1, 1; 0, 0], c);
verifyEqual(testCase, nnz(d.eventProbability), 2);
verifyEqual(testCase, d.beta(:, 1), zeros(2, 1));
end

function testCrossingReplayAndSeparation(testCase)
before = rng;
s = ch10_jpdaf("", 4);
reference = ch09_mht("", 4);
verifyEqual(testCase, rng, before);
verifyEqual(testCase, s.crossing.exchanges(:, 1:2), reference.exchanges);
verifyEqual(testCase, s.crossing.finalReversed(:, 1:2), reference.finalReversed);
for j = 1:2
    p = s.parallel(j);
    S = 1 + p.sigma^2;
    expected = 1 / (1 + exp(-4 / S));
    verifyEqual(testCase, p.probabilityLeft(2), expected, 'AbsTol', 1e-13);
    verifyEqual(testCase, p.jpdaGap(2), 2 * (1 + (2*expected - 2)/S), 'AbsTol', 1e-13);
    verifyEqual(testCase, p.gnnGap, 2 * ones(size(p.time)), 'AbsTol', 1e-13);
end
verifyLessThan(testCase, s.parallel(2).jpdaGap(end), s.parallel(1).jpdaGap(end));
one = ch10_jpdaf("", 1);
verifySize(testCase, one.crossing.summary, [3, 4]);
end
