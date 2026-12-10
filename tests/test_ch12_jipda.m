function tests = test_ch12_jipda
%TEST_CH12_JIPDA Check the full-scan joint update and independent reference.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'examples')));
end

function testHandAndCountDependence(testCase)
h = ch12_jipda_hand();
[~, order] = sortrows(h.info.pairs);
verifyEqual(testCase, h.info.eventProbability(order), [3; 4; 4] / 11, 'AbsTol', 2e-14);
verifyEqual(testCase, h.info.clutterProbability, 3 / 11, 'AbsTol', 1e-14);
verifyEqual(testCase, h.info.assignment, repmat([7, 4] / 11, 2, 1), 'AbsTol', 2e-14);
verifyEqual(testCase, h.info.beta, repmat([7, 24] / 31, 2, 1), 'AbsTol', 2e-14);
verifyEqual(testCase, h.existence, [31; 31] / 66, 'AbsTol', 2e-14);
verifyEqual(testCase, h.state(1, :), [-1, 1] * sqrt(2 * log(2)) * 19 / 31, 'AbsTol', 2e-14);
verifyEqual(testCase, h.info.cardinality, [25, 90, 17] / 132, 'AbsTol', 2e-14);
verifyLessThan(testCase, h.info.cardinality(3), prod(h.existence));
verifyEqual(testCase, h.info.cardinality * [0; 1; 2], sum(h.existence), 'AbsTol', 2e-14);
end

function testAgainstExplicitPresenceAndAssociationEvents(testCase)
% Enumerate absent, present/missed and present/hit as distinct local states.
c = ch09_mht_config();
c.PS = 0.93;
c.R = [0.7, 0.12; 0.12, 1.4];
c.clutterBox = [-3, 3; -3, 3];
c.clutterMean = 2;
prior = [0.36; 0.74];
x = [-1, 0.7; -0.4, 0.8; 0.2, -0.1; 0.1, 0.3];
P = cat(3, c.initialP, 1.5 * c.initialP);
Z = [0.3, -1.1, 0.5; 0.4, -0.8, 0.2];
[m, V, r, d] = ch12_jipda_step(x, P, prior, Z, c);
[mRef, VRef, rRef, counts, links] = explicitPosterior(x, P, c.PS * prior, Z, c);
verifyEqual(testCase, m, mRef, 'AbsTol', 2e-12);
verifyEqual(testCase, V, VRef, 'AbsTol', 2e-12);
verifyEqual(testCase, r, rRef, 'AbsTol', 2e-12);
verifyEqual(testCase, d.cardinality, counts, 'AbsTol', 2e-12);
verifyEqual(testCase, d.assignment, links, 'AbsTol', 2e-12);
verifyEqual(testCase, sum(d.assignment(:, 2:end), 1) + d.clutterProbability, ones(1, 3), 'AbsTol', 1e-13);
end

function [m, V, r, card, links] = explicitPosterior(x, P, prior, Z, c)
n = size(Z, 2);
% Column one is absent, column two is a miss, then one per actual report.
weights = zeros(2, n + 2);
means = zeros(4, n + 2, 2);
covs = zeros(4, 4, n + 2, 2);
for i = 1:2
    predicted = c.F * x(:, i);
    C = c.F * P(:, :, i) * c.F.' + c.Q;
    S = c.H * C * c.H.' + c.R;
    W = (C * c.H.') / S;
    innovation = Z - c.H * predicted;
    d2 = sum(innovation .* (S \ innovation), 1);
    density = exp(-0.5 * d2) / (2 * pi * sqrt(det(S)));
    weights(i, :) = [1 - prior(i), prior(i) * (1 - c.PD), prior(i) * c.PD * density];
    means(:, 2:end, i) = [predicted, predicted + W * innovation];
    covs(:, :, 2, i) = C;
    covs(:, :, 3:end, i) = repmat(C - W * S * W.', 1, 1, n);
end
total = 0;
r = zeros(2, 1);
card = zeros(1, 3);
links = zeros(2, n + 1);
m = zeros(4, 2);
V = zeros(4, 4, 2);
area = prod(c.clutterBox(:, 2) - c.clutterBox(:, 1));
intensity = c.clutterMean / area;
for a = 1:(n + 2)
    for b = 1:(n + 2)
        if a > 2 && a == b
            continue
        end
        event = [a, b];
        unused = n - nnz(event > 2);
        mass = weights(1, a) * weights(2, b) * intensity^unused;
        total = total + mass;
        present = event > 1;
        countIndex = 1 + nnz(present);
        card(countIndex) = card(countIndex) + mass;
        for i = 1:2
            assoc = max(1, event(i) - 1);
            links(i, assoc) = links(i, assoc) + mass;
            if present(i)
                r(i) = r(i) + mass;
                y = means(:, event(i), i);
                m(:, i) = m(:, i) + mass * y;
                V(:, :, i) = V(:, :, i) + mass * (covs(:, :, event(i), i) + y * y.');
            end
        end
    end
end
for i = 1:2
    m(:, i) = m(:, i) / r(i);
    V(:, :, i) = V(:, :, i) / r(i) - m(:, i) * m(:, i).';
end
r = r / total;
card = card / total;
links = links / total;
end

function testReductionsAndSymmetry(testCase)
h = ch12_jipda_hand();
c = h.config;
Z = [-0.4, 0.8; 0.1, 0.2];
[x, P, r, d] = ch12_jipda_step(h.previous, h.previousP, [1; 1], Z, c);
[x10, P10, d10] = ch10_jpdaf_step(h.previous, h.previousP, Z, c);
verifyEqual(testCase, r, [1; 1]);
verifyEqual(testCase, x, x10, 'AbsTol', 1e-13);
verifyEqual(testCase, P, P10, 'AbsTol', 1e-13);
verifyEqual(testCase, d.beta, d10.beta, 'AbsTol', 1e-13);
verifyEqual(testCase, d.cardinality, [0, 0, 1], 'AbsTol', 1e-13);
[~, ~, single, one] = ch12_jipda_step(h.previous, h.previousP, [0.5; 0], h.report, c);
verifyEqual(testCase, single, [9 / 14; 0], 'AbsTol', 1e-13);
verifyEqual(testCase, one.assignment(:, 2), [4 / 7; 0], 'AbsTol', 1e-13);
verifyEqual(testCase, one.beta(2, :), [0, 0]);
prior = [0.35; 0.8];
[x, P, r, d] = ch12_jipda_step(h.previous, h.previousP, prior, Z, c);
[y, V, p, perm] = ch12_jipda_step(fliplr(h.previous), flip(h.previousP, 3), ...
    flip(prior), fliplr(Z), c);
verifyEqual(testCase, y, fliplr(x), 'AbsTol', 1e-13);
verifyEqual(testCase, V, flip(P, 3), 'AbsTol', 1e-13);
verifyEqual(testCase, p, flip(r), 'AbsTol', 1e-13);
verifyEqual(testCase, perm.assignment, d.assignment([2,1], [1,3,2]), 'AbsTol', 1e-13);
end

function testEmptyAndImpossibleEvents(testCase)
h = ch12_jipda_hand();
c = h.config;
c.PS = 0.9;
[~, ~, r, d] = ch12_jipda_step(h.previous, h.previousP, h.prior, [], c);
p = c.PS * h.prior;
expected = p * (1 - c.PD) ./ (1 - p * c.PD);
verifyEqual(testCase, r, expected, 'AbsTol', 1e-14);
verifyEqual(testCase, d.beta, ones(2, 1));
verifyEqual(testCase, d.cardinality(3), prod(expected), 'AbsTol', 1e-14);
c.PD = 0;
[~, ~, r] = ch12_jipda_step(h.previous, h.previousP, h.prior, h.report, c);
verifyEqual(testCase, r, p, 'AbsTol', 1e-14);
c.PS = 1;
c.PD = 1;
c.clutterMean = 0;
[~, ~, r, d] = ch12_jipda_step(h.previous, h.previousP, [1; 0], [3; 0], c);
verifyEqual(testCase, r, [1; 0]);
verifyEqual(testCase, d.assignment, [0, 1; 1, 0]);
verifyError(testCase, @() ch12_jipda_step(h.previous, h.previousP, [1; 1], h.report, c), ...
    'ch12:ImpossibleScan');
end

function testPairedRideScoresAndReproducibility(testCase)
before = rng;
a = ch12_jipda("", 3);
b = ch12_jipda("", 3);
verifyEqual(testCase, rng, before);
verifyEqual(testCase, a, b);
s = a.rides;
verifySize(testCase, s.probability, [2, 9, 2, 12]);
truthCount = sum(s.truthPresent, 1);
verifyEqual(testCase, [nnz(truthCount == 0), nnz(truthCount == 1), nnz(truthCount == 2)], [3, 6, 3]);
for j = 1:2
    final = squeeze(s.probability(:, end, j, :));
    verifyEqual(testCase, s.summary.existenceBrier(j), mean((final - s.truthPresent).^2, 'all'), ...
        'AbsTol', 1e-14);
    verifyEqual(testCase, s.summary.countRMSE(j), sqrt(mean((sum(final, 1) - truthCount).^2)), ...
        'AbsTol', 1e-14);
end
verifyEqual(testCase, a.geometry.jointHit(1, :), [8, 8] / 19, 'AbsTol', 1e-14);
verifyEqual(testCase, a.geometry.independentHit(1, :), [8, 8] / 11, 'AbsTol', 1e-14);
end
