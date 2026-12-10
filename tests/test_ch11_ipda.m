function tests = test_ch11_ipda
%TEST_CH11_IPDA Verify existence, gated event probabilities and paired trials.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'examples')));
end

function testHandEventsAndCovariance(testCase)
h = ch11_ipda_hand();
d = h.info;
verifyEqual(testCase, [d.absent, d.jointNoHit, d.jointHit], [25, 7, 40] / 72, 'AbsTol', 1e-14);
verifyEqual(testCase, [d.beta0, d.beta], [7, 40] / 47, 'AbsTol', 1e-14);
verifyEqual(testCase, exp(d.logEvidenceRatio), 47 / 25, 'AbsTol', 1e-14);
verifyEqual(testCase, h.existence, 47 / 72, 'AbsTol', 1e-14);
hit = [h.report / 2; 0; 0];
meanState = (40 / 47) * hit;
conditionalCov = (7 * 0.5 + 40 * 0.25) / 47;
rawMoment = diag([conditionalCov, conditionalCov, 0, 0]) + (40 / 47) * (hit * hit.');
verifyEqual(testCase, h.state, meanState, 'AbsTol', 1e-14);
verifyEqual(testCase, h.P, rawMoment - meanState * meanState.', 'AbsTol', 1e-13);
end

function testAgainstPoissonCountsAndReportDensities(testCase)
% Integrate mutually exclusive cases with explicit count probabilities.
c = ch08_pdaf_config();
c.PS = 0.97;
c.R = [0.8, 0.2; 0.2, 1.3];
r = 0.35;
Z = [2.8, 4.0, 3.3, 50; 0.4, 1.5, 0.8, -50];
[~, ~, post, info] = ch11_ipda_step(c.initial, c.initialP, r, Z, c);
gate = info.inGate;
m = nnz(gate);
verifyEqual(testCase, gate, [true, true, true, false]);
area = info.gateArea;
mu = c.lambda * area;
pmf = @(n) exp(-mu) * mu^n / factorial(n);
clutterDensity = pmf(m) / area^m;
prior = c.PS * r;
nu = Z(:, gate) - info.predictedState(1:2);
d2 = sum(nu .* (info.S \ nu), 1);
g = exp(-0.5 * d2) / (2 * pi * sqrt(det(info.S)));
noHit = prior * (1 - c.PD * c.PG) * clutterDensity;
hit = prior * c.PD * g * pmf(m - 1) / (m * area^(m - 1));
joint = [(1 - prior) * clutterDensity, noHit, hit];
joint = joint / sum(joint);
verifyEqual(testCase, [info.absent, info.jointNoHit, info.jointHit(gate)], joint, 'AbsTol', 1e-13);
verifyEqual(testCase, post, sum(joint(2:end)), 'AbsTol', 1e-13);
verifyEqual(testCase, info.jointHit(~gate), 0);
verifyEqual(testCase, info.jointHit, post * info.beta, 'AbsTol', 1e-14);
end

function testEmptyGateSurvivalAndSensorAvailability(testCase)
c = ch08_pdaf_config();
c.PS = 0.95;
r = 0.7;
prior = c.PS * r;
w0 = 1 - c.PD * c.PG;
[x, P, post, info] = ch11_ipda_step(c.initial, c.initialP, r, [], c);
verifyEqual(testCase, post, prior * w0 / (1 - prior + prior * w0), 'AbsTol', 1e-14);
verifyEqual(testCase, x, info.predictedState);
verifyEqual(testCase, P, info.predictedP, 'AbsTol', 1e-14);
[~, ~, outside, d] = ch11_ipda_step(c.initial, c.initialP, r, [100; -100], c);
verifyEqual(testCase, outside, post);
verifyEqual(testCase, d.jointHit, 0);
c.PD = 0;
[~, ~, unavailable, d] = ch11_ipda_step(c.initial, c.initialP, r, c.initial(1:2), c);
verifyEqual(testCase, unavailable, prior, 'AbsTol', 1e-14);
verifyEqual(testCase, d.logEvidenceRatio, 0);
end

function testPresenceLimitOrderAndExtremeEvidence(testCase)
c = ch08_pdaf_config();
c.PS = 1;
Z = [4, 2, 3; 0.2, 1, -1];
[x, P, certain, d] = ch11_ipda_step(c.initial, c.initialP, 1, Z, c);
[m, C, pda] = ch08_pdaf_step(c.initial, c.initialP, Z, c);
verifyEqual(testCase, certain, 1);
verifyEqual(testCase, x, m);
verifyEqual(testCase, P, C);
verifyEqual(testCase, d.jointHit, pda.beta);
[~, ~, post, orig] = ch11_ipda_step(c.initial, c.initialP, 0.4, Z, c);
perm = [3, 1, 2];
[y, V, reordered, shuffled] = ch11_ipda_step(c.initial, c.initialP, 0.4, Z(:, perm), c);
verifyEqual(testCase, y, x, 'AbsTol', 1e-13);
verifyEqual(testCase, V, P, 'AbsTol', 1e-13);
verifyEqual(testCase, reordered, post, 'AbsTol', 1e-14);
verifyEqual(testCase, shuffled.jointHit, orig.jointHit(perm), 'AbsTol', 1e-14);
c.lambda = 1e-250;
[~, ~, strong] = ch11_ipda_step(c.initial, c.initialP, 1e-250, Z, c);
verifyGreaterThan(testCase, strong, 0.01);
verifyLessThan(testCase, strong, 0.9);
[~, ~, impossible, z] = ch11_ipda_step(c.initial, c.initialP, 0, Z, c);
verifyEqual(testCase, [impossible, z.absent, z.jointNoHit, z.jointHit], [0, 1, 0, 0, 0, 0]);
c.PS = 0;
[~, ~, gone] = ch11_ipda_step(c.initial, c.initialP, 0.5, Z, c);
verifyEqual(testCase, gone, 0);
end

function testPairedStudyAndFirstDecision(testCase)
before = rng;
a = ch11_ipda("", 8);
b = ch11_ipda("", 8);
verifyEqual(testCase, rng, before);
verifyEqual(testCase, a, b);
s = a.candidates;
verifySize(testCase, s.probability, [13, 8, 2]);
verifyEqual(testCase, s.probability(1, :, :), 0.5 * ones(1, 8, 2));
observed = zeros(2, 3);
for truth = 1:2
    for j = 1:s.pairs
        p = s.probability(:, j, truth);
        up = min([Inf; find(p >= s.high)]);
        down = min([Inf; find(p <= s.low)]);
        observed(truth, :) = observed(truth, :) + [up < down, down < up, isinf(min(up, down))];
    end
end
verifyEqual(testCase, s.decisions{:, 2:4}, observed);
positive = squeeze(s.probability(end, :, 1));
negative = squeeze(s.probability(end, :, 2));
verifyEqual(testCase, s.brier, (mean((1 - positive).^2) + mean(negative.^2)) / 2, 'AbsTol', 1e-14);
verifyEqual(testCase, a.empty.existence(:, 2), 0.9 * a.empty.PS.^a.empty.scan, 'AbsTol', 1e-14);
end
