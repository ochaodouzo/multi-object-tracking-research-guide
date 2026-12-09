function tests = test_ch07_gaussian_sum_filter
%TEST_CH07_GAUSSIAN_SUM_FILTER Check the scalar recursion and its approximations.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'examples')));
testCase.TestData.lab = ch07_gaussian_sum_filter();
end

function testMatchedMoments(testCase)
g = ch07_mixture([realmax; 0; realmax], [-3; 99; 3], [0.25; 2; 0.25]);
verifyEqual(testCase, g.w, [0.5, 0.5]);
[m, P] = ch07_moments(g);
verifyEqual(testCase, [m, P], [0, 9.25]);
x = -8:0.002:8;
p = ch07_density(g, x);
verifyEqual(testCase, trapz(x, p), 1, 'AbsTol', 1e-12);
verifyEqual(testCase, trapz(x, x.^2 .* p), P, 'AbsTol', 1e-12);
end

function testHandCalculation(testCase)
d = testCase.TestData.lab.linear;
verifyEqual(testCase, d.post.w, [1, exp(4.8)] / (1 + exp(4.8)), 'AbsTol', 1e-14);
verifyEqual(testCase, d.post.m, [-2.2, 2.6], 'AbsTol', 1e-14);
verifyEqual(testCase, d.post.P, [0.2, 0.2], 'AbsTol', 1e-14);
verifyEqual(testCase, d.summary.mean_m, [37 / 41; 2.56081965846483], 'AbsTol', 1e-13);
verifyEqual(testCase, d.summary.variance_m2, [37 / 41; 0.386530540205992], ...
    'AbsTol', 1e-13);
end

function testPredictOnly(testCase)
g = ch07_mixture([1, 3], [-1, 2], [2, 5]);
[p, info] = ch07_gsf_step(g, [], -2, 0.25, 1, 'range');
verifyEqual(testCase, p.w, g.w);
verifyEqual(testCase, p.m, [2, -4]);
verifyEqual(testCase, p.P, [8.25, 20.25]);
verifyEmpty(testCase, info.logLikelihood);
verifyEqual(testCase, info.prior, p);
end

function testUnequalVariancesAndEvidence(testCase)
% At identical predicted means the normalization factor in each likelihood
% still matters. Check the entire density independently by Bayes' rule.
g = ch07_mixture([2, 3], [1, 1], [0.2, 3]);
[post, info] = ch07_gsf_step(g, 1.5, 1.5, 0.1, 0.4);
x = -25:0.005:25;
joint = ch07_density(info.prior, x) .* exp(-0.5 * (x - 1.5).^2 / 0.4) ...
    / sqrt(2 * pi * 0.4);
evidence = trapz(x, joint);
verifyEqual(testCase, exp(info.logEvidence), evidence, 'AbsTol', 1e-13);
verifyEqual(testCase, ch07_density(post, x), joint / evidence, 'AbsTol', 1e-13);
end

function testRepeatedReports(testCase)
% Two independent observations of a static state can be processed in any order.
g = ch07_mixture([0.4, 0.6], [-3, 2], [0.8, 0.2]);
a = ch07_gsf_step(ch07_gsf_step(g, 0.2, 1, 0, 1), 1.5, 1, 0, 0.5);
b = ch07_gsf_step(ch07_gsf_step(g, 1.5, 1, 0, 0.5), 0.2, 1, 0, 1);
verifyEqual(testCase, [a.w, a.m, a.P], [b.w, b.m, b.P], 'AbsTol', 1e-13);
end

function testLogNormalization(testCase)
% Both ordinary likelihoods underflow. Their log difference is still usable.
g = ch07_mixture([1, 1], [0, 0.01], [1, 1]);
[post, info] = ch07_gsf_step(g, 200, 1, 0, 1);
verifyEqual(testCase, exp(info.logLikelihood), [0, 0]);
verifyEqual(testCase, sum(post.w), 1, 'AbsTol', 1e-14);
verifyEqual(testCase, log(post.w(2) / post.w(1)), 0.999975, 'AbsTol', 1e-10);
verifyTrue(testCase, isfinite(info.logEvidence));
end

function testRangeSymmetryAndCusp(testCase)
symmetric = ch07_mixture([1, 1], [-3, 3], [1, 1]);
[post, info] = ch07_gsf_step(symmetric, 5, 1, 0, 0.25, 'range');
verifyEqual(testCase, info.H, [-1, 1]);
verifyEqual(testCase, post.w, [0.5, 0.5]);
verifyEqual(testCase, post.m, [-4.6, 4.6], 'AbsTol', 1e-14);
g = ch07_mixture(1, 0, 1);
verifyError(testCase, @() ch07_gsf_step(g, 5, 1, 0, 1, 'range'), 'ch07:Origin');
verifyEqual(testCase, ch07_gsf_step(g, [], 1, 0, 1, 'range'), g);
end

function testGridAgainstHalfLineIntegrals(testCase)
% Integrate each linear branch exactly over its own half-line using erfc.
for d = testCase.TestData.lab.range
    signH = [-1, 1];
    S = d.prior.P + d.R;
    r = d.z - signH * d.prior.m;
    m = d.prior.m + d.prior.P * signH .* r / S;
    P = d.prior.P * d.R / S;
    mass = exp(-0.5 * r.^2 / S) .* 0.5 .* erfc(-signH .* m / sqrt(2 * P));
    verifyEqual(testCase, d.summary.probLeft(1), mass(1) / sum(mass), 'AbsTol', 1e-7);
    verifyEqual(testCase, trapz(d.x, d.reference), 1, 'AbsTol', 1e-12);
    verifyLessThan(testCase, d.priorTV, 1e-8);
    verifyEqual(testCase, d.iekf, d.ekf);
    verifyEqual(testCase, numel(d.gsf.w), 49);
end
end

function testGridRefinement(testCase)
for d = testCase.TestData.lab.range
    x = -32:0.001:32;
    joint = exp(-0.5 * ((x - 0.5).^2 / 16 + (d.z - abs(x)).^2 / d.R));
    reference = joint / trapz(x, joint);
    tv = 0.5 * trapz(x, abs(reference - ch07_density(d.gsf, x)));
    verifyEqual(testCase, tv, d.summary.TV(4), 'AbsTol', 2e-6);
end
end

function testMomentPreservingMerge(testCase)
g = ch07_mixture([1, 3], [-1, 2], [1, 4]);
[merged, info] = ch07_reduce(g, 0, Inf);
expectedP = 0.25 * 1 + 0.75 * 4 + 0.25 * 0.75 * 9;
cost = 0.5 * (log(expectedP) - 0.75 * log(4));
verifyEqual(testCase, [merged.w, merged.m, merged.P], [1, 1.25, expectedP]);
verifyEqual(testCase, info.mergeCosts, cost, 'AbsTol', 1e-14);
verifyEqual(testCase, ch07_reduce(g, 0, cost / 2), g);
end

function testPruneAndMerge(testCase)
g = ch07_mixture([0.01, 0.4, 0.59], [100, 2, 2], [3, 1, 1]);
[r, info] = ch07_reduce(g, 0.02, 0);
verifyEqual(testCase, info.removedMass, 0.01, 'AbsTol', 1e-14);
verifyEqual(testCase, info.afterPruning, 2);
verifyEqual(testCase, [r.w, r.m, r.P], [1, 2, 1], 'AbsTol', 1e-14);
verifyError(testCase, @() ch07_reduce(g, 0.8, 0), 'ch07:PruneAll');
end

function testReductionExperiment(testCase)
d = testCase.TestData.lab.reduction;
verifyEqual(testCase, d.summary.components, [22; 18; 10; 6; 2; 1]);
[m, P] = ch07_moments(d.mixtures{1});
for k = 1:numel(d.mixtures)
    g = d.mixtures{k};
    [newM, newP] = ch07_moments(g);
    verifyEqual(testCase, [newM, newP], [m, P], 'AbsTol', 1e-12);
    verifyEqual(testCase, sum(g.w), 1, 'AbsTol', 1e-14);
    verifyTrue(testCase, all(d.diagnostics{k}.mergeCosts <= d.summary.maxCost_nats(k)));
end
verifyLessThan(testCase, d.summary.TV(end - 1), 1e-5);
verifyGreaterThan(testCase, d.summary.TV(end), 0.75);
end

function testInvalidMixturesAndReports(testCase)
verifyError(testCase, @() ch07_mixture(0, 1, 1), 'ch07:Weights');
verifyError(testCase, @() ch07_mixture([1, 1], 1, 1), 'ch07:Size');
g = ch07_mixture(1, 2, 1);
verifyError(testCase, @() ch07_gsf_step(g, [1, 2], 1, 0, 1), 'ch07:ReportSize');
verifyError(testCase, @() ch07_gsf_step(g, 1, 1, 0, 0), 'MATLAB:validators:mustBePositive');
end

function testReproducibility(testCase)
before = rng;
repeat = ch07_gaussian_sum_filter();
verifyEqual(testCase, rng, before);
verifyEqual(testCase, repeat, testCase.TestData.lab);
end
