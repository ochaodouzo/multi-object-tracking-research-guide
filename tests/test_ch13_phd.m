function tests = test_ch13_phd
%TEST_CH13_PHD Verify first moments, Poisson conditioning and paired scores.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'examples')));
end

function testTwoCellsAndRepeatedReports(testCase)
h = ch13_phd_hand();
d = h.info;
tol = 2e-14;
verifyEqual(testCase, d.survivors, [0.6; 0.4], 'AbsTol', tol);
verifyEqual(testCase, d.predicted, [1; 0.5], 'AbsTol', tol);
verifyEqual(testCase, d.reportRate, [0.8; 0.7], 'AbsTol', tol);
verifyEqual(testCase, [d.cellGivenReport(1, :), d.clutterGivenReport(1)], [6, 1, 1]/8, 'AbsTol', tol);
verifyEqual(testCase, d.missed, [0.2; 0.1], 'AbsTol', tol);
verifyEqual(testCase, h.mass, [0.95; 0.225], 'AbsTol', tol);
verifyEqual(testCase, h.twoReports, [1.7; 0.35], 'AbsTol', tol);
verifyEqual(testCase, h.twoReports - h.mass, d.cellGivenReport(1, :).', 'AbsTol', tol);
verifyEqual(testCase, ch13_phd_step(h.previous, h.birth, [], h.model), d.missed, 'AbsTol', tol);
end

function testIndependentCountLikelihood(testCase)
% Compute P(y | n1,n2) by convolution of per-rider and clutter count laws.
h = ch13_phd_hand();
c = h.model;
c.survival = [0.9; 0.55];
c.detection = [0.65; 0.85];
c.response = [0.8, 0.25; 0.2, 0.75];
c.clutter = [0.2; 0.3];
prior = [0.45; 0.3];
birth = [0.08; 0.05];
y = [2; 1];
[mass, d] = ch13_phd_step(prior, birth, y, c);
p = birth + c.transition * diag(c.survival) * prior;
verifyEqual(testCase, d.predicted, p, 'AbsTol', 1e-14);
pmf = @(rate, k) exp(-rate) * rate.^k ./ factorial(k);
base = pmf(c.clutter(1), (0:y(1)).') * pmf(c.clutter(2), 0:y(2));
kernel = zeros(2, 2, 2);
for i = 1:2
    hit = c.detection(i) * c.response(:, i);
    kernel(:, :, i) = [1 - c.detection(i), hit(2); hit(1), 0];
end
normalizer = 0;
firstMoment = zeros(2, 1);
% Both Poisson means are below 0.5. Beyond 16 the omitted mass is < 1e-19.
for n1 = 0:16
    likelihood = base;
    for n2 = 0:16
        joint = pmf(p(1), n1) * pmf(p(2), n2) * likelihood(end, end);
        normalizer = normalizer + joint;
        firstMoment = firstMoment + joint * [n1; n2];
        next = conv2(likelihood, kernel(:, :, 2));
        likelihood = next(1:y(1)+1, 1:y(2)+1);
    end
    next = conv2(base, kernel(:, :, 1));
    base = next(1:y(1)+1, 1:y(2)+1);
end
verifyEqual(testCase, mass, firstMoment / normalizer, 'AbsTol', 2e-13);
end

function testRectangularSensorAndRateConservation(testCase)
c.transition = [0.8, 0.3; 0.2, 0.7];
c.survival = [0.3; 0.9];
c.detection = [0.7; 1];
c.response = [0.2, 0.6; 0.7, 0.1; 0.1, 0.3];
c.clutter = [0.1; 0.2; 0.3];
previous = [1.2; 0.7];
birth = [0.1; 0.25];
y = [1; 0; 2];
[m, d] = ch13_phd_step(previous, birth, y, c);
verifyEqual(testCase, sum(d.cellGivenReport, 2) + d.clutterGivenReport, ones(3,1), 'AbsTol', 1e-14);
verifyEqual(testCase, d.missed + d.cellGivenReport.' * d.reportRate, d.predicted, 'AbsTol', 1e-14);
perm = [3, 1, 2];
c.response = c.response(perm, [2,1]);
c.clutter = c.clutter(perm);
c.detection = flip(c.detection);
c.survival = flip(c.survival);
c.transition = c.transition([2,1], [2,1]);
z = ch13_phd_step(flip(previous), flip(birth), y(perm), c);
verifyEqual(testCase, z, flip(m), 'AbsTol', 2e-14);
end

function testEmptyImpossibleAndPerfectScans(testCase)
c = struct('transition', eye(2), 'survival', [0; 1], 'response', eye(2), ...
    'detection', [1; 1], 'clutter', [0; 0]);
birth = [0.2; 0];
[m, d] = ch13_phd_step([9; 1], birth, [3; 2], c);
verifyEqual(testCase, d.predicted, [0.2; 1], 'AbsTol', 1e-14);
verifyEqual(testCase, m, [3; 2]);
verifyEqual(testCase, ch13_phd_step([9; 1], birth, [], c), [0; 0]);
verifyError(testCase, @() ch13_phd_step([9; 0], birth, [0; 1], c), 'ch13:ImpossibleScan');
[zero, info] = ch13_phd_step([0; 0], [0; 0], [], c);
verifyEqual(testCase, zero, [0; 0]);
verifyEqual(testCase, info.cellGivenReport, zeros(2));
c.detection = [0; 0];
c.clutter = [0.1; 0.1];
verifyEqual(testCase, ch13_phd_step([9; 1], birth, [8; 7], c), [0.2; 1]);
c.response(1, 1) = 0.5;
verifyError(testCase, @() ch13_phd_step([9; 1], birth, [], c), 'ch13:ProbabilityMatrix');
end

function testPriorsWithTheSameIntensity(testCase)
lab = ch13_phd("", 1);
s = lab.empty;
verifyEqual(testCase, sum(s.countLaw, 2), ones(3,1), 'AbsTol', 1e-14);
idx = find(abs(s.detection - 0.8) < 1e-12);
verifyEqual(testCase, s.meanAfterEmpty(idx, :), [1, 1/13, 0.2], 'AbsTol', 1e-14);
verifyEqual(testCase, s.meanAfterEmpty(1, :), [1, 1, 1], 'AbsTol', 1e-14);
end

function testPairedScoresAndSupport(testCase)
before = rng;
a = ch13_phd("", 4);
b = ch13_phd("", 4);
verifyEqual(testCase, rng, before);
verifyEqual(testCase, a, b);
s = a.route;
verifySize(testCase, s.estimates, [12, 24, 4, 2]);
verifyEqual(testCase, s.estimates(:, 1:4, :, 1), s.estimates(:, 1:4, :, 2));
verifyEqual(testCase, s.estimates(8:end, 1:7, :, 2), zeros(5, 7, 4));
verifyGreaterThanOrEqual(testCase, min(s.estimates(:)), 0);
for j = 1:2
    errorByCell = s.estimates(:, :, :, j) - s.truth;
    totalError = sum(errorByCell, 1);
    sideError = sum(errorByCell(s.sideCell:end, s.sideOpen, :), 1);
    verifyEqual(testCase, s.summary.wholeRMSE(j), sqrt(mean(totalError.^2, 'all')), 'AbsTol', 1e-13);
    verifyEqual(testCase, s.summary.downstreamRMSE(j), sqrt(mean(sideError.^2, 'all')), 'AbsTol', 1e-13);
    verifyEqual(testCase, s.summary.downstreamBias(j), mean(sideError, 'all'), 'AbsTol', 1e-13);
end
end
