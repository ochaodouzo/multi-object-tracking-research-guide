function tests = test_ch14_gmphd
%TEST_CH14_GMPHD Verify Gaussian PHD updates, moment matching and paired errors.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'examples')));
end

function testHandUpdateAndCount(tc)
h = ch14_gmphd_hand();
s = h.info;
tol = 2e-14;
verifyEqual(tc, s.predicted.w, [0.8, 0.4], 'AbsTol', tol);
verifyEqual(tc, s.predicted.m, [0, 2]);
verifyEqual(tc, s.predicted.P(:), [1; 1]);
verifyEqual(tc, exp(s.logReportIntensity), 1.2*h.q, 'AbsTol', tol);
verifyEqual(tc, [s.reportWeights; s.clutterProbability], [0.5; 0.25; 0.25], 'AbsTol', tol);
verifyEqual(tc, h.post.w, [0.2, 0.1, 0.5, 0.25], 'AbsTol', tol);
verifyEqual(tc, h.post.m, [0, 2, 0.5, 1.5], 'AbsTol', tol);
verifyEqual(tc, h.post.P(:), [1; 1; 0.5; 0.5], 'AbsTol', tol);
verifyEqual(tc, sum(h.post.w), 1.05, 'AbsTol', tol);
end

function testPointwiseAgreementWithIntegratedPhd(tc)
% Direct scalar PHD update. Integrate evidence on a fine grid without using
% any Gaussian product or Kalman-update formulas.
pdf = @(x,m,v) exp(-0.5*(x-m).^2./v) ./ sqrt(2*pi*v);
c = struct('F', 0.95, 'Q', 0.24, 'H', 1.2, 'R', 0.45, 'pS', 0.85, 'pD', 0.72);
g = ch14_gmphd_mixture([1.25, 0.45], [-1.5, 2.2], reshape([0.8, 0.65],1,1,[]));
birth = ch14_gmphd_mixture(0.2, 4, 0.9);
z = [-0.4, 3.1];
clutter = [0.04, 0.11];
[out, d] = ch14_gmphd_step(g, birth, z, c, clutter);
x = -15:0.005:18;
prior = birth.w * pdf(x,birth.m,birth.P);
for j = 1:numel(g.w)
    prior = prior + c.pS*g.w(j)*pdf(x, c.F*g.m(j), c.F^2*g.P(j)+c.Q);
end
posterior = (1-c.pD)*prior;
for j = 1:numel(z)
    joint = c.pD * prior .* pdf(z(j), c.H*x, c.R);
    evidence = clutter(j) + trapz(x, joint);
    posterior = posterior + joint / evidence;
    verifyEqual(tc, exp(d.logReportIntensity(j)), evidence, 'AbsTol', 2e-13);
end
actual = zeros(size(x));
for j = 1:numel(out.w)
    actual = actual + out.w(j)*pdf(x, out.m(j), out.P(j));
end
verifyEqual(tc, actual, posterior, 'AbsTol', 2e-13);
verifyEqual(tc, sum(out.w), trapz(x, posterior), 'AbsTol', 2e-13);
verifyEqual(tc, sum(out.w), sum(d.missedWeights) + sum(1-d.clutterProbability), 'AbsTol', 2e-13);
end

function testVectorReportAndUnderflow(tc)
H = [1, -0.15; 0.35, 1];
R = [0.6, 0.13; 0.13, 0.4];
c = struct('F', eye(2), 'Q', zeros(2), 'H', H, 'R', R, 'pS', 1, 'pD', 1);
g = ch14_gmphd_mixture(1.8, [2; -0.2], [1.5, 0.27; 0.27, 0.8]);
z = [3, -0.5; 0.5, -0.4];
out = ch14_gmphd_step(g, [], z, c, 0);
precision = (g.P \ eye(2)) + H.'*(R\H);
expectedP = precision \ eye(2);
expectedMean = precision \ ((g.P \ g.m) + H.'*(R\z));
verifyEqual(tc, out.w, [1, 1], 'AbsTol', 1e-14);
verifyEqual(tc, out.m, expectedMean, 'AbsTol', 1e-13);
verifyEqual(tc, out.P, repmat(expectedP,1,1,2), 'AbsTol', 1e-13);
flipOut = ch14_gmphd_step(g, [], fliplr(z), c, 0);
verifyEqual(tc, flipOut.m, fliplr(out.m), 'AbsTol', 1e-13);
[far, info] = ch14_gmphd_step(g, [], [500; -500], c, 0);
verifyEqual(tc, far.w, 1);
verifyLessThan(tc, info.logReportIntensity, log(realmin));
end

function testEmptyScansBirthsAndImpossibleReports(tc)
h = ch14_gmphd_hand();
c = h.model;
empty = ch14_gmphd_step([], [], [0,1], c, [0.1,0.2]);
verifyEmpty(tc, empty.w);
verifySize(tc, empty.P, [1,1,0]);
verifyError(tc, @() ch14_gmphd_step([], [], 1, c, 0), 'ch14:ImpossibleReport');
out = ch14_gmphd_step(h.previous, h.birth, [], c, []);
verifyEqual(tc, out.w, h.info.missedWeights, 'AbsTol', 1e-14);
c.pS = 0; c.pD = 0; c.F = 0; c.Q = 0;
verifyEqual(tc, ch14_gmphd_step(h.previous, h.birth, 7, c, 0.1), h.birth);
verifyError(tc, @() ch14_gmphd_step([], h.birth, 0, c, 0), 'ch14:ImpossibleReport');
verifyError(tc, @() ch14_gmphd_step([], h.birth, [1,2], c, [1,2,3]), 'ch14:ClutterSize');
verifyError(tc, @() ch14_gmphd_mixture(1, [1;2], [1,0;0,-1]), 'ch14:Covariance');
end

function testMomentMatchingAndMassLoss(tc)
% The wide candidate accepts the narrow seed under its own covariance.
g = ch14_gmphd_mixture([0.65,0.3,0.02,0.01], [0,1.5,8,-7], reshape([0.25,4,0.5,1],1,1,[]));
[out, info] = ch14_gmphd_reduce(g, 0.01, 1, 1);
verifyEqual(tc, info.prunedMass, 0.01);
verifyEqual(tc, info.cappedMass, 0.02);
verifyEqual(tc, info.mergedGroups, 2);
verifyEqual(tc, out.w, 0.95, 'AbsTol', 1e-14);
verifyEqual(tc, out.w*out.m, 0.3*1.5, 'AbsTol', 1e-14);
verifyEqual(tc, out.w*(out.P+out.m^2), 0.65*0.25+0.3*(4+1.5^2), 'AbsTol', 1e-14);
verifyEqual(tc, sum(g.w), out.w + info.prunedMass + info.cappedMass, 'AbsTol', 1e-14);
empty = ch14_gmphd_reduce(g, 1, 4, 1);
verifyEmpty(tc, empty.w);
end

function testPairedStudyAndExtraction(tc)
before = rng;
lab = ch14_gmphd("", 3);
verifyEqual(tc, rng, before);
verifyEqual(tc, ch14_gmphd("", 3), lab);
m = lab.merge;
verifyEqual(tc, m.merged.w, 1.8, 'AbsTol', 2e-14);
verifyEqual(tc, [m.merged.m, m.merged.P], [0, 4.25], 'AbsTol', 2e-14);
verifyEqual(tc, m.localMass, [0.00242930048410487, 0.344942719353881], 'AbsTol', 2e-14);
r = lab.rides;
verifySize(tc, r.counts, [20, 3, 2]);
for j = 1:2
    verifyEqual(tc, r.summary.countRMSE(j), sqrt(mean((r.counts(:,:,j)-2).^2,'all')), 'AbsTol', 1e-13);
    verifyEqual(tc, r.summary.meanOSPA(j), mean(r.ospa(:,:,j),'all'), 'AbsTol', 1e-13);
    for k = r.scan
        estimates = r.example{k,j};
        verifyEqual(tc, r.extracted(k,1,j), numel(estimates));
        % Start with all unmatched, then maximize the saving from two
        % distinct matches. Padding supplies dummy estimates when needed.
        n = numel(estimates);
        savings = max(0, r.cutoff - abs(r.truth(:,k) - estimates));
        savings(:,end+1:end+2) = 0;
        best = 0;
        for i = 1:size(savings,2)
            available = (1:size(savings,2)) ~= i;
            best = max(best, savings(1,i) + max(savings(2,available)));
        end
        verifyEqual(tc, r.ospa(k,1,j), r.cutoff-best/max(2,n), 'AbsTol', 1e-13);
    end
end
end
