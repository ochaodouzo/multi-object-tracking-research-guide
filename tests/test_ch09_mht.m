function tests = test_ch09_mht
%TEST_CH09_MHT Check history weights, assignment constraints and identity scoring.
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'examples')));
end

function testExactTreeAndChangedFirstDecision(testCase)
h = ch09_mht_hand();
% Independent scalar calculation. The lateral likelihoods cancel.
first = exp(-[0.4; 0.6].^2 / 2);
first = first / sum(first);
predictedA = [0.6; 1.35];
joint = first .* exp(-([-2, 2] - predictedA).^2 / (23 / 8));
joint = joint / sum(joint, 'all');
observed = accumarray(h.path, h.full.weight{2}, [2, 2]);
verifyEqual(testCase, h.full.weight{1}, first, 'AbsTol', 1e-13);
verifyEqual(testCase, observed, joint, 'AbsTol', 1e-13);
verifyEqual(testCase, h.firstGivenBoth, sum(joint, 2), 'AbsTol', 1e-13);
verifyEqual(testCase, h.path(1, :), [2, 2]);
verifyEqual(testCase, h.gnn.assignment{1}, [1, 2]);
verifyEqual(testCase, h.gnn.assignment{2}, [2, 1]);
verifyEqual(testCase, h.full.retained, [2; 4]);
verifyEqual(testCase, h.full.expanded, [2; 4]);
verifyEqual(testCase, h.gnn.expanded, [2; 2]);
end

function testOneReportWithPoissonClutter(testCase)
c = ch09_mht_config();
z = [0.75; -2];
out = ch09_mht_track({z}, c.start, c.initialP, c, 16, 0);
% Enumerate the three origin events directly in ordinary probability units.
predicted = c.F * c.start;
P = c.F * c.initialP * c.F.' + c.Q;
S = c.H * P * c.H.' + c.R;
residual = z - c.H * predicted;
pdf = exp(-0.5 * sum(residual .* (S \ residual), 1)) / (2 * pi * sqrt(det(S)));
area = prod(diff(c.clutterBox, 1, 2));
p0 = exp(-c.clutterMean);
mass = [p0 * c.clutterMean / area * (1 - c.PD)^2; ...
    p0 * c.PD * (1 - c.PD) * pdf(:)];
[~, index] = ismember(out.assignment{1}, [0, 0; 1, 0; 0, 1], 'rows');
verifyEqual(testCase, sort(index), (1:3).');
verifyEqual(testCase, out.weight{1}, mass(index) / sum(mass), 'AbsTol', 1e-13);
end

function testImpossibleEventsAndEmptyScan(testCase)
c = ch09_mht_config();
out = ch09_mht_track({[]; zeros(2, 0)}, c.start, c.initialP, c, 16, 0);
verifyEqual(testCase, out.estimate(:, :, 2), c.F^2 * c.start, 'AbsTol', 1e-12);
verifyEqual(testCase, out.retained, [1; 1]);
verifyEqual(testCase, out.assignment{1}, [0, 0]);
z = [c.clutterBox(1, 2) + 1; 0];
out = ch09_mht_track({z}, c.start, c.initialP, c, 16, 0);
verifyEqual(testCase, sortrows(out.assignment{1}), [0, 1; 1, 0]);
c.PD = 1;
verifyError(testCase, @() ch09_mht_track({[]}, c.start, c.initialP, c, 16, 0), ...
    'ch09:ImpossibleScan');
c.PD = 0;
out = ch09_mht_track({[0; 0]}, c.start, c.initialP, c, 16, 0);
verifyEqual(testCase, out.assignment{1}, [0, 0]);
verifyEqual(testCase, out.weight{1}, 1);
end

function testPrefixPermutationAndPruning(testCase)
c = ch09_mht_config();
Z = {[-1, 2, 0; -2, 0, 1]; [0.5, -0.5; 0, 0]; [3, -3; 2, 2]};
cap = 4;
floorRatio = 0.10;
a = ch09_mht_track(Z, c.start, c.initialP, c, cap, floorRatio);
prefix = ch09_mht_track(Z(1:2), c.start, c.initialP, c, cap, floorRatio);
verifyEqual(testCase, prefix.estimate, a.estimate(:, :, 1:2));
shuffled = cellfun(@fliplr, Z, 'UniformOutput', false);
b = ch09_mht_track(shuffled, c.start, c.initialP, c, cap, floorRatio);
verifyEqual(testCase, a.estimate, b.estimate, 'AbsTol', 1e-13);
verifyEqual(testCase, a.weight, b.weight);
for k = 1:numel(Z)
    pairs = a.assignment{k};
    verifyTrue(testCase, all(pairs(:, 1) ~= pairs(:, 2) | pairs(:, 1) == 0));
    verifyLessThanOrEqual(testCase, a.retained(k), cap);
    verifyGreaterThanOrEqual(testCase, min(a.weight{k}) / max(a.weight{k}), floorRatio - eps);
    verifyEqual(testCase, sum(a.weight{k}), 1, 'AbsTol', 1e-13);
    back = b.assignment{k};
    hit = back > 0;
    back(hit) = size(Z{k}, 2) + 1 - back(hit);
    verifyEqual(testCase, back, pairs);
end
end

function testExchangeCountAndTies(testCase)
time = (1:6).';
truth = zeros(4, 2, 6);
truth(1, 1, :) = [-3, -1, 0, 1, 3, 4];
truth(1, 2, :) = -truth(1, 1, :);
x = truth;
x(:, :, [3, 4]) = x(:, [2, 1], [3, 4]);
x(:, :, 5) = 0;
score = ch09_mht_score(x, truth, time, 3, 2);
verifyEqual(testCase, score.reversed([1, 2, 4, 5, 6]), [0; 0; 1; 1; 0]);
verifyTrue(testCase, isnan(score.reversed(3)));
verifyEqual(testCase, score.exchanges, 2);
verifyEqual(testCase, score.finalReversed, 0);
none = ch09_mht_score(x, truth, time, 3, 20);
verifyTrue(testCase, isnan(none.finalReversed));
end

function testPairedExperimentReplays(testCase)
a = ch09_mht("", 4);
b = ch09_mht("", 4);
verifyEqual(testCase, a.summary, b.summary);
verifyEqual(testCase, a.first.reports, b.first.reports);
verifyEqual(testCase, a.meanKept(:, 1), ones(a.config.scans, 1));
for method = 1:2
    caps = [1, a.config.cap];
    replay = ch09_mht_track(a.first.reports, a.first.initial, a.config.initialP, ...
        a.config, caps(method), a.config.relativeFloor);
    verifyEqual(testCase, replay, a.first.outputs{method});
end
end
