function [lab, figures] = ch12_jipda(outputDir, repetitions)
%CH12_JIPDA Study competition between two tentative tracks using base MATLAB.
%   LAB = ch12_jipda() runs the hand example, a separation sweep and 120
%   paired repetitions of four presence patterns. LAB = ch12_jipda("", 4)
%   runs four repetitions. Request a second output to draw the three figures
%   or specify an output directory to export the PNGs and vector PDF.

arguments
    outputDir (1, 1) string = ""
    repetitions (1, 1) double {mustBeInteger, mustBeFinite, mustBePositive} = 120
end
lab.hand = ch12_jipda_hand();
lab.geometry = separationStudy(lab.hand);
lab.rides = rideStudy(repetitions);
if nargout ~= 1 || strlength(outputDir) > 0
    figures = ch12_jipda_figures(lab, outputDir);
end
end

function study = separationStudy(hand)
study.distance = (0:0.125:4).';
n = numel(study.distance);
study.jointHit = zeros(n, 2);
study.independentHit = zeros(n, 2);
study.clutter = zeros(n, 1);
for k = 1:n
    x = hand.previous;
    x(1, :) = [0, study.distance(k)];
    [~, ~, ~, info] = ch12_jipda_step(x, hand.previousP, hand.prior, hand.report, hand.config);
    [~, ~, ~, separate] = independentStep(x, hand.previousP, hand.prior, hand.report, hand.config);
    study.jointHit(k, :) = info.assignment(:, 2).';
    study.independentHit(k, :) = separate.';
    study.clutter(k) = info.clutterProbability;
end
end

function study = rideStudy(repetitions)
c = ch09_mht_config();
c.start = [-0.30, 0.30; 0, 0; -0.14, 0.14; 0.65, 0.65];
c.initialP = diag([0.5, 0.5, 0.08, 0.08].^2);
c.Q = zeros(4);
c.R = 1.2^2 * eye(2);
c.PD = 0.85;
c.PS = 1;
c.scans = 8;
c.clutterBox = [-12, 12; -10, 16];
c.clutterMean = 3;
c.seed = 2004;
stream = RandStream('mt19937ar', 'Seed', c.seed);
patterns = logical([0, 0; 1, 0; 0, 1; 1, 1]);
truthPresent = repmat(patterns.', 1, repetitions);
numRecords = size(truthPresent, 2);
probability = zeros(2, c.scans + 1, 2, numRecords);
L = chol(c.initialP, 'lower');
for trial = 1:repetitions
    initial = c.start + L * randn(stream, 4, 2);
    truth = zeros(4, 2, c.scans);
    x = initial;
    for k = 1:c.scans
        x = c.F * x;
        truth(:, :, k) = x;
    end
    [reports, origin] = observeCyclistReports(stream, truth, c);
    for group = 1:size(patterns, 1)
        record = (trial - 1) * size(patterns, 1) + group;
        scans = reports;
        for k = 1:c.scans
            keep = origin{k} == 0 | (patterns(group, 1) & origin{k} == 1) ...
                | (patterns(group, 2) & origin{k} == 2);
            scans{k} = reports{k}(:, keep);
        end
        probability(:, :, :, record) = trackCandidates(scans, c);
    end
end
truthCount = sum(truthPresent, 1);
estimatedCount = reshape(sum(probability, 1), c.scans + 1, 2, numRecords);
study.meanCount = zeros(c.scans + 1, 2, 3);
for count = 0:2
    study.meanCount(:, :, count + 1) = mean(estimatedCount(:, :, truthCount == count), 3);
end
brier = zeros(2, 1);
countRMSE = zeros(2, 1);
bothHighWhenOne = zeros(2, 1);
for method = 1:2
    p = reshape(probability(:, end, method, :), 2, numRecords);
    brier(method) = mean((p - truthPresent).^2, 'all');
    countRMSE(method) = sqrt(mean((sum(p, 1) - truthCount).^2));
    bothHighWhenOne(method) = nnz(all(p(:, truthCount == 1) >= 0.90, 1));
end
study.scan = (0:c.scans).';
study.method = ["Separate IPDA"; "JIPDA"];
study.summary = table(study.method, brier, countRMSE, bothHighWhenOne, ...
    'VariableNames', {'method', 'existenceBrier', 'countRMSE', 'bothHighWhenOne'});
study.truthPresent = truthPresent;
study.probability = probability;
study.repetitions = repetitions;
study.config = c;
end

function trace = trackCandidates(scans, c)
n = numel(scans);
trace = zeros(2, n + 1, 2);
for method = 1:2
    x = c.start;
    P = repmat(c.initialP, 1, 1, 2);
    r = [0.5; 0.5];
    trace(:, 1, method) = r;
    for k = 1:n
        if method == 1
            [x, P, r] = independentStep(x, P, r, scans{k}, c);
        else
            [x, P, r] = ch12_jipda_step(x, P, r, scans{k}, c);
        end
        trace(:, k + 1, method) = r;
    end
end
end

function [state, P, r, hit] = independentStep(previous, previousP, previousR, Z, c)
% Give each filter its own copy of the scan. A zero competing prior reduces
% the full-scan model to single-candidate IPDA with the same clutter law.
state = zeros(4, 2);
P = zeros(4, 4, 2);
r = zeros(2, 1);
if nargout > 3
    hit = zeros(2, size(Z, 2));
end
for i = 1:2
    prior = zeros(2, 1);
    prior(i) = previousR(i);
    if nargout > 3
        [x, C, post, info] = ch12_jipda_step(previous, previousP, prior, Z, c);
        hit(i, :) = info.assignment(i, 2:end);
    else
        [x, C, post] = ch12_jipda_step(previous, previousP, prior, Z, c);
    end
    state(:, i) = x(:, i);
    P(:, :, i) = C(:, :, i);
    r(i) = post(i);
end
end
