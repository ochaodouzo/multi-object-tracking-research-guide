function [lab, figures] = ch10_jpdaf(outputDir, trials)
%CH10_JPDAF Study joint association, identity and the separation of two tracks.
%   LAB = ch10_jpdaf() runs the hand example, the 240 Chapter 9 rides and
%   a controlled parallel ride using base MATLAB. A private stream drives
%   all random draws. LAB = ch10_jpdaf("", 8) runs a short comparison.
%   [LAB, FIGURES] = ch10_jpdaf() also plots the results.
%   ch10_jpdaf("figures") exports three PNGs and a three-page vector PDF.

arguments
    outputDir (1, 1) string = ""
    trials (1, 1) double {mustBeInteger, mustBeFinite, mustBePositive} = 240
end
c = ch09_mht_config();
lab.config = c;
lab.hand = ch10_jpdaf_hand();
lab.crossing = crossingStudy(c, trials);
lab.parallel = parallelStudy(c);
if nargout ~= 1 || strlength(outputDir) > 0
    figures = ch10_jpdaf_figures(lab, outputDir);
end
end

function study = crossingStudy(c, trials)
stream = RandStream('mt19937ar', 'Seed', c.seed);
time = (1:c.scans).' * c.dt;
truth = repmat(c.start, 1, 1, c.scans);
for k = 1:c.scans
    truth(1:2, :, k) = c.start(1:2, :) + time(k) * c.start(3:4, :);
end
methods = ["GNN"; "MHT"; "JPDAF"];
exchanges = zeros(trials, 3);
finalReversed = zeros(trials, 3);
squaredError = zeros(trials, 3);
separation = zeros(c.scans, 3, trials);
reversed = NaN(c.scans, 3, trials);
for ride = 1:trials
    initial = c.start + chol(c.initialP, 'lower') * randn(stream, 4, 2);
    reports = observeCyclistReports(stream, truth, c);
    gnn = ch09_mht_track(reports, initial, c.initialP, c, 1, c.relativeFloor);
    mht = ch09_mht_track(reports, initial, c.initialP, c, c.cap, c.relativeFloor);
    jpda = filterRide(reports, initial, c);
    estimates = {gnn.estimate, mht.estimate, jpda};
    for method = 1:numel(methods)
        x = estimates{method};
        score = ch09_mht_score(x, truth, time, c.crossingTime, c.minSeparation);
        exchanges(ride, method) = score.exchanges;
        finalReversed(ride, method) = score.finalReversed;
        reversed(:, method, ride) = score.reversed;
        separation(:, method, ride) = trackSeparation(x);
        err = x(1:2, :, :) - truth(1:2, :, :);
        squaredError(ride, method) = mean(sum(err.^2, 1), 'all');
    end
end
study.time = time;
study.trueGap = trackSeparation(truth);
study.meanGap = mean(separation, 3);
study.reversedRate = mean(reversed, 3, 'omitnan');
study.exchanges = exchanges;
study.finalReversed = finalReversed;
study.squaredError = squaredError;
study.summary = table(methods, sum(exchanges, 1).', sum(finalReversed, 1).', ...
    sqrt(mean(squaredError, 1)).', 'VariableNames', ...
    {'method', 'pairExchanges', 'finalReversedRides', 'labelledPositionRMSE_m'});
end

function [estimate, beta] = filterRide(reports, initial, c)
n = numel(reports);
estimate = zeros(4, 2, n);
state = initial;
P = repmat(c.initialP, 1, 1, 2);
if nargout > 1
    beta = cell(n, 1);
end
for k = 1:n
    if nargout > 1
        [state, P, info] = ch10_jpdaf_step(state, P, reports{k}, c);
        beta{k} = info.beta;
    else
        [state, P] = ch10_jpdaf_step(state, P, reports{k}, c);
    end
    estimate(:, :, k) = state;
end
end

function gap = trackSeparation(x)
gap = reshape(vecnorm(x(1:2, 1, :) - x(1:2, 2, :), 2, 1), [], 1);
end

function results = parallelStudy(c)
% Prescribe the same reports at both noise settings to isolate averaging.
c.Q = zeros(4);
c.PD = 1;
c.clutterMean = 0;
c.initialP = diag([1, 1, 0, 0]);
n = 20;
initial = [-1, 1; 0, 0; 0, 0; 0.6, 0.6];
time = (1:n).';
reports = cell(n, 1);
for k = 1:n
    reports{k} = initial(1:2, :) + time(k) * initial(3:4, :);
    if mod(k, 2) == 0
        reports{k} = fliplr(reports{k});
    end
end
sigma = [0.5, 2];
results = repmat(struct(), 1, numel(sigma));
for j = 1:numel(sigma)
    c.R = sigma(j)^2 * eye(2);
    [estimate, beta] = filterRide(reports, initial, c);
    gnn = ch09_mht_track(reports, initial, c.initialP, c, 1, c.relativeFloor);
    left = zeros(n, 1);
    for k = 1:n
        [~, index] = min(reports{k}(1, :));
        left(k) = beta{k}(1, 1 + index);
    end
    results(j).sigma = sigma(j);
    results(j).time = [0; time];
    results(j).gnnGap = [2; trackSeparation(gnn.estimate)];
    results(j).jpdaGap = [2; trackSeparation(estimate)];
    results(j).probabilityLeft = [NaN; left];
end
end
