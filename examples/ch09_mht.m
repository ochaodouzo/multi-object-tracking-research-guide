function [lab, figures] = ch09_mht(outputDir, trials)
%CH09_MHT Compare one-scan assignment and multiple hypothesis tracking.
%   LAB = ch09_mht() runs the two-scan hand example and 240 paired rides.
%   LAB = ch09_mht("", 10) runs a smaller experiment without opening plots.
%   [LAB, FIGURES] = ch09_mht() also plots the tree and experiment results.
%   ch09_mht("figures") exports vector PDFs and PNGs to the chosen folder.
%   Requires base MATLAB. A private random stream fixes the paired data.

arguments
    outputDir (1, 1) string = ""
    trials (1, 1) double {mustBeInteger, mustBeFinite, mustBePositive} = 240
end

c = ch09_mht_config();
stream = RandStream('mt19937ar', 'Seed', c.seed);
time = (1:c.scans).' * c.dt;
truth = repmat(c.start, 1, 1, c.scans);
for k = 1:c.scans
    truth(1:2, :, k) = c.start(1:2, :) + time(k) * c.start(3:4, :);
end
caps = [1, c.cap];
methods = ["GNN"; "MHT"];
exchanges = zeros(trials, 2);
finalReversed = zeros(trials, 2);
retained = zeros(c.scans, 2, trials);
expanded = zeros(c.scans, 2, trials);
reversed = NaN(c.scans, 2, trials);
lab.config = c;
lab.time = time;
lab.hand = ch09_mht_hand();
for ride = 1:trials
    initial = c.start + chol(c.initialP, 'lower') * randn(stream, 4, 2);
    reports = observeRide(stream, truth, c);
    for method = 1:2
        out = ch09_mht_track(reports, initial, c.initialP, c, caps(method), c.relativeFloor);
        score = ch09_mht_score(out.estimate, truth, time, c.crossingTime, c.minSeparation);
        exchanges(ride, method) = score.exchanges;
        finalReversed(ride, method) = score.finalReversed;
        reversed(:, method, ride) = score.reversed;
        retained(:, method, ride) = out.retained;
        expanded(:, method, ride) = out.expanded;
        if ride == 1
            lab.first.outputs{method} = out;
        end
    end
    if ride == 1
        lab.first.initial = initial;
        lab.first.truth = truth;
        lab.first.reports = reports;
    end
end
lab.exchanges = exchanges;
lab.finalReversed = finalReversed;
lab.meanKept = mean(retained, 3);
lab.meanExpanded = mean(expanded, 3);
lab.reversedRate = mean(reversed, 3, 'omitnan');
lab.summary = table(methods, sum(exchanges, 1).', sum(finalReversed, 1).', ...
    mean(lab.meanKept, 1).', mean(lab.meanExpanded, 1).', ...
    'VariableNames', {'method', 'pairExchanges', 'finalReversedRides', ...
    'meanRetained', 'meanExpanded'});
if nargout ~= 1 || strlength(outputDir) > 0
    figures = ch09_mht_figures(lab, outputDir);
end
end

function reports = observeRide(stream, truth, c)
% Uniform positions and a Poisson count define the clutter process.
reports = cell(c.scans, 1);
L = chol(c.R, 'lower');
width = c.clutterBox(:, 2) - c.clutterBox(:, 1);
for k = 1:c.scans
    hit = rand(stream, 1, 2) < c.PD;
    target = truth(1:2, hit, k) + L * randn(stream, 2, nnz(hit));
    count = 0;
    arrival = -log(rand(stream));
    while arrival <= c.clutterMean
        count = count + 1;
        arrival = arrival - log(rand(stream));
    end
    clutter = c.clutterBox(:, 1) + width .* rand(stream, 2, count);
    Z = [target, clutter];
    reports{k} = Z(:, randperm(stream, size(Z, 2)));
end
end
