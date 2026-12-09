function [lab, figures] = ch08_pdaf(outputDir, trials)
%CH08_PDAF Study association, clutter, missed detections and covariance.
%   LAB = ch08_pdaf() returns numerical results without opening figures.
%   [LAB, FIGURES] = ch08_pdaf() also draws the four figures.
%   ch08_pdaf('figures') exports four PNGs and one vector PDF.
%   LAB = ch08_pdaf("", 10) runs a shorter check with ten rides.
%   The benchmark is separate so that LAB is deterministic.

arguments
    outputDir (1, 1) string = ""
    trials (1, 1) double {mustBeFinite, mustBeInteger, mustBePositive} = 300
end

c = ch08_pdaf_config();
c.trials = trials;
lab.config = c;
lab.hand = handUpdate(c);
lab.results = runExperiments(c);
lab.summary = vertcat(lab.results.summary);
if nargout ~= 1 || strlength(outputDir) > 0
    figures = ch08_pdaf_figures(lab, outputDir);
end
end

function hand = handUpdate(c)
c.Q = zeros(4);
x = zeros(4, 1);
P = diag([3, 1, 0, 0]);
Z = [-2, 2, 0, 6; 0, 1, -2, 2];
hand.reports = Z;
[hand.state, hand.P, hand.info] = ch08_pdaf_step(x, P, Z, c);
[hand.nn, hand.nnP] = ch08_pdaf_step(x, P, Z, c, 'NNKF');
[~, hand.noSpreadP] = ch08_pdaf_step(x, P, Z, c, 'NoSpread');
end

function results = runExperiments(c)
stream = RandStream('mt19937ar', 'Seed', c.seed);
names = ["Known", "NNKF", "PDAF", "NoSpread"];
n = size(c.cases, 1);
% Retain per-ride statistics and per-scan means. The last method runs only
% at the shared baseline. No failed rides are removed or restarted.
mse = zeros(c.trials, 4, n);
nees = zeros(c.trials, 4, n);
lost = false(c.trials, 4, n);
errorSum = zeros(c.scans, 4, n);
neesSum = zeros(c.scans, 4, n);
maxExtent = zeros(1, n);
for r = 1:c.trials
    ride = ch08_pdaf_trial(stream, c);
    for j = 1:n
        cfg = c;
        cfg.PD = c.cases(j, 1);
        cfg.lambda = c.cases(j, 2);
        for a = 1:(3 + (j == c.baseline))
            if a == 1
                scans = ride.known(:, j);
            else
                scans = ride.reports(:, j);
            end
            [x, P, box] = ch08_pdaf_track(scans, cfg, names(a));
            if a ~= 1
                edge = abs(box(1:2, :) - ride.nominal) + box(3:4, :);
                maxExtent(j) = max(maxExtent(j), max(edge, [], 'all'));
                if maxExtent(j) > c.halfWidth
                    error('ch08:Window', ...
                        'Gate reaches %.1f m on ride %d, case %d. Enlarge the window.', ...
                        maxExtent(j), r, j);
                end
            end
            [err2, score, loss] = scoreRide(x - ride.truth, P, c);
            mse(r, a, j) = mean(err2);
            nees(r, a, j) = mean(score);
            lost(r, a, j) = loss;
            errorSum(:, a, j) = errorSum(:, a, j) + err2;
            neesSum(:, a, j) = neesSum(:, a, j) + score;
        end
    end
end

results = repmat(struct(), 1, n);
for j = 1:n
    m = 3 + (j == c.baseline);
    ids = 1:m;
    results(j).methods = names(ids);
    results(j).maxGateExtent_m = maxExtent(j);
    results(j).mse = mse(:, ids, j);
    results(j).nees = nees(:, ids, j);
    results(j).lost = lost(:, ids, j);
    results(j).rmseByScan_m = sqrt(errorSum(:, ids, j) / c.trials);
    results(j).neesByScan = neesSum(:, ids, j) / c.trials;
    results(j).summary = table(repmat(c.cases(j, 1), m, 1), ...
        repmat(c.cases(j, 2), m, 1), names(ids).', ...
        sqrt(mean(mse(:, ids, j), 1)).', mean(nees(:, ids, j), 1).', ...
        sum(lost(:, ids, j), 1).', mean(lost(:, ids, j), 1).', ...
        'VariableNames', {'PD', 'lambda', 'method', 'positionRMSE_m', ...
        'meanNEES', 'lostRides', 'lossRate'});
end
end

function [err2, nees, lost] = scoreRide(error, P, c)
err2 = sum(error(1:2, :).^2, 1).';
nees = zeros(c.scans, 1);
for k = 1:c.scans
    scaled = chol(P(:, :, k), 'lower') \ error(:, k);
    nees(k) = scaled.' * scaled;
end
outside = err2 > c.lossRadius^2;
lost = any(conv(double(outside), ones(c.lossScans, 1), 'valid') == c.lossScans);
end
