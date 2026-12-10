function [lab, figures] = ch11_ipda(outputDir, pairs)
%CH11_IPDA Study evidence for one candidate in clutter using base MATLAB.
%   LAB = ch11_ipda() runs a hand calculation, a sensor outage and 300
%   paired present/absent trials. LAB = ch11_ipda("", 8) runs eight pairs.
%   [LAB, FIGURES] = ch11_ipda() also plots the results. Pass an output
%   directory to export three PNGs and a three-page vector PDF.

arguments
    outputDir (1, 1) string = ""
    pairs (1, 1) double {mustBeInteger, mustBeFinite, mustBePositive} = 300
end
lab.hand = ch11_ipda_hand();
lab.empty = emptyScans();
lab.candidates = candidateStudy(pairs);
if nargout ~= 1 || strlength(outputDir) > 0
    figures = ch11_ipda_figures(lab, outputDir);
end
end

function study = emptyScans()
c = ch08_pdaf_config();
c.PS = 0.98;
levels = [0.8, 0];
study.scan = (0:4).';
study.existence = zeros(numel(study.scan), numel(levels));
study.existence(1, :) = 0.9;
study.PD = levels;
study.PG = c.PG;
study.PS = c.PS;
for j = 1:numel(levels)
    c.PD = levels(j);
    state = c.initial;
    P = c.initialP;
    for k = 2:numel(study.scan)
        [state, P, study.existence(k, j)] = ch11_ipda_step( ...
            state, P, study.existence(k - 1, j), [], c);
    end
end
end

function study = candidateStudy(pairs)
c = ch08_pdaf_config();
c.seed = 1992;
c.scans = 12;
c.PS = 1;
c.cases = [c.PD, c.lambda];
stream = RandStream('mt19937ar', 'Seed', c.seed);
study.scan = (0:c.scans).';
study.probability = zeros(c.scans + 1, pairs, 2);
for j = 1:pairs
    trial = ch08_pdaf_trial(stream, c);
    withRider = trial.reports(:, 1);
    clutterOnly = withRider;
    for k = 1:c.scans
        % Simulation labels construct the paired observation record.
        z = trial.known{k, 1};
        if ~isempty(z)
            index = find(all(withRider{k} == z, 1), 1);
            clutterOnly{k}(:, index) = [];
        end
    end
    study.probability(:, j, 1) = runCandidate(withRider, trial.nominal, c);
    study.probability(:, j, 2) = runCandidate(clutterOnly, trial.nominal, c);
end
study.meanExistence = reshape(mean(study.probability, 2), c.scans + 1, 2);
study.low = 0.05;
study.high = 0.95;
% Classify by first boundary crossed. Continue every filter for the score.
decision = zeros(pairs, 2);
for h = 1:2
    for j = 1:pairs
        p = study.probability(2:end, j, h);
        first = find(p >= study.high | p <= study.low, 1);
        if ~isempty(first)
            decision(j, h) = 2 * (p(first) >= study.high) - 1;
        end
    end
end
condition = ["Present"; "Absent"];
study.decisions = table(condition, sum(decision == 1, 1).', sum(decision == -1, 1).', ...
    sum(decision == 0, 1).', 'VariableNames', {'truth', 'confirmed', 'rejected', 'undecided'});
final = reshape(study.probability(end, :, :), pairs, 2);
study.brier = mean((final - [1, 0]).^2, 'all');
study.seed = c.seed;
study.pairs = pairs;
study.PD = c.PD;
study.PG = c.PG;
study.lambda = c.lambda;
end

function probability = runCandidate(scans, nominal, c)
n = numel(scans);
state = c.initial;
P = c.initialP;
probability = zeros(n + 1, 1);
probability(1) = 0.5;
for k = 1:n
    [state, P, probability(k + 1), info] = ch11_ipda_step( ...
        state, P, probability(k), scans{k}, c);
    % Validate the simulated clutter support separately from the filter.
    radius = sqrt(info.gamma * diag(info.S));
    offset = abs(info.predictedState(1:2) - nominal(:, k));
    if any(offset + radius > c.halfWidth)
        error('ch11:GateSupport', 'A gate extends outside the simulated clutter region.');
    end
end
end
