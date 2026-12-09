function [study, figures] = ch03_association(outputDir, sigma)
%CH03_ASSOCIATION Compare hard and soft association in Chapter 3.
%   STUDY = ch03_association() runs the examples without opening figures.
%   [STUDY, FIGURES] = ch03_association() also draws Figures 3 to 5.
%   ch03_association('assets') exports the three plots as vector PDFs.
%   STUDY = ch03_association('', 1) repeats the multi-scan study at a
%   sensor standard deviation of 1 m. The one-scan example stays fixed.
%
%   Base MATLAB R2023b. The local stream leaves the global RNG unchanged.
%   This teaching model covers two existing tracks with no misses or clutter.

arguments
    outputDir (1, 1) string = ""
    sigma (1, 1) double {mustBePositive, mustBeFinite} = 2
end

study.update = oneScan();
study.sigma_m = sigma;
study.trials = 500;
study.seed = 42;
study.crossing = runScenario("crossing", study);
study.parallel = runScenario("parallel", study);

if nargout ~= 1 || strlength(outputDir) > 0
    figures = ch03_figures(study, outputDir);
end
end

function summary = oneScan()
% Both predictions have zero horizontal mean and position variance 4 m^2.
predicted = zeros(2, 2);
prior = repmat(diag([4, 0.04]), 1, 1, 2);
reports = [-1; 1];
R = 1;
method = ["GNN"; "JPDA"];
probLeft = zeros(2, 1);
meanA = zeros(2, 1);
meanB = zeros(2, 1);
varA = zeros(2, 1);
for i = 1:2
    [state, P, probLeft(i)] = ch03_update(predicted, prior, reports, R, method(i));
    meanA(i) = state(1, 1);
    meanB(i) = state(1, 2);
    varA(i) = P(1, 1, 1);
end
summary = table(method, probLeft, meanA, meanB, varA, ...
    'VariableNames', {'method', 'pLeft', 'meanA_m', 'meanB_m', 'varA_m2'});
end

function summary = runScenario(name, study)
% Truth follows straight paths. Both filters allow acceleration uncertainty.
dt = 1;
time = (1:32).' * dt;
F = [1, dt; 0, 1];
G = [dt^2 / 2; dt];
Q = 0.15^2 * (G * G.');
R = study.sigma_m^2;
if name == "crossing"
    initial = [-8, 8; 0.5, -0.5];
else
    initial = [-0.5, 0.5; 0, 0];
end
% Nominal starting states are supplied to both methods at t = 0.
truth = initial(1, :).' + initial(2, :).' * time.';
prior = repmat(diag([4, 0.04]), 1, 1, 2);
stream = RandStream('mt19937ar', 'Seed', study.seed);
hard = zeros(numel(time), study.trials);
soft = zeros(numel(time), study.trials);
for j = 1:study.trials
    % Each column is one unlabeled scan. Both methods see the same data.
    reports = sort(truth + study.sigma_m * randn(stream, size(truth)), 1);
    hard(:, j) = trackPair(initial, prior, reports, F, Q, R, "GNN");
    soft(:, j) = trackPair(initial, prior, reports, F, Q, R, "JPDA");
end

% Compute the absolute gap before averaging. Keep the paired differences.
trueGap = abs(truth(1, :) - truth(2, :)).';
delta = hard - soft;
summary = table(time, trueGap, mean(hard, 2), mean(soft, 2), ...
    mean(delta, 2), std(delta, 0, 2) / sqrt(study.trials), ...
    'VariableNames', {'time_s', 'trueGap_m', 'gnnGap_m', 'jpdaGap_m', ...
    'gapDifference_m', 'pairedSE_m'});
end

function gap = trackPair(state, P, reports, F, Q, R, method)
% Retain one Gaussian per track. Discard cross-track dependence after updates.
gap = zeros(size(reports, 2), 1);
for k = 1:numel(gap)
    state = F * state;
    for i = 1:2
        P(:, :, i) = F * P(:, :, i) * F.' + Q;
    end
    [state, P] = ch03_update(state, P, reports(:, k), R, method);
    gap(k) = abs(state(1, 1) - state(1, 2));
end
end
