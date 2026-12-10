function [lab, figures] = ch14_gmphd(outputDir, trials)
%CH14_GMPHD Study Gaussian intensity, moment matching and spatial resolution.
%   LAB = ch14_gmphd() runs a hand update and 120 paired 20-scan rides.
%   LAB = ch14_gmphd("", 4) uses four rides. Request a second output to
%   plot, or supply a directory to export the figures. Requires base MATLAB.

arguments
    outputDir (1,1) string = ""
    trials (1,1) double {mustBeFinite, mustBeInteger, mustBePositive} = 120
end
lab.hand = ch14_gmphd_hand();
lab.merge = mergeStudy();
lab.rides = pairedRides(trials);
if nargout ~= 1 || strlength(outputDir) > 0
    figures = ch14_gmphd_figures(lab, outputDir);
end
end

function s = mergeStudy()
s.original = ch14_gmphd_mixture([0.9, 0.9], [-2, 2], reshape([0.25, 0.25], 1, 1, []));
s.merged = ch14_gmphd_reduce(s.original, 0, 64, 10);
s.interval = [-0.5, 0.5];
s.localMass = [intervalMass(s.original, s.interval), intervalMass(s.merged, s.interval)];
s.halfWidth = (0:0.05:5).';
s.enclosed = zeros(numel(s.halfWidth), 2);
for k = 1:numel(s.halfWidth)
    interval = [-1, 1] * s.halfWidth(k);
    s.enclosed(k, :) = [intervalMass(s.original, interval), intervalMass(s.merged, interval)];
end
end

function count = intervalMass(g, interval)
sigma = sqrt(reshape(g.P(1, 1, :), 1, []));
cdf = 0.5 * (1 + erf((interval(:) - g.m(1, :)) ./ (sqrt(2) * sigma)));
count = (cdf(2, :) - cdf(1, :)) * g.w.';
end

function study = pairedRides(trials)
% The controlled paths are fixed. Detection, Gaussian noise and clutter
% are resampled by trial. Both filters receive each stored scan unchanged.
scans = 20;
speed = 1.5;
t = 0:scans-1;
truth = [-2; 2] + speed * t;
c = struct('F', [1, 1; 0, 1], 'H', [1, 0], 'Q', 0.12^2 * [1/3, 1/2; 1/2, 1], ...
    'R', 1, 'pS', 1, 'pD', 0.90);
birth = ch14_gmphd_mixture([1, 1], [-2, 2; speed, speed], repmat(diag([1, 0.25^2]), 1, 1, 2));
window = [-12, 48];
lambda = 0.6;
threshold = 0.001;
distances = [4, 64];
limit = 40;
cutoff = 10;
stream = RandStream('mt19937ar', 'Seed', 2006);
counts = zeros(scans, trials, 2);
terms = zeros(scans, trials, 2);
ospa = zeros(scans, trials, 2);
extracted = zeros(scans, trials, 2);
example = cell(scans, 2);
for trial = 1:trials
    states = {[], []};
    for k = 1:scans
        z = drawReports(stream, truth(:, k), c.pD, sqrt(c.R), window, lambda);
        clutter = (lambda / diff(window)) * (z >= window(1) & z <= window(2));
        arrivals = [];
        if k == 1
            arrivals = birth;
        end
        for j = 1:2
            raw = ch14_gmphd_step(states{j}, arrivals, z, c, clutter);
            g = ch14_gmphd_reduce(raw, threshold, distances(j), limit);
            states{j} = g;
            positions = g.m(1, g.w > 0.5);
            counts(k, trial, j) = sum(g.w);
            terms(k, trial, j) = numel(g.w);
            extracted(k, trial, j) = numel(positions);
            ospa(k, trial, j) = twoRiderOspa(truth(:, k), positions, cutoff);
            if trial == 1
                example{k, j} = positions;
            end
        end
    end
end
method = ["U = 4"; "U = 64"];
countRMSE = reshape(sqrt(mean((counts - 2).^2, [1, 2])), 2, 1);
meanOSPA = reshape(mean(ospa, [1, 2]), 2, 1);
meanTerms = reshape(mean(terms, [1, 2]), 2, 1);
twoPositions = reshape(mean(extracted == 2, [1, 2]), 2, 1);
study.summary = table(method, countRMSE, meanOSPA, meanTerms, twoPositions);
study.truth = truth;
study.scan = 1:scans;
study.counts = counts;
study.terms = terms;
study.ospa = ospa;
study.extracted = extracted;
study.example = example;
study.cutoff = cutoff;
study.trials = trials;
end

function z = drawReports(stream, truePositions, pD, sigma, window, lambda)
detected = rand(stream, 2, 1) < pD;
riders = truePositions(detected).' + sigma * randn(stream, 1, nnz(detected));
% Exponential arrival times count the points of a unit-rate Poisson process.
arrival = -log(rand(stream));
n = 0;
while arrival <= lambda
    n = n + 1;
    arrival = arrival - log(rand(stream));
end
clutter = window(1) + diff(window) * rand(stream, 1, n);
z = [riders, clutter];
z = z(randperm(stream, numel(z)));
end

function value = twoRiderOspa(truth, positions, cutoff)
% OSPA of order one, for exactly two true positions and any estimate size.
% Enumerate distinct assignments. Capped absolute distance is the base cost.
n = numel(positions);
cost = min(cutoff, abs(truth(:) - positions));
switch n
    case 0
        value = cutoff;
    case 1
        value = (min(cost) + cutoff) / 2;
    otherwise
        pair = cost(1, :).' + cost(2, :);
        pair(1:n+1:end) = inf;
        value = (min(pair, [], 'all') + cutoff * (n-2)) / n;
end
end
