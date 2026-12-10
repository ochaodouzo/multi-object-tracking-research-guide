function [lab, figures] = ch13_phd(outputDir, trials)
%CH13_PHD Study population intensity, empty scans, births and departures.
%   LAB = ch13_phd() runs the two-cell example, a count-prior comparison
%   and 300 paired rides. LAB = ch13_phd("", 4) runs four paired rides.
%   Request a second output to plot or specify a folder to export figures.
%   The simulations use base MATLAB and a private random stream.

arguments
    outputDir (1, 1) string = ""
    trials (1, 1) double {mustBeFinite, mustBeInteger, mustBePositive} = 300
end
lab.hand = ch13_phd_hand();
lab.empty = countPriorStudy();
lab.route = entranceStudy(trials);
if nargout ~= 1 || strlength(outputDir) > 0
    figures = ch13_phd_figures(lab, outputDir);
end
end

function study = countPriorStudy()
% Three different count laws, all with expected count one in a single cell.
model = struct('transition', 1, 'survival', 1, 'response', 1, 'clutter', 0);
study.detection = (0:0.05:0.95).';
miss = 1 - study.detection;
study.meanAfterEmpty = [ones(size(miss)), 2 * miss.^2 ./ (1 + miss.^2), zeros(size(miss))];
for k = 1:numel(miss)
    model.detection = study.detection(k);
    study.meanAfterEmpty(k, 3) = ch13_phd_step(1, 0, [], model);
end
pois = exp(-1) ./ factorial(0:4);
study.countLaw = [0, 1, 0, 0, 0, 0; 0.5, 0, 0.5, 0, 0, 0; pois, 1 - sum(pois)];
end

function study = entranceStudy(trials)
n = 12;
scans = 24;
sideCell = 8;
sideOpen = 5:10;
model.transition = zeros(n);
model.response = zeros(n);
for i = 1:n
    next = min(n, i + 1);
    back = max(1, i - 1);
    model.transition(i, i) = 0.3;
    model.transition(next, i) = model.transition(next, i) + 0.7;
    model.response(i, i) = 0.8;
    model.response(back, i) = model.response(back, i) + 0.1;
    model.response(next, i) = model.response(next, i) + 0.1;
end
model.survival = [repmat(0.97, n - 1, 1); 0.35];
model.detection = 0.8 * ones(n, 1);
model.clutter = 0.08 * ones(n, 1);
births = zeros(n, scans);
births(1, :) = 0.35;
births(sideCell, sideOpen) = 0.8;
mainOnly = births;
mainOnly(sideCell, :) = 0;
seed = 2003;
stream = RandStream('mt19937ar', 'Seed', seed);
truth = zeros(n, scans, trials);
reports = zeros(n, scans, trials);
estimates = zeros(n, scans, trials, 2);
for run = 1:trials
    [truth(:, :, run), reports(:, :, run)] = drawRoute(stream, model, births);
    estimates(:, :, run, 1) = filterRoute(reports(:, :, run), births, model);
    estimates(:, :, run, 2) = filterRoute(reports(:, :, run), mainOnly, model);
end
trueCount = reshape(sum(truth, 1), scans, trials);
trueDownstream = reshape(sum(truth(sideCell:end, :, :), 1), scans, trials);
wholeRMSE = zeros(2, 1);
downstreamRMSE = zeros(2, 1);
downstreamBias = zeros(2, 1);
study.meanCount = [mean(trueCount, 2), zeros(scans, 2)];
for m = 1:2
    v = estimates(:, :, :, m);
    count = reshape(sum(v, 1), scans, trials);
    downstream = reshape(sum(v(sideCell:end, :, :), 1), scans, trials);
    err = downstream(sideOpen, :) - trueDownstream(sideOpen, :);
    wholeRMSE(m) = sqrt(mean((count - trueCount).^2, 'all'));
    downstreamRMSE(m) = sqrt(mean(err.^2, 'all'));
    downstreamBias(m) = mean(err, 'all');
    study.meanCount(:, m + 1) = mean(count, 2);
end
method = ["Both entrances"; "Main entrance only"];
study.summary = table(method, wholeRMSE, downstreamRMSE, downstreamBias);
study.truth = truth;
study.reports = reports;
study.estimates = estimates;
study.meanCells = mean(estimates(:, :, :, 1), 3);
study.scan = (1:scans).';
study.cellLength = 10;
study.sideCell = sideCell;
study.sideOpen = sideOpen;
study.model = model;
study.birthRate = births;
study.trials = trials;
study.seed = seed;
end

function mass = filterRoute(reports, birthRate, model)
[n, scans] = size(birthRate);
mass = zeros(n, scans);
previous = zeros(n, 1);
for k = 1:scans
    previous = ch13_phd_step(previous, birthRate(:, k), reports(:, k), model);
    mass(:, k) = previous;
end
end

function [truth, reports] = drawRoute(stream, model, births)
% Generate counts from individual riders, independently of either filter.
[n, scans] = size(births);
bins = numel(model.clutter);
truth = zeros(n, scans);
reports = zeros(bins, scans);
motionCDF = cumsum(model.transition, 1);
responseCDF = cumsum(model.response, 1);
motionCDF(end, :) = 1;
responseCDF(end, :) = 1;
cells = zeros(0, 1);
for k = 1:scans
    alive = rand(stream, numel(cells), 1) < model.survival(cells);
    cells = drawCategories(stream, motionCDF, cells(alive));
    birthCounts = poissonBins(stream, births(:, k));
    arrivals = repelem((1:n).', birthCounts);
    cells = [cells; arrivals(:)]; %#ok<AGROW> Number of riders varies by scan.
    truth(:, k) = accumarray(cells, ones(numel(cells), 1), [n, 1]);
    hit = rand(stream, numel(cells), 1) < model.detection(cells);
    observed = drawCategories(stream, responseCDF, cells(hit));
    riderReports = accumarray(observed, ones(numel(observed), 1), [bins, 1]);
    reports(:, k) = riderReports + poissonBins(stream, model.clutter);
end
end

function labels = drawCategories(stream, cumulative, from)
% Column j is the categorical distribution for an object in cell j.
u = rand(stream, 1, numel(from));
labels = 1 + sum(u >= cumulative(:, from), 1).';
end

function counts = poissonBins(stream, rates)
% A marked Poisson process gives independent Poisson counts in each bin.
counts = zeros(size(rates));
edges = cumsum(rates);
total = edges(end);
if total == 0
    return
end
arrival = -log(rand(stream));
while arrival <= total
    bin = find(rand(stream) * total < edges, 1);
    counts(bin) = counts(bin) + 1;
    arrival = arrival - log(rand(stream));
end
end
