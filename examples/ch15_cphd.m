function [lab, figures] = ch15_cphd(outputDir, trials)
%CH15_CPHD Study count probabilities, spatial dependence and paired births.
%   LAB = ch15_cphd() runs the hand example, an empty-scan comparison and
%   200 independent 16-scan trials. Use ch15_cphd("",4) for a short run.
%   Request a second output to plot, or specify a directory to export.
%   Requires base MATLAB. Random draws use a private stream.

arguments
    outputDir (1,1) string = ""
    trials (1,1) double {mustBeFinite, mustBeInteger, mustBePositive} = 200
end
lab.hand = ch15_cphd_hand();
lab.coverage = emptyLeftCell();
lab.rides = pairedEntries(trials);
if nargout ~= 1 || strlength(outputDir) > 0
    figures = ch15_cphd_figures(lab, outputDir);
end
end

function s = emptyLeftCell()
% The two priors share their count law and their expected cell counts.
prior = struct('mass', [1;1], 'pmf', [0;0;1]);
model = struct('transition', eye(2), 'survival', [1;1], ...
    'response', eye(2), 'clutter', [0;0]);
s.detection = (0:0.05:0.95).';
s.iid = zeros(numel(s.detection), 2);
s.separated = ones(numel(s.detection), 2);
s.leftCountLaw = [0.25, 0.5, 0.25; 0, 1, 0];
for k = 1:numel(s.detection)
    model.detection = [s.detection(k); 0];
    post = ch15_cphd_step(prior, [], [], model);
    s.iid(k, :) = post.mass.';
end
end

function study = pairedEntries(trials)
scans = 16;
entry = [1, 9];
p = 0.55;
birth = struct('pmf', [1-p; 0; p], 'spatial', [0.8;0.2]);
independent = struct('pmf', [(1-p)^2; 2*p*(1-p); p^2], 'spatial', birth.spatial);
model = struct('transition', [0.75,0.20;0.25,0.80], 'survival', [0.96;0.92], ...
    'detection', [0.75;0.55], 'response', [0.85,0.20;0.15,0.80], 'clutter', [0.15;0.10]);
initial = struct('pmf', 1, 'mass', zeros(2,1));
stream = RandStream('mt19937ar', 'Seed', 2007);
truth = zeros(2, scans, trials);
reports = zeros(2, scans, trials);
mass = zeros(2, scans, trials, 3);
pmf = zeros(5, scans, trials, 2);
for t = 1:trials
    [truth(:,:,t), reports(:,:,t)] = drawRoute(stream, model, entry, p, birth.spatial, scans);
    pairedState = initial;
    independentState = initial;
    phd = initial.mass;
    for k = 1:scans
        pairedBirth = [];
        independentBirth = [];
        birthMass = zeros(2,1);
        if any(k == entry)
            pairedBirth = birth;
            independentBirth = independent;
            birthMass = 2*p * birth.spatial;
        end
        y = reports(:,k,t);
        pairedState = ch15_cphd_step(pairedState, pairedBirth, y, model);
        independentState = ch15_cphd_step(independentState, independentBirth, y, model);
        phd = ch13_phd_step(phd, birthMass, y, model);
        mass(:,k,t,1) = pairedState.mass;
        mass(:,k,t,2) = independentState.mass;
        mass(:,k,t,3) = phd;
        pmf(1:numel(pairedState.pmf),k,t,1) = pairedState.pmf;
        pmf(1:numel(independentState.pmf),k,t,2) = independentState.pmf;
    end
end
trueCount = reshape(sum(truth, 1), scans, trials);
count = reshape(sum(mass, 1), scans, trials, 3);
difference = count - trueCount;
countRMSE = reshape(sqrt(mean(difference.^2, [1,2])), 3, 1);
cellRMSE = reshape(sqrt(mean((mass-truth).^2, [1,2,3])), 3, 1);
countLogLoss = nan(3,1);
scanIndex = reshape(0:scans*trials-1, scans, trials);
indices = trueCount + 1 + size(pmf,1)*scanIndex;
for j = 1:2
    probabilities = pmf(:,:,:,j);
    countLogLoss(j) = -mean(log(probabilities(indices)), 'all');
end
method = ["CPHD, paired births"; "CPHD, independent births"; "PHD"];
study.summary = table(method, countRMSE, cellRMSE, countLogLoss);
study.truth = truth;
study.reports = reports;
study.mass = mass;
study.pmf = pmf;
study.trueCount = trueCount;
study.count = count;
study.rmseByScan = reshape(sqrt(mean(difference.^2, 2)), scans, 3);
study.entry = entry;
study.trials = trials;
study.seed = 2007;
end

function [truth, reports] = drawRoute(stream, model, entry, p, birthSpatial, scans)
% Draw individual riders and unlabelled reports independently of the filters.
cells = zeros(0,1);
truth = zeros(2, scans);
reports = zeros(2, scans);
for k = 1:scans
    cells = cells(rand(stream, numel(cells), 1) < model.survival(cells));
    cells = 1 + (rand(stream, numel(cells), 1) >= reshape(model.transition(1,cells), [], 1));
    if any(k == entry) && rand(stream) < p
        arrivals = 1 + (rand(stream, 2, 1) >= birthSpatial(1));
        cells = [cells; arrivals]; %#ok<AGROW> The population grows when a pair arrives.
    end
    truth(:,k) = [nnz(cells == 1); nnz(cells == 2)];
    hit = cells(rand(stream, numel(cells), 1) < model.detection(cells));
    bins = 1 + (rand(stream, numel(hit), 1) >= reshape(model.response(1,hit), [], 1));
    reports(:,k) = [nnz(bins == 1); nnz(bins == 2)];
    for b = 1:2
        % Count exponential arrivals up to the Poisson mean in this bin.
        arrival = -log(rand(stream));
        while arrival <= model.clutter(b)
            reports(b,k) = reports(b,k) + 1;
            arrival = arrival - log(rand(stream));
        end
    end
end
end
