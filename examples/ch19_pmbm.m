function lab = ch19_pmbm()
%CH19_PMBM Reproduce three experiments with an unpruned point-target PMBM.
%   lab.hand follows the first two reports after three empty scans.
%   lab.spatial moves one report between two road cells. lab.study checks
%   eight scans against an independent Bayes recursion on counts.
%   ch19_pmbm_figures(lab,"figures") writes the plots using base MATLAB.

lab.hand = firstReports();
lab.spatial = twoCells();
lab.study = countExperiment();
end

function out = firstReports()
model = struct('transition',1,'survival',1,'birth',0,'detection',0.5,'response',1,'clutter',1/16);
post = initialState(2);
reports = [0,0,0,1,1];
out.undetected = zeros(1,numel(reports)+1);
out.occupied = zeros(size(out.undetected));
out.undetected(1) = post.undetected;
out.occupied(1) = -expm1(-post.undetected);
for scan = 1:numel(reports)
    [post,info] = ch19_pmbm_step(post,model,ones(reports(scan),1));
    stats = ch19_pmbm_counts(post,4);
    out.undetected(scan+1) = post.undetected;
    out.occupied(scan+1) = stats.occupied;
    if scan==4
        out.first = info;
        out.firstCount = stats;
    end
end
out.second = info;
out.secondCount = stats;
end

function out = twoCells()
model.transition = eye(2);
model.survival = [1;1];
model.birth = [0;0];
model.detection = [0.7;0.7];
model.response = [0.9,0.1;0.1,0.9];
model.clutter = [0.07;0.07];
prior = initialState([0.12;1.20]);
prior.hypotheses.mass = [0.72;0.08];
out.source = zeros(3,2);
out.givenUnused = zeros(1,2);
for z = 1:2
    [~,info] = ch19_pmbm_step(prior,model,z);
    out.source(:,z) = info.sourceProbability;
    out.givenUnused(z) = info.newExistenceGivenUnused;
end
end

function out = countExperiment()
% This scalar reference updates complete count probabilities without assigning reports.
model = struct('transition',1,'survival',0.90,'birth',0.35,'detection',0.65,'response',1,'clutter',0.20);
post = initialState(0.8);
lambda = post.undetected;
finite = 1;
reports = [0;0;0;1;1;0;2;1];
scans = numel(reports);
estimate = zeros(scans,1);
reference = zeros(scans,1);
hypotheses = zeros(scans,1);
logEvidenceGap = zeros(scans,1);
countGap = zeros(scans,1);
intensityGap = zeros(scans,1);
for k = 1:scans
    [post,info] = ch19_pmbm_step(post,model,ones(reports(k),1));
    [lambda,finite,evidence] = countUpdate(lambda,finite,model,reports(k));
    stats = ch19_pmbm_counts(post);
    estimate(k) = stats.mean;
    reference(k) = lambda + (0:numel(finite)-1)*finite.';
    hypotheses(k) = numel(post.hypotheses);
    % Both methods store an unbounded Poisson count plus a finite count.
    % Pad trailing zero coefficients before comparing the whole finite law.
    limit = max(numel(finite),numel(stats.finitePmf));
    difference = zeros(1,limit);
    difference(1:numel(finite)) = finite;
    indices = 1:numel(stats.finitePmf);
    difference(indices) = difference(indices)-stats.finitePmf;
    countGap(k) = max(abs(difference));
    intensityGap(k) = abs(lambda-post.undetected);
    logEvidenceGap(k) = abs(log(evidence)-info.logLikelihood);
end
scan = (1:scans).';
out.scans = table(scan,reports,estimate,reference,hypotheses,countGap,intensityGap,logEvidenceGap);
end

function [lambda,posterior,evidence] = countUpdate(lambda,finite,model,m)
% Represent N as Poisson(lambda) plus a finite random count with PMF finite.
% Sum over how many of n old riders report, then over how many of the
% remaining reports come from the previously undetected population.
lambda = model.birth + model.survival*lambda;
survivors = zeros(size(finite));
for n = 0:numel(finite)-1
    survivors(1:n+1) = survivors(1:n+1) + finite(n+1)*binomialPmf(n,model.survival);
end
first = model.detection*lambda;
rate = first + model.clutter;
lambda = (1-model.detection)*lambda;
posterior = zeros(1,numel(survivors)+m);
for n = 0:numel(survivors)-1
    hit = binomialPmf(n,model.detection);
    for j = 0:min(n,m)
        free = m-j;
        if rate==0 && free>0
            continue
        end
        poisson = exp(-rate)*rate^free/factorial(free);
        firstShare = 0;
        if rate>0
            firstShare = first/rate;
        end
        slots = n+1:n+free+1;
        posterior(slots) = posterior(slots) + ...
            survivors(n+1)*hit(j+1)*poisson*binomialPmf(free,firstShare);
    end
end
evidence = sum(posterior);
posterior = posterior/evidence;
end

function p = binomialPmf(n,probability)
% Repeated Bernoulli convolution also handles probability zero or one.
p = 1;
for i = 1:n
    p = conv(p,[1-probability,probability]);
end
end

function post = initialState(intensity)
post.undetected = intensity;
post.hypotheses = struct('weight',1,'mass',zeros(numel(intensity),0));
end
