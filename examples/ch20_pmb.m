function lab = ch20_pmb()
%CH20_PMB Study the track-oriented Poisson multi-Bernoulli approximation.
%   lab.hand compares the fifth scan of Chapter 19 before and after
%   projection. lab.crossing varies the prior position ambiguity of two
%   riders. lab.study compares recursive PMB with the unpruned PMBM.
%   Run ch20_pmb_figures(lab,"figures") to export the three experiments.

lab.hand = fifthScan();
lab.crossing = crossingExperiment();
lab.study = recursiveExperiment();
end

function hand = fifthScan()
m = struct('transition',1,'survival',1,'birth',0,'detection',0.5,'response',1,'clutter',1/16);
% After three empty scans the undetected mean is 1/4. The fourth scan has
% one report and still only one global explanation in the PMBM format.
prior = newPrior(1/4);
fourth = ch20_pmb_step(prior,m,1);
[pmb,info,mixture] = ch20_pmb_step(fourth,m,1);
hand.prior = fourth;
hand.model = m;
hand.pmb = pmb;
hand.mixture = mixture;
hand.sourceProbability = info.sourceProbability;
hand.exactCount = ch19_pmbm_counts(mixture);
hand.pmbCount = ch19_pmbm_counts(pmb);
% The sixth scan is empty and needs no choice between competing reports.
exactSixth = ch19_pmbm_step(mixture,m,zeros(0,1));
pmbSixth = ch20_pmb_step(pmb,m,zeros(0,1));
hand.sixthExactCount = ch19_pmbm_counts(exactSixth);
hand.sixthPMBCount = ch19_pmbm_counts(pmbSixth);
end

function crossing = crossingExperiment()
model.transition = eye(2);
model.survival = [1;1];
model.birth = [0;0];
model.detection = [1;1];
model.response = eye(2);
model.clutter = [0;0];
old = newPrior([0;0]);
p = (0.50:0.025:1).';
n = numel(p);
directWeight = zeros(n,1);
exactTogether = zeros(n,1);
pmbTogether = zeros(n,1);
for k = 1:n
    old.hypotheses.mass = [p(k),1-p(k);1-p(k),p(k)];
    [product,~,mixture] = ch20_pmb_step(old,model,[1;2]);
    joint = zeros(2);
    for branch = mixture.hypotheses.'
        joint = joint + branch.weight*branch.mass(:,1)*branch.mass(:,2).';
    end
    tracks = product.hypotheses.mass(:,1:2);
    projectedJoint = tracks(:,1)*tracks(:,2).';
    directWeight(k) = joint(1,2);
    exactTogether(k) = trace(joint);
    pmbTogether(k) = trace(projectedJoint);
    if k==1
        crossing.exactJoint = joint;
        crossing.projectedJoint = projectedJoint;
    end
end
crossing.sweep = table(p,directWeight,exactTogether,pmbTogether);
end

function study = recursiveExperiment()
model.transition = [0.86,0.16;0.14,0.84];
model.survival = [0.95;0.88];
model.birth = [0.10;0.06];
model.detection = [0.87;0.60];
model.response = [0.92,0.15;0.08,0.85];
model.clutter = [0.07;0.09];
reports = {1,2,[1;2],zeros(0,1),1,2};
scans = numel(reports);
exact = newPrior([0.50;0.45]);
pmb = exact;
localGap = zeros(scans,1);
recursiveGap = zeros(scans,1);
emptyExact = zeros(scans,1);
emptyPMB = zeros(scans,1);
exactHistories = zeros(scans,1);
scanBranches = zeros(scans,1);
for k = 1:scans
    exact = ch19_pmbm_step(exact,model,reports{k});
    [pmb,info,jointFromPMB] = ch20_pmb_step(pmb,model,reports{k});
    projectedIntensity = cellIntensity(pmb);
    localGap(k) = sum(abs(cellIntensity(jointFromPMB)-projectedIntensity));
    recursiveGap(k) = sum(abs(cellIntensity(exact)-projectedIntensity));
    exactCount = ch19_pmbm_counts(exact,0);
    pmbCount = ch19_pmbm_counts(pmb,0);
    emptyExact(k) = exactCount.pmf(1);
    emptyPMB(k) = pmbCount.pmf(1);
    exactHistories(k) = numel(exact.hypotheses);
    scanBranches(k) = info.hypothesisCount;
end
scan = (1:scans).';
study.scans = table(scan,exactHistories,scanBranches,localGap,recursiveGap,emptyExact,emptyPMB);
study.model = model;
study.reports = reports;
end

function v = cellIntensity(post)
v = post.undetected;
for h = post.hypotheses.'
    v = v + h.weight*sum(h.mass,2);
end
end

function post = newPrior(lambda)
post.undetected = lambda;
post.hypotheses = struct('weight',1,'mass',zeros(numel(lambda),0));
end
