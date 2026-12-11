function lab = ch21_trajectory_pmbm()
%CH21_TRAJECTORY_PMBM Reproduce the complete-path and lifetime experiments.
%   lab.crossing has two explanations with identical endpoint sets.
%   lab.ending contrasts an empty scan with a later detection. lab.first
%   separates first detection from birth. lab.study checks both trajectory
%   recursions and a complete-path Bayes calculation over a short record.
%   ch21_trajectory_pmbm_figures(lab,"figures") writes the three plots.

lab.crossing = twoRoutes();
lab.ending = endTime();
lab.first = firstDetection();
lab.study = batchCheck();
end

function out = twoRoutes()
m = twoCellModel();
m.survival = [1;1];
m.detection = [1;1];
m.response = eye(2);
m.clutter = [0;0];
m.transition = [3,1;1,3]/4;
prior = knownRiders(2,"all");
[post,info] = ch21_trajectory_pmbm_step(prior,m,[1;2]);
% The first track starts on the left. Its second cell identifies the
% route pair because exactly one report came from each occupied cell.
mass = zeros(size(post.undetected));
for h = post.hypotheses.'
    mass = mass+h.weight*h.mass(:,1);
end
out.stay = sum(mass(post.paths(:,2)==1));
out.swap = sum(mass(post.paths(:,2)==2));
out.scanProbability = exp(info.logLikelihood);
out.routes = {[1,1;2,2],[1,2;2,1]};
out.endpointJoint = oldTrackStates(ch21_trajectory_slice(post));
end

function out = endTime()
m = struct('transition',1,'survival',0.8,'birth',0,'detection',0.75,'response',1,'clutter',0);
a = knownRiders(1,"all");
b = knownRiders(1,"alive");
[a,missInfo] = ch21_trajectory_pmbm_step(a,m,zeros(0,1));
b = ch21_trajectory_pmbm_step(b,m,zeros(0,1));
[empty,emptyInfo] = ch21_trajectory_pmbm_step(a,m,zeros(0,1));
[hit,hitInfo] = ch21_trajectory_pmbm_step(a,m,1);
out.endAtTwo = endMass(a);
out.endAfterEmpty = endMass(empty);
out.endAfterHit = endMass(hit);
out.emptyProbability = exp(missInfo.logLikelihood);
out.thirdEvidence = exp([emptyInfo.logLikelihood,hitInfo.logLikelihood]);
out.ever = sum(out.endAtTwo);
out.alive = sum(b.hypotheses.mass,'all');
atTwo = ch19_pmbm_counts(ch21_trajectory_slice(hit,2),0);
out.aliveAtTwoGivenHit = atTwo.occupied;
end

function p = endMass(post)
scans = size(post.paths,2);
last = max((post.paths>0).*(1:scans),[],2);
mass = zeros(size(post.undetected));
for h = post.hypotheses.'
    mass = mass + h.weight*h.mass(:,1);
end
p = accumarray(last,mass,[scans,1]);
end

function out = firstDetection()
m = struct('transition',1,'survival',0.8,'birth',1,'detection',0.5,'response',1,'clutter',0.1);
a = ch21_trajectory_pmbm_step([],m,zeros(0,1),"all");
m.birth = 0.2;
[a,info] = ch21_trajectory_pmbm_step(a,m,1);
mass = a.hypotheses.mass(:,1);
out.existence = sum(mass);
out.startGivenPresence = [sum(mass(a.paths(:,1)>0));sum(mass(a.paths(:,1)==0))]/out.existence;
out.undetectedEver = sum(a.undetected);
out.undetectedAlive = sum(a.undetected(a.paths(:,end)>0));
out.source = info.sourceProbability;
end

function study = batchCheck()
m = twoCellModel();
reports = {[1;2],zeros(0,1),1,[2;2]};
allTrips = knownRiders(2,"all");
aliveTrips = knownRiders(2,"alive");
point = ch21_trajectory_slice(allTrips);
n = numel(reports);
pairs = zeros(n,1);
histories = zeros(n,1);
pathTV = zeros(n,1);
endpointTV = zeros(n,1);
logEvidenceGap = zeros(n,1);
allMean = zeros(n,1);
aliveMean = zeros(n,1);
logEvidence = 0;
for i = 1:n
    [allTrips,scanInfo] = ch21_trajectory_pmbm_step(allTrips,m,reports{i});
    aliveTrips = ch21_trajectory_pmbm_step(aliveTrips,m,reports{i});
    point = ch19_pmbm_step(point,m,reports{i});
    ref = ch21_two_rider_reference(m,reports(1:i));
    joint = pairLaw(allTrips,ref);
    pairs(i) = numel(joint);
    histories(i) = numel(allTrips.hypotheses);
    pathTV(i) = sum(abs(joint-ref.joint),'all')/2;
    pointLaw = oldTrackStates(point);
    fromAll = oldTrackStates(ch21_trajectory_slice(allTrips));
    fromAlive = oldTrackStates(ch21_trajectory_slice(aliveTrips));
    endpointTV(i) = max(sum(abs(pointLaw-fromAll),'all'),sum(abs(pointLaw-fromAlive),'all'))/2;
    logEvidence = logEvidence+scanInfo.logLikelihood;
    logEvidenceGap(i) = abs(logEvidence-ref.logEvidence);
    allCount = ch19_pmbm_counts(allTrips,0);
    liveCount = ch19_pmbm_counts(aliveTrips,0);
    allMean(i) = allCount.mean;
    aliveMean(i) = liveCount.mean;
end
scan = (2:n+1).';
study.scans = table(scan,pairs,histories,allMean,aliveMean,pathTV,endpointTV,logEvidenceGap);
[ordered,idx] = sort(joint(:),'descend');
idx = idx(1:5);
[left,right] = ind2sub(size(joint),idx);
study.topLeft = ref.leftPaths(left,:);
study.topRight = ref.rightPaths(right,:);
study.top = [ordered(1:5),ref.joint(idx)];
study.model = m;
study.reports = reports;
end

function joint = pairLaw(post,ref)
[hasLeft,left] = ismember(ref.leftPaths,post.paths,'rows');
[hasRight,right] = ismember(ref.rightPaths,post.paths,'rows');
assert(all(hasLeft) && all(hasRight),'A reference path is missing from the trajectory grid.');
joint = zeros(numel(left),numel(right));
for h = post.hypotheses.'
    joint = joint + h.weight*h.mass(left,1)*h.mass(right,2).';
end
end

function joint = oldTrackStates(post)
% The first row/column represents absence, followed by the two road cells.
joint = zeros(1+numel(post.undetected));
for h = post.hypotheses.'
    mass = h.mass(:,1:2);
    slots = [1-sum(mass,1);mass];
    joint = joint+h.weight*slots(:,1)*slots(:,2).';
end
end

function post = knownRiders(cells,scope)
post = struct('paths',(1:cells).','cellCount',cells,'scope',scope,'undetected',zeros(cells,1), ...
    'hypotheses',struct('weight',1,'mass',eye(cells)));
end

function m = twoCellModel()
m.transition = [0.78,0.23;0.22,0.77];
m.survival = [0.86;0.71];
m.birth = [0;0];
m.detection = [0.82;0.67];
m.response = [0.88,0.18;0.12,0.82];
m.clutter = [0.12;0.09];
end
