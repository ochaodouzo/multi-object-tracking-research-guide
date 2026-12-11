function tests = test_ch21_trajectory_pmbm
%TEST_CH21_TRAJECTORY_PMBM Check complete paths, time slices and scan evidence.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples')));
tc.TestData.lab = ch21_trajectory_pmbm();
end

function testCrossingPreservesBothRoutes(tc)
c = tc.TestData.lab.crossing;
verifyEqual(tc,[c.stay,c.swap,c.scanProbability],[0.9,0.1,5/8],'AbsTol',1e-14);
verifyEqual(tc,c.endpointJoint,[0,0,0;0,0,0.9;0,0.1,0],'AbsTol',1e-14);
end

function testEmptyScansDistinguishPastAndCurrentExistence(tc)
e = tc.TestData.lab.ending;
verifyEqual(tc,[e.ever,e.alive,e.emptyProbability],[1,0.5,0.4],'AbsTol',1e-14);
verifyEqual(tc,e.endAtTwo,[1;1]/2,'AbsTol',1e-14);
verifyEqual(tc,e.endAfterEmpty,[5;1;1]/7,'AbsTol',1e-14);
verifyEqual(tc,e.thirdEvidence,[0.7,0.3],'AbsTol',1e-14);
end

function testLaterDetectionRevisesEarlierPresence(tc)
e = tc.TestData.lab.ending;
verifyEqual(tc,e.endAfterHit,[0;0;1],'AbsTol',1e-14);
verifyEqual(tc,e.aliveAtTwoGivenHit,1,'AbsTol',1e-14);
end

function testFirstReportCanComeFromEarlierBirth(tc)
f = tc.TestData.lab.first;
verifyEqual(tc,f.existence,3/4,'AbsTol',1e-14);
verifyEqual(tc,f.startGivenPresence,[2;1]/3,'AbsTol',1e-14);
verifyEqual(tc,[f.undetectedEver,f.undetectedAlive],[0.4,0.3],'AbsTol',1e-14);
verifyEqual(tc,f.source,[0;3/4;1/4],'AbsTol',1e-14);
end

function testCompletePathLawAgainstIndependentBayes(tc)
s = tc.TestData.lab.study;
t = s.scans;
verifyEqual(tc,t.pairs,[9;49;225;961]);
verifyLessThan(tc,max(t.pathTV),1e-12);
verifyLessThan(tc,max(t.logEvidenceGap),1e-12);
verifyEqual(tc,s.top(:,1),s.top(:,2),'AbsTol',1e-14);
verifyEqual(tc,s.topLeft(1,:),[1,1,1,1,2]);
verifyEqual(tc,s.topRight(1,:),[2,2,0,0,0]);
verifyEqual(tc,s.top(1,1),0.103386001657035,'AbsTol',1e-14);
end

function testEndpointLawAgainstCurrentStatePmbm(tc)
t = tc.TestData.lab.study.scans;
verifyLessThan(tc,max(t.endpointTV),1e-12);
verifyEqual(tc,t.allMean,2*ones(4,1),'AbsTol',1e-13);
verifyEqual(tc,t.aliveMean(end),1.18459053980423,'AbsTol',1e-12);
end

function testPositiveBirthsAndRepeatedBinWithBothScopes(tc)
m = tc.TestData.lab.study.model;
m.birth = [0.6;0.2];
reports = {zeros(0,1),[2;2],[1;2]};
allTrips = [];
liveTrips = [];
point = struct('undetected',[0;0],'hypotheses',struct('weight',1,'mass',zeros(2,0)));
for k = 1:numel(reports)
    [allTrips,allInfo] = ch21_trajectory_pmbm_step(allTrips,m,reports{k},"all");
    [liveTrips,liveInfo] = ch21_trajectory_pmbm_step(liveTrips,m,reports{k},"alive");
    [point,pointInfo] = ch19_pmbm_step(point,m,reports{k});
    for post = {allTrips,liveTrips}
        slice = ch21_trajectory_slice(post{1});
        verifyEqual(tc,slice.undetected,point.undetected,'AbsTol',1e-14);
        for z = [0,1,0.32,0.83;1,0,0.74,0.21]
            verifyEqual(tc,countTransform(slice,z),countTransform(point,z),'AbsTol',1e-13);
        end
    end
    verifyEqual(tc,[allInfo.logLikelihood,liveInfo.logLikelihood], ...
        repmat(pointInfo.logLikelihood,1,2),'AbsTol',1e-13);
    verifyEqual(tc,allInfo.sourceProbability,pointInfo.sourceProbability,'AbsTol',1e-13);
    verifyEqual(tc,liveInfo.sourceProbability,pointInfo.sourceProbability,'AbsTol',1e-13);
    % Compare the path-wise joint law for the set of surviving trajectories.
    keep = allTrips.paths(:,end)>0;
    [found,idx] = ismember(liveTrips.paths,allTrips.paths(keep,:),'rows');
    verifyTrue(tc,all(found));
    z = 0.2+0.7*(1:size(liveTrips.paths,1)).'/size(liveTrips.paths,1);
    probe = ones(size(allTrips.paths,1),1);
    indices = find(keep);
    probe(indices(idx)) = z;
    verifyEqual(tc,countTransform(allTrips,probe),countTransform(liveTrips,z),'AbsTol',1e-13);
end
end

function testSureDepartureKeepsPastTripAndMakesNoReport(tc)
m = struct('birth',0,'survival',0,'transition',1,'detection',1,'response',1,'clutter',0);
prior = struct('paths',1,'cellCount',1,'scope',"all",'undetected',0, ...
    'hypotheses',struct('weight',1,'mass',1));
allTrips = ch21_trajectory_pmbm_step(prior,m,zeros(0,1));
prior.scope = "alive";
liveTrips = ch21_trajectory_pmbm_step(prior,m,zeros(0,1));
old = ch21_trajectory_slice(allTrips,1);
current = ch21_trajectory_slice(allTrips);
survivorsAtOne = ch21_trajectory_slice(liveTrips,1);
verifyEqual(tc,old.hypotheses.mass,1);
verifyEqual(tc,current.hypotheses.mass,0);
verifyEqual(tc,survivorsAtOne.hypotheses.mass,0);
m.survival = 1;
verifyError(tc,@() ch21_trajectory_pmbm_step(allTrips,m,1),'ch19:ImpossibleScan');
end

function testBlindSensorAndCertainSurvival(tc)
m = struct('birth',1,'survival',1,'transition',1,'detection',0,'response',1,'clutter',0);
a = ch21_trajectory_pmbm_step([],m,zeros(0,1));
m.birth = 0;
b = ch21_trajectory_pmbm_step(a,m,zeros(0,1));
verifyEqual(tc,b.undetected(b.paths(:,1)==1 & b.paths(:,2)==1),1);
verifyEqual(tc,sum(b.undetected),1);
verifyEmpty(tc,b.hypotheses.mass);
end

function testRejectsGapsScopeChangesAndMissingScans(tc)
m = struct('birth',0,'survival',1,'transition',1,'detection',1,'response',1,'clutter',0);
prior = struct('paths',[1,0,1],'cellCount',1,'scope',"all",'undetected',0, ...
    'hypotheses',struct('weight',1,'mass',1));
verifyError(tc,@() ch21_trajectory_pmbm_step(prior,m,1),'ch21:InvalidPaths');
prior.paths = 1;
verifyError(tc,@() ch21_trajectory_pmbm_step(prior,m,1,"alive"),'ch21:IncompatiblePrior');
verifyError(tc,@() ch21_trajectory_slice(prior,2),'ch21:InvalidScan');
prior.scope = "alive";
prior.paths = [1,0];
verifyError(tc,@() ch21_trajectory_pmbm_step(prior,m,1),'ch21:InvalidPaths');
end

function testReferenceIsNormalizedAndRejectsLaterBirths(tc)
s = tc.TestData.lab.study;
r = ch21_two_rider_reference(s.model,s.reports);
verifyEqual(tc,sum(r.joint,'all'),1,'AbsTol',1e-14);
initial = ch21_two_rider_reference(s.model,{});
verifyEqual(tc,initial.joint,1);
verifyEqual(tc,initial.logEvidence,0);
m = s.model;
m.birth(1) = 1;
verifyError(tc,@() ch21_two_rider_reference(m,s.reports),'ch21:ReferenceModel');
end

function value = countTransform(post,z)
% Evaluate the probability generating functional for Poisson + MBM counts.
bernoulli = 0;
for h = post.hypotheses.'
    bernoulli = bernoulli+h.weight*prod(1+(z-1).'*h.mass);
end
value = exp((z-1).'*post.undetected)*bernoulli;
end
