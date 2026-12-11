function tests = test_ch20_pmb
%TEST_CH20_PMB Verify the track-oriented projection against joint Bayes.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples')));
tc.TestData.lab = ch20_pmb();
end

function testFifthScanCountsAndMarginals(tc)
h = tc.TestData.lab.hand;
verifyEqual(tc,h.pmb.hypotheses.mass,[0.9,0.1],'AbsTol',1e-14);
verifyEqual(tc,h.sourceProbability,[0.8;0.1;0.1],'AbsTol',1e-14);
verifyEqual(tc,h.exactCount.finitePmf,[0.05,0.90,0.05],'AbsTol',1e-14);
verifyEqual(tc,h.pmbCount.finitePmf,[0.09,0.82,0.09],'AbsTol',1e-14);
verifyEqual(tc,[h.exactCount.mean,h.pmbCount.mean],[17,17]/16,'AbsTol',1e-14);
verifyEqual(tc,[h.exactCount.pmf(1),h.pmbCount.pmf(1)],exp(-1/16)*[0.05,0.09],'AbsTol',1e-14);
verifyEqual(tc,h.pmb.undetected,h.mixture.undetected);
end

function testNextEmptyScanTiltsTheTwoCountLaws(tc)
h = tc.TestData.lab.hand;
verifyEqual(tc,h.sixthExactCount.finitePmf,[4,36,1]/41,'AbsTol',1e-14);
verifyEqual(tc,h.sixthPMBCount.finitePmf,[36,164,9]/209,'AbsTol',1e-14);
verifyEqual(tc,h.sixthExactCount.mean,1/32+38/41,'AbsTol',1e-14);
verifyEqual(tc,h.sixthPMBCount.mean,1/32+182/209,'AbsTol',1e-14);
end

function testCrossingAgainstAssignmentOdds(tc)
c = tc.TestData.lab.crossing;
t = c.sweep;
w = t.p.^2./(t.p.^2+(1-t.p).^2);
verifyEqual(tc,t.directWeight,w,'AbsTol',1e-14);
verifyEqual(tc,t.exactTogether,zeros(size(w)));
verifyEqual(tc,t.pmbTogether,2*w.*(1-w),'AbsTol',1e-14);
verifyEqual(tc,c.exactJoint,[0,0.5;0.5,0],'AbsTol',1e-14);
verifyEqual(tc,c.projectedJoint,ones(2)/4,'AbsTol',1e-14);
verifyEqual(tc,sum(c.projectedJoint,1),sum(c.exactJoint,1),'AbsTol',1e-14);
verifyEqual(tc,sum(c.projectedJoint,2),sum(c.exactJoint,2),'AbsTol',1e-14);
end

function testExactOldTrackMarginalsAgainstFullCellBayes(tc)
model = tc.TestData.lab.study.model;
model.birth = [0;0];
mass = [0.59,0.13;0.24,0.55];
prior = makePrior([0;0],mass);
slots = [1-sum(mass,1);mass];
[joint,~,~,logEvidence] = ch16_exact_two(slots(:,1)*slots(:,2).',[2;1],model);
[product,info] = ch20_pmb_step(prior,model,[1;2;1]);
verifyEqual(tc,product.hypotheses.mass(:,1),sum(joint(2:end,:),2),'AbsTol',2e-14);
verifyEqual(tc,product.hypotheses.mass(:,2),sum(joint(:,2:end),1).','AbsTol',2e-14);
verifyEqual(tc,product.hypotheses.mass(:,3:5),zeros(2,3),'AbsTol',2e-14);
verifyEqual(tc,info.logLikelihood,logEvidence,'AbsTol',2e-14);
end

function testDistinctNewSlotsUseGlobalFirstDetectionProbabilities(tc)
model = tc.TestData.lab.study.model;
prior = makePrior([0.3;0.9],[0.63;0.19]);
bins = [2;1;2];
[product,info,joint] = ch20_pmb_step(prior,model,bins);
density = (model.detection.*info.predictedUndetected).*model.response(bins,:).';
density = density./sum(density,1);
expectedNewMass = density.*info.sourceProbability(2,:);
verifyEqual(tc,product.hypotheses.mass(:,2:4),expectedNewMass,'AbsTol',2e-14);
verifyEqual(tc,product.hypotheses.mass(:,2),product.hypotheses.mass(:,4),'AbsTol',2e-14);
verifyEqual(tc,product.undetected,joint.undetected);
perm = [2,3,1];
[reordered,other] = ch20_pmb_step(prior,model,bins(perm));
verifyEqual(tc,reordered.hypotheses.mass,product.hypotheses.mass(:,[1,1+perm]),'AbsTol',2e-14);
verifyEqual(tc,other.logLikelihood,info.logLikelihood,'AbsTol',2e-14);
end

function testJointUpdateExposesOnlyFeasibleAssignments(tc)
m = struct('transition',eye(2),'survival',[1;1],'birth',[0;0], ...
    'detection',[1;1],'response',eye(2),'clutter',[0;0]);
p = makePrior([0;1],[1;0]);
[joint,originalInfo] = ch19_pmbm_step(p,m,[2;1]);
[same,info,used] = ch19_pmbm_step(p,m,[2;1]);
verifyEqual(tc,same,joint);
verifyEqual(tc,info,originalInfo);
verifyEqual(tc,used,[false,true]);
[product,scan] = ch20_pmb_step(p,m,[2;1]);
verifyEqual(tc,product.hypotheses.mass,[1,0,0;0,1,0]);
verifyEqual(tc,scan.sourceProbability,[0,1;1,0;0,0]);
verifyTrue(tc,isnan(scan.newExistenceGivenUnused(2)));
end

function testEmptyPriorEmptyScanAndBirth(tc)
m = tc.TestData.lab.study.model;
p = makePrior([0;0],zeros(2,0));
[product,info,joint] = ch20_pmb_step(p,m,zeros(0,1));
verifySize(tc,product.hypotheses.mass,[2,0]);
verifyEqual(tc,product.undetected,(1-m.detection).*m.birth,'AbsTol',1e-14);
verifyEqual(tc,info.hypothesisCount,1);
verifyEqual(tc,product,joint);
verifySize(tc,info.sourceProbability,[3,0]);
end

function testPurePoissonOneBranchAlreadyPMB(tc)
m = tc.TestData.lab.study.model;
p = makePrior([0.8;0.4],zeros(2,0));
[product,info,joint] = ch20_pmb_step(p,m,[1;1;2]);
verifyEqual(tc,info.hypothesisCount,1);
verifyEqual(tc,product,joint);
verifyEqual(tc,sum(product.hypotheses.mass,1),info.sourceProbability(2,:),'AbsTol',1e-14);
end

function testEmptyScanFromAnMBKeepsItsIndependence(tc)
m = tc.TestData.lab.study.model;
p = makePrior([0.2;0.4],[0.51,0.17;0.22,0.63]);
[product,info,joint] = ch20_pmb_step(p,m,zeros(0,1));
verifyEqual(tc,info.hypothesisCount,1);
verifyEqual(tc,product,joint);
end

function testSixScanComparisonUsesTheSameInputForTheProjection(tc)
t = tc.TestData.lab.study.scans;
verifyLessThan(tc,max(t.localGap),1e-13);
verifyEqual(tc,t.exactHistories,[1;2;10;10;37;151]);
verifyEqual(tc,t.scanBranches,[1;2;7;1;5;6]);
verifyEqual(tc,t.recursiveGap(1:2),[0;0],'AbsTol',1e-14);
verifyGreaterThan(tc,t.recursiveGap(4),0.14);
verifyGreaterThan(tc,t.emptyPMB(end)-t.emptyExact(end),0.18);
end

function testInvalidPriorAndImpossibleScan(tc)
m = tc.TestData.lab.hand.model;
p = makePrior(0,zeros(1,0));
p.hypotheses = repmat(struct('weight',0.5,'mass',0.2),2,1);
verifyError(tc,@() ch20_pmb_step(p,m,1),'ch20:ExpectedPMB');
p = makePrior(0,zeros(1,0));
m.clutter = 0;
verifyError(tc,@() ch20_pmb_step(p,m,1),'ch19:ImpossibleScan');
end

function p = makePrior(intensity,mass)
p.undetected = intensity;
p.hypotheses = struct('weight',1,'mass',mass);
end
