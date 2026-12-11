function tests = test_ch19_pmbm
%TEST_CH19_PMBM Check Poisson thinning, exclusive assignments and count Bayes.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples')));
tc.TestData.lab = ch19_pmbm();
end

function testFirstDetectionAndRemainingRiders(tc)
h = tc.TestData.lab.hand;
verifyEqual(tc,h.undetected,2*(0.5).^(0:5),'AbsTol',1e-14);
verifyEqual(tc,h.occupied(4),1-exp(-1/4),'AbsTol',1e-14);
verifyEqual(tc,h.first.sourceProbability,[0;2/3;1/3],'AbsTol',1e-14);
verifyEqual(tc,h.firstCount.mean,19/24,'AbsTol',1e-14);
verifyEqual(tc,h.firstCount.pmf(1),exp(-1/8)/3,'AbsTol',1e-14);
verifyEqual(tc,exp(h.first.logLikelihood),exp(-3/16)*3/16,'AbsTol',1e-14);
end

function testSecondReportSourceRequiresGlobalWeights(tc)
h = tc.TestData.lab.hand;
verifyEqual(tc,h.second.newExistenceGivenUnused,0.5,'AbsTol',1e-14);
verifyEqual(tc,h.second.sourceProbability,[0.8;0.1;0.1],'AbsTol',1e-14);
verifyEqual(tc,h.secondCount.finitePmf,[0.05,0.90,0.05],'AbsTol',1e-14);
end

function testSpatialSourceCompetition(tc)
v = tc.TestData.lab.spatial;
old = [0.4592,0.1008];
first = [0.1596,0.7644];
scores = [old;0.44*first;0.44*[0.07,0.07]];
verifyEqual(tc,v.source,scores./sum(scores,1),'AbsTol',1e-14);
verifyEqual(tc,v.givenUnused,first./(first+0.07),'AbsTol',1e-14);
end

function testEightScansAgainstIndependentCardinalityRecursion(tc)
t = tc.TestData.lab.study.scans;
verifyEqual(tc,t.hypotheses,[1;1;1;1;2;2;10;37]);
verifyEqual(tc,t.estimate,t.reference,'AbsTol',1e-13);
verifyLessThan(tc,max(t.countGap),1e-13);
verifyLessThan(tc,max(t.intensityGap),1e-13);
verifyLessThan(tc,max(t.logEvidenceGap),1e-13);
end

function testPurePoissonRepeatedBins(tc)
m = oneCell();
m.detection = 0.8;
m.clutter = 0.3;
prior = struct('undetected',1.5,'hypotheses',struct('weight',1,'mass',zeros(1,0)));
[p,i] = ch19_pmbm_step(prior,m,[1;1;1]);
verifyEqual(tc,p.undetected,0.3,'AbsTol',1e-14);
verifyEqual(tc,p.hypotheses.mass,[0.8,0.8,0.8],'AbsTol',1e-14);
verifyEqual(tc,exp(i.logLikelihood),exp(-1.5)*1.5^3/6,'AbsTol',1e-14);
s = ch19_pmbm_counts(p,0);
verifyEqual(tc,s.pmf,exp(-0.3)*0.2^3,'AbsTol',1e-14);
verifyEqual(tc,s.tail,1-s.pmf,'AbsTol',1e-14);
end

function testUnsupportedUnusedReportCanBelongToOldTrack(tc)
m = oneCell();
prior = struct('undetected',0,'hypotheses',struct('weight',1,'mass',1));
[p,i] = ch19_pmbm_step(prior,m,1);
verifyEqual(tc,p.hypotheses.mass,1);
verifyEqual(tc,i.sourceProbability,[1;0;0]);
verifyEqual(tc,i.logLikelihood,0);
verifyTrue(tc,isnan(i.newExistenceGivenUnused));
verifyError(tc,@() ch19_pmbm_step(prior,m,[1;1]),'ch19:ImpossibleScan');
verifyError(tc,@() ch19_pmbm_step(prior,m,zeros(0,1)),'ch19:ImpossibleScan');
end

function testDeathBirthAndBlindCell(tc)
m.transition = [0,1;1,0];
m.survival = [1;0];
m.detection = [1;0];
m.birth = [0.1;0.4];
m.response = eye(2);
m.clutter = [0;0];
prior = struct('undetected',[1;3],'hypotheses',struct('weight',1,'mass',[0.4;0.3]));
[p,i] = ch19_pmbm_step(prior,m,zeros(0,1));
verifyEqual(tc,i.predictedUndetected,[0.1;1.4],'AbsTol',1e-14);
verifyEqual(tc,p.undetected,[0;1.4],'AbsTol',1e-14);
verifyEqual(tc,p.hypotheses.mass,[0;0.4],'AbsTol',1e-14);
verifyEqual(tc,i.logLikelihood,-0.1,'AbsTol',1e-14);
end

function testExistingTracksAgainstFullSpatialBayes(tc)
m.transition = [0.8,0.3;0.2,0.7];
m.survival = [0.91;0.83];
m.detection = [0.78;0.64];
m.response = [0.73,0.22;0.27,0.78];
m.birth = [0;0];
m.clutter = [0.12;0.08];
mass = [0.61,0.15;0.21,0.52];
prior = struct('undetected',[0;0],'hypotheses',struct('weight',1,'mass',mass));
slots = [1-sum(mass,1);mass];
[joint,counts,~,logEvidence] = ch16_exact_two(slots(:,1)*slots(:,2).',[1;2],m);
[p,i] = ch19_pmbm_step(prior,m,[2;1;2]);
recovered = zeros(3);
for h = p.hypotheses.'
    old = h.mass(:,1:2);
    pair = [1-sum(old,1);old];
    recovered = recovered+h.weight*pair(:,1)*pair(:,2).';
end
s = ch19_pmbm_counts(p,2);
verifyEqual(tc,recovered,joint,'AbsTol',1e-13);
verifyEqual(tc,s.pmf,counts.','AbsTol',1e-13);
verifyEqual(tc,i.logLikelihood,logEvidence,'AbsTol',1e-13);
[~,j] = ch19_pmbm_step(prior,m,[1;2;2]);
verifyEqual(tc,i.sourceProbability(:,[2,3,1]),j.sourceProbability,'AbsTol',1e-13);
verifyEqual(tc,i.logLikelihood,j.logLikelihood,'AbsTol',1e-13);
end

function testDifferentPriorHypothesesReweighted(tc)
m = oneCell();
m.clutter = 0.25;
h = struct('weight',{0.3,0.7},'mass',{1,zeros(1,0)});
[p,i] = ch19_pmbm_step(struct('undetected',0,'hypotheses',h),m,1);
scores = [0.3;0.7*0.25];
verifyEqual(tc,[p.hypotheses.weight].',scores/sum(scores),'AbsTol',1e-14);
verifyEqual(tc,i.sourceProbability,[scores(1);0;scores(2)]/sum(scores),'AbsTol',1e-14);
end

function testBlindSensorAndZeroWeightParent(tc)
m = oneCell();
m.detection = 0;
m.clutter = 0.4;
h = struct('weight',{0,1},'mass',{0.9,0.2});
prior = struct('undetected',0.6,'hypotheses',h);
[p,i] = ch19_pmbm_step(prior,m,1);
verifyEqual(tc,numel(p.hypotheses),1);
verifyEqual(tc,p.undetected,0.6);
verifyEqual(tc,p.hypotheses.mass,[0.2,0],'AbsTol',1e-14);
verifyEqual(tc,i.sourceProbability,[0;0;1]);
end

function testModelAndPriorValidation(tc)
m = oneCell();
prior = struct('undetected',0,'hypotheses',struct('weight',1,'mass',1));
verifyError(tc,@() ch19_pmbm_step(prior,m,2),'ch19:InvalidModel');
m.response = 0.5;
verifyError(tc,@() ch19_pmbm_step(prior,m,1),'ch19:InvalidModel');
m.response = 1;
prior.hypotheses.mass = 1.1;
verifyError(tc,@() ch19_pmbm_step(prior,m,1),'ch19:InvalidPrior');
end

function model = oneCell()
model = struct('transition',1,'survival',1,'birth',0,'detection',1,'response',1,'clutter',0);
end
