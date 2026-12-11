function tests = test_ch17_glmb
%TEST_CH17_GLMB Check hypotheses, labeled marginals and scan evidence.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples')));
tc.TestData.lab = ch17_glmb("",4);
end

function testTwoScanCalculationAndDependence(tc)
h = tc.TestData.lab.hand;
verifyEqual(tc,h.historyMass,[9/13,3/11;4/13,8/11],'AbsTol',1e-14);
verifyEqual(tc,exp(h.firstInfo.logEvidence),13/25,'AbsTol',1e-14);
verifyEqual(tc,exp(h.secondInfo.logEvidence),33/104,'AbsTol',1e-14);
verifyEqual(tc,h.firstInfo.countPmf,[0;0;1],'AbsTol',1e-14);
verifyEqual(tc,h.firstInfo.existence,[1;1],'AbsTol',1e-14);
verifyEqual(tc,trace(h.joint),0);
verifyEqual(tc,trace(h.independent),72/169,'AbsTol',1e-14);
joint = ch17_label_pair(h.second);
verifyEqual(tc,joint(2,2),1,'AbsTol',1e-14);
verifyEqual(tc,ch17_label_pair(h.first,[2,1]),h.joint.','AbsTol',1e-14);
verifyEqual(tc,h.secondInfo.expanded,4);
end

function testGlobalCapAndDelayedEvidence(tc)
m = tc.TestData.lab.hand.model;
[one,info1] = ch17_glmb_step([],[1;2],m,1);
verifyEqual(tc,info1.discardedMass,4/13,'AbsTol',1e-14);
verifyEqual(tc,one.history,[1;2]);
[child,info2] = ch17_glmb_step(one,[1;1],m,1);
verifyEqual(tc,child.history(:,1),[1;2]);
verifyEqual(tc,info2.discardedMass,1/2,'AbsTol',1e-14);
verifyEqual(tc,exp(info2.logEvidence),1/8,'AbsTol',1e-14);
s = tc.TestData.lab.sweep;
verifyEqual(tc,s.probability([1,end],1),[4/13;8/11],'AbsTol',1e-14);
verifyEqual(tc,s.probability(:,2),zeros(size(s.strength)));
end

function testStaggeredBirthsSurvivalAndNoReuse(tc)
m = struct('birthScan',[1;2;3],'birthExistence',[0.6;0.4;0.7], ...
    'birthSpatial',ones(1,3),'survival',1,'transition',1,'response',1,'detection',0,'clutter',0);
p = [];
for k = 1:3
    [p,info] = ch17_glmb_step(p,[],m);
    expected = m.birthExistence .* (m.birthScan<=k);
    verifyEqual(tc,info.existence,expected,'AbsTol',1e-14);
end
verifyEqual(tc,info.countPmf,conv(conv([0.4;0.6],[0.6;0.4]),[0.3;0.7]),'AbsTol',1e-14);
verifyEqual(tc,ch17_label_pair(p,[1,3]),[0.4;0.6]*[0.3,0.7],'AbsTol',1e-14);
m.survival = 0;
[p,dead] = ch17_glmb_step(p,[],m);
[~,later] = ch17_glmb_step(p,[],m);
verifyEqual(tc,dead.countPmf,[1;0;0;0],'AbsTol',1e-14);
verifyEqual(tc,later.existence,zeros(3,1));
end

function testRepeatedReportsIncludePoissonMultiplicity(tc)
% Bin counts are unordered. Each rider report can fill a distinct token.
m = struct('birthScan',[1;1],'birthExistence',[0.5;0.5],'birthSpatial',[1,1], ...
    'survival',1,'transition',1,'response',1,'detection',1,'clutter',0.25);
[p,info] = ch17_glmb_step([],[1;1],m);
verifyEqual(tc,info.countPmf,[1;16;32]/49,'AbsTol',1e-14);
verifyEqual(tc,exp(info.logEvidence),49/128*exp(-0.25),'AbsTol',1e-14);
verifyEqual(tc,ch17_label_pair(p),[1,8;8,32]/49,'AbsTol',1e-14);
m.clutter = 0;
[p,info] = ch17_glmb_step([],[1;1],m);
verifyEqual(tc,[p.weight],[0.5,0.5],'AbsTol',1e-14);
verifyEqual(tc,info.countPmf,[0;0;1],'AbsTol',1e-14);
verifyEqual(tc,exp(info.logEvidence),0.25,'AbsTol',1e-14);
end

function testLabelsKeepTheirOriginalBirthScan(tc)
m = tc.TestData.lab.hand.model;
p = ch17_glmb_step([],[1;2],m);
m.birthScan(1) = 2;
verifyError(tc,@() ch17_glmb_step(p,[1;1],m),'ch17:InvalidBirthHistory');
end

function testReorderingReportsRenamesOnlyTheirIndices(tc)
m = tc.TestData.lab.hand.model;
m.birthExistence = [0.8;0.6];
m.detection = [0.8;0.35];
m.response = [0.75,0.2;0.25,0.8];
m.clutter = [0.1;0.3];
bins = [2;1;2];
perm = [2;3;1];
[p,a] = ch17_glmb_step([],bins,m);
[q,b] = ch17_glmb_step([],bins(perm),m);
verifyEqual(tc,a.logEvidence,b.logEvidence,'AbsTol',2e-14);
verifyEqual(tc,ch17_label_pair(p),ch17_label_pair(q),'AbsTol',2e-14);
mapsP = horzcat(p.history).';
mapsQ = horzcat(q.history).';
used = mapsQ>0;
mapsQ(used) = perm(mapsQ(used));
verifyEqual(tc,sortrows([mapsP,[p.weight].']),sortrows([mapsQ,[q.weight].']),'AbsTol',2e-14);
verifyTrue(tc,all(mapsP(:,1)<=0 | mapsP(:,1)~=mapsP(:,2)));
end

function testRareClutterAndImpossibleScans(tc)
m = struct('birthScan',2,'birthExistence',0.5,'birthSpatial',1, ...
    'survival',1,'transition',1,'response',1,'detection',1,'clutter',1e-30);
[~,info] = ch17_glmb_step([],ones(15,1),m);
verifyEqual(tc,info.logEvidence,15*log(1e-30)-1e-30-gammaln(16),'AbsTol',5e-12);
verifyEqual(tc,info.countPmf,[1;0]);
verifyEqual(tc,exp(info.logEvidence),0);
m.clutter = 0;
verifyError(tc,@() ch17_glmb_step([],1,m),'ch17:ImpossibleScan');
m.birthScan = 1;
verifyError(tc,@() ch17_glmb_step([],[1;1],m),'ch17:ImpossibleScan');
end

function testCapAppliesAcrossParentsAndPredictedSubsets(tc)
m = tc.TestData.lab.hand.model;
m.birthExistence = [0.72;0.60];
m.detection = [0.70;0.55];
m.survival = [0.87;0.94];
m.clutter = [0.15;0.23];
m.response = [0.8,0.31;0.2,0.69];
p = ch17_glmb_step([],1,m);
[full,a] = ch17_glmb_step(p,[1;2],m);
[top,b] = ch17_glmb_step(p,[1;2],m,3);
expected = [full.weight];
verifyEqual(tc,[top.weight],expected(1:3)/sum(expected(1:3)),'AbsTol',2e-14);
verifyEqual(tc,b.discardedMass,sum(expected(4:end)),'AbsTol',2e-14);
verifyEqual(tc,b.logEvidence,a.logEvidence,'AbsTol',2e-14);
verifyEqual(tc,b.expanded,a.expanded);
for j = 1:3
    verifyEqual(tc,top(j).history,full(j).history);
end
end

function testSingleLabelBayesAndSharedTransition(tc)
m = struct('birthScan',1,'birthExistence',0.5,'birthSpatial',[0.5;0.5], ...
    'survival',[1;1],'transition',eye(2),'response',[0.75,0.25;0.25,0.75], ...
    'detection',[0.5;0.5],'clutter',[0.125;0.125]);
[~,info] = ch17_glmb_step([],1,m);
verifyEqual(tc,info.countPmf,[2;5]/7,'AbsTol',1e-14);
verifyEqual(tc,info.mass,[7;3]/14,'AbsTol',1e-14);
m.birthScan = [1;1];
m.birthExistence = [0.6;0.25];
m.birthSpatial = repmat(m.birthSpatial,1,2);
p = ch17_glmb_step([],[],m);
[pair,~] = ch17_glmb_step(p,1,m);
m.transition = repmat(m.transition,1,1,2);
expanded = ch17_glmb_step(p,1,m);
verifyEqual(tc,pair,expanded);
end

function testDenseReferenceAndPrivateStream(tc)
before = rng;
lab = ch17_glmb("",4);
verifyEqual(tc,rng,before);
verifyEqual(tc,lab,tc.TestData.lab);
verifyLessThan(tc,lab.study.maxFullTV,2e-12);
verifyEqual(tc,lab.study.keptByScan(:,3),ones(4,1));
verifyGreaterThan(tc,lab.study.expandedByScan(end,1),lab.study.keptByScan(end,2));
end
