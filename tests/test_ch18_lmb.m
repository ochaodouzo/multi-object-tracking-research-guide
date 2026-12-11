function tests = test_ch18_lmb
%TEST_CH18_LMB Check labeled first moments, count laws and recursive use.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples')));
tc.TestData.lab = ch18_lmb("",3);
end

function testOneReportFixesCountBeforeProjection(tc)
h = tc.TestData.lab.hand;
verifyEqual(tc,h.exactCount,[0;1;0],'AbsTol',1e-14);
verifyEqual(tc,h.info.countBeforeProjection,h.exactCount,'AbsTol',1e-14);
verifyEqual(tc,h.projected.countPmf,[6;13;6]/25,'AbsTol',1e-14);
verifyEqual(tc,h.projected.r,[3;2]/5,'AbsTol',1e-14);
verifyEqual(tc,h.projected.spatial,eye(2),'AbsTol',1e-14);
verifyEqual(tc,exp(h.info.logEvidence),0.5,'AbsTol',1e-14);
verifyEqual(tc,sum(h.exactJoint,1),sum(h.projectedJoint,1),'AbsTol',1e-14);
verifyEqual(tc,sum(h.exactJoint,2),sum(h.projectedJoint,2),'AbsTol',1e-14);
verifyEqual(tc,(0:2)*h.projected.countPmf,(0:2)*h.exactCount,'AbsTol',1e-14);
verifyEqual(tc,((0:2)-1).^2*h.projected.countPmf,12/25,'AbsTol',1e-14);
end

function testEmptyLeftScanAndEvidence(tc)
v = tc.TestData.lab.sweep;
p = v.detection;
noReport = 1-3*p/5;
verifyEqual(tc,v.emptyProbability,noReport,'AbsTol',1e-14);
verifyEqual(tc,v.exactR(:,1),(3/5)*(1-p)./noReport,'AbsTol',1e-14);
verifyEqual(tc,v.exactR(:,2),(2/5)./noReport,'AbsTol',1e-14);
verifyEqual(tc,v.lmbR(:,1),v.exactR(:,1),'AbsTol',1e-14);
verifyEqual(tc,v.lmbR(:,2),repmat(2/5,size(p)),'AbsTol',1e-14);
end

function testTwoCertainLabelsCanStillLoseLocationDependence(tc)
m = tc.TestData.lab.hand.model;
m.birthExistence = [1;1];
m.birthSpatial = [0.6,0.4;0.4,0.6];
m.response = eye(2);
m.clutter = [0;0];
[p,i] = ch18_lmb_step([],[1;2],m);
slots = [1-p.r.';p.spatial.*p.r.'];
product = slots(:,1)*slots(:,2).';
verifyEqual(tc,p.r,[1;1]);
verifyEqual(tc,p.spatial,[9,4;4,9]/13,'AbsTol',1e-14);
verifyEqual(tc,i.countBeforeProjection,p.countPmf,'AbsTol',1e-14);
verifyEqual(tc,trace(product),72/169,'AbsTol',1e-14);
end

function testRecursiveUpdateUsesPreviousProduct(tc)
h = tc.TestData.lab.hand;
m = h.model;
m.transition = [0.82,0.24;0.18,0.76];
m.survival = [0.91;0.87];
m.detection = [0.84;0.59];
m.response = [0.79,0.18;0.21,0.82];
m.clutter = [0.13;0.07];
bins = [2;1;2];
[joint,pmf,~,logEvidence] = ch16_exact_two(h.projectedJoint,[1;2],m);
[p,i] = ch18_lmb_step(h.projected,bins,m);
mass = [sum(joint(2:end,:),2),sum(joint(:,2:end),1).'];
verifyEqual(tc,p.r,sum(mass,1).','AbsTol',2e-14);
verifyEqual(tc,p.spatial.*p.r.',mass,'AbsTol',2e-14);
verifyEqual(tc,i.countBeforeProjection,pmf,'AbsTol',2e-14);
verifyEqual(tc,i.logEvidence,logEvidence,'AbsTol',2e-14);
[q,reordered] = ch18_lmb_step(h.projected,bins([2,1,3]),m);
verifyEqual(tc,q.spatial,p.spatial,'AbsTol',2e-14);
verifyEqual(tc,reordered.logEvidence,logEvidence,'AbsTol',2e-14);
end

function testRepeatedBinWithPoissonClutter(tc)
m = struct('birthScan',[1;1],'birthExistence',[0.5;0.5],'birthSpatial',[1,1], ...
    'survival',1,'transition',1,'response',1,'detection',1,'clutter',0.25);
[p,i] = ch18_lmb_step([],[1;1],m);
verifyEqual(tc,i.countBeforeProjection,[1;16;32]/49,'AbsTol',1e-14);
verifyEqual(tc,p.r,[40;40]/49,'AbsTol',1e-14);
verifyEqual(tc,exp(i.logEvidence),exp(-0.25)*49/128,'AbsTol',1e-14);
verifyTrue(tc,all(i.assignments(:,1)<=0 | i.assignments(:,1)~=i.assignments(:,2)));
m.clutter = 0;
[p,i] = ch18_lmb_step([],[1;1],m);
verifyEqual(tc,p.countPmf,[0;0;1]);
verifyEqual(tc,i.weights,[0.5;0.5]);
end

function testStaggeredBirthsAndLabelMotion(tc)
m = struct('birthScan',[1;2;3],'birthExistence',[1;0.7;0.3], ...
    'birthSpatial',[1,0,1;0,1,0],'survival',[0.5;1],'detection',[0;0], ...
    'response',[1,1],'clutter',0);
m.transition = cat(3,[0,1;1,0],eye(2),eye(2));
p = ch18_lmb_step([],[],m);
[p,i] = ch18_lmb_step(p,[],m);
verifyEqual(tc,i.predictedMass,[0,0,0;0.5,0.7,0],'AbsTol',1e-14);
verifyEqual(tc,p.r,[0.5;0.7;0],'AbsTol',1e-14);
p = ch18_lmb_step(p,[],m);
verifyEqual(tc,p.spatial,[1,0,1;0,1,0],'AbsTol',1e-14);
verifyEqual(tc,p.r,[0.5;0.7;0.3],'AbsTol',1e-14);
m.survival(:) = 0;
p = ch18_lmb_step(p,[],m);
p = ch18_lmb_step(p,[],m);
verifyEqual(tc,p.countPmf,[1;0;0;0]);
verifyEqual(tc,p.spatial,zeros(2,3));
end

function testRareClutterAndInvalidSupport(tc)
m = struct('birthScan',2,'birthExistence',0.5,'birthSpatial',1, ...
    'survival',1,'detection',1,'response',1,'transition',1,'clutter',1e-30);
[p,i] = ch18_lmb_step([],ones(15,1),m);
verifyEqual(tc,i.logEvidence,15*log(1e-30)-1e-30-gammaln(16),'AbsTol',5e-12);
verifyEqual(tc,p.r,0);
m.clutter = 0;
verifyError(tc,@() ch18_lmb_step(p,[1;1],m),'ch18:ImpossibleScan');
m.birthScan = 3;
verifyError(tc,@() ch18_lmb_step(p,[],m),'ch18:ChangedLabels');
end

function testObservationTreeAndFirstMoment(tc)
study = tc.TestData.lab.study;
verifyEqual(tc,study.sequencesByScan,[6;36;216]);
verifyEqual(tc,study.totalProbability,ones(3,1),'AbsTol',1e-12);
verifyLessThan(tc,max(abs(study.metricsByScan(:,[1,4],1)),[],'all'),1e-13);
verifyEqual(tc,study.metricsByScan(1,:,1),study.metricsByScan(1,:,2),'AbsTol',1e-13);
verifyGreaterThan(tc,study.metricsByScan(3,1,2),0.01);
verifyGreaterThan(tc,study.metricsByScan(3,4,2),0.01);
end
