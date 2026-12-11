function tests = test_ch16_member
%TEST_CH16_MEMBER Check multi-Bernoulli weights, locations and count laws.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples')));
tc.TestData.model = struct('transition',eye(2),'survival',ones(2,1),'detection',[0.5;0.5], ...
    'response',[0.75,0.25;0.25,0.75],'clutter',[0.125;0.125]);
tc.TestData.prior = struct('r',0.5,'spatial',[0.5;0.5]);
end

function testHandCalculation(tc)
h = ch16_member("",1).hand;
verifyEqual(tc,h.exactPmf,[2;5;0]/7,'AbsTol',1e-14);
verifyEqual(tc,h.exactMass,[7;3]/14,'AbsTol',1e-14);
verifyEqual(tc,h.original.r,[1/3;4/7],'AbsTol',1e-14);
verifyEqual(tc,h.balanced.r,[1/3;8/21],'AbsTol',1e-14);
verifyEqual(tc,h.original.pmf,[6;11;4]/21,'AbsTol',1e-14);
verifyEqual(tc,h.balanced.pmf,[26;29;8]/63,'AbsTol',1e-14);
verifyEqual(tc,h.original.mass,[25;13]/42,'AbsTol',1e-14);
verifyEqual(tc,h.balanced.mass,[19;11]/42,'AbsTol',1e-14);
end

function testDifferentReportStateWeightsWhenTwoRidersCompete(tc)
p = struct('r',[0.6;0.3],'spatial',eye(2));
m = tc.TestData.model;
m.detection = [0.8;0.4];
y = [2;0];
[original,im] = ch16_member_step(p,[],y,m,"MeMBer");
[balanced,ic] = ch16_member_step(p,[],y,m,"CBMeMBer");
q = [0.6;0.1];
a = [0.52;0.88];
u = p.r .* q ./ a;
oddsSpatial = [0.6/0.4;0.3/0.7] .* q;
verifyEqual(tc,im.reportBins,[1;1]);
verifyEqual(tc,im.reportR,repmat(sum(u)/(0.125+sum(u)),2,1),'AbsTol',1e-14);
verifyEqual(tc,ic.reportR,repmat(sum(u.*(1-p.r)./a)/(0.125+sum(u)),2,1),'AbsTol',1e-14);
verifyEqual(tc,original.spatial(:,3:4),repmat(u/sum(u),1,2),'AbsTol',1e-14);
verifyEqual(tc,balanced.spatial(:,3:4),repmat(oddsSpatial/sum(oddsSpatial),1,2),'AbsTol',1e-14);
verifyEqual(tc,sum(balanced.mass),(0:4)*balanced.pmf,'AbsTol',1e-14);
verifyEqual(tc,sum(balanced.pmf),1,'AbsTol',1e-14);
% For a single report the balanced mean also holds with competing candidates.
slots = [1-p.r.';p.spatial.*p.r.'];
[~,exactPmf,~] = ch16_exact_two(slots(:,1)*slots(:,2).',[1;0],m);
singleReport = ch16_member_step(p,[],[1;0],m);
verifyEqual(tc,sum(singleReport.r),[0,1,2]*exactPmf,'AbsTol',1e-14);
end

function testPredictionSurvivalBirthAndNoSensorCoverage(tc)
m = tc.TestData.model;
m.transition = [0.7,0.1;0.3,0.9];
m.survival = [0.5;1];
m.detection(:) = 0;
p = struct('r',0.8,'spatial',[0.25;0.75]);
birth = struct('r',0.4,'spatial',[1;0]);
[post,info] = ch16_member_step(p,birth,[2;1],m);
verifyEqual(tc,info.predicted.r,[0.7;0.4],'AbsTol',1e-14);
verifyEqual(tc,post.spatial,[13/70,1;57/70,0],'AbsTol',1e-14);
verifyEqual(tc,post.pmf,[0.18;0.54;0.28],'AbsTol',1e-14);
verifyEqual(tc,info.reportR,zeros(3,1));
end

function testEmptyScanIsExactForIndependentComponents(tc)
m = tc.TestData.model;
m.detection = [0.8;0.2];
p = struct('r',[0.8;0.4],'spatial',[0.75,0.25;0.25,0.75]);
slots = [1-p.r.';p.spatial.*p.r.'];
[~,pmf,mass] = ch16_exact_two(slots(:,1)*slots(:,2).',[0;0],m);
cb = ch16_member_step(p,[],[],m);
original = ch16_member_step(p,[],[],m,"MeMBer");
verifyEqual(tc,cb.pmf,pmf,'AbsTol',1e-14);
verifyEqual(tc,cb.mass,mass,'AbsTol',1e-14);
verifyEqual(tc,original,cb);
end

function testExactRepeatedBinWithAndWithoutClutter(tc)
m = tc.TestData.model;
m.detection(:) = 1;
m.response = [1,1;0,0];
m.clutter = [0.25;0];
% Two distinct candidates may share the same cell and report bin.
slot = [0.5;0.5;0];
[~,pmf,mass] = ch16_exact_two(slot*slot.',[2;0],m);
% Relative weights of (0,1,2) present are 1/4*(1/4)^2/2, 1/2*1/4, 1/4.
verifyEqual(tc,pmf,[1;16;32]/49,'AbsTol',1e-14);
verifyEqual(tc,mass,[80/49;0],'AbsTol',1e-14);
m.clutter(:) = 0;
[~,pmf,~] = ch16_exact_two(slot*slot.',[2;0],m);
verifyEqual(tc,pmf,[0;0;1],'AbsTol',1e-14);
end

function testCertainRiderAndClutterFreeSupport(tc)
p = tc.TestData.prior;
m = tc.TestData.model;
m.clutter(:) = 0;
verifyError(tc,@() ch16_member_step(p,[],[2;0],m),'ch16:ImpossibleScan');
p.r = 1;
m.detection(:) = 1;
verifyError(tc,@() ch16_member_step(p,[],[0;0],m),'ch16:ImpossibleScan');
verifyError(tc,@() ch16_member_step(p,[],[1;0],m),'ch16:SingularUpdate');
verifyError(tc,@() ch16_exact_two([1,0,0;0,0,0;0,0,0],[1;0],m),'ch16:ImpossibleScan');
end

function testZeroExistenceAndPerfectDetection(tc)
p = tc.TestData.prior;
m = tc.TestData.model;
p.r = 0;
post = ch16_member_step(p,[],[1;0],m);
verifyEqual(tc,post.pmf,1);
verifySize(tc,post.spatial,[2,0]);
verifyEqual(tc,post.mass,[0;0]);
empty = struct('r',[],'spatial',zeros(2,0));
verifyEqual(tc,ch16_member_step(empty,[],[1;0],m),post);
p.r = 0.5;
m.clutter(:) = 0;
m.detection(:) = 1;
post = ch16_member_step(p,[],[1;0],m);
verifyEqual(tc,post.r,1);
verifyEqual(tc,post.spatial,[0.75;0.25],'AbsTol',1e-14);
end

function testNormalisedOddsLimit(tc)
m = tc.TestData.model;
p = struct('r',[1;0.4],'spatial',eye(2));
post = ch16_member_step(p,[],[1;0],m);
verifyEqual(tc,post.spatial(:,end),[1;0]);
p.r = [1;1;0.4];
p.spatial = [eye(2),[0.5;0.5]];
verifyError(tc,@() ch16_member_step(p,[],[1;0],m),'ch16:UndefinedOdds');
end

function testPairedTrialsAreReproducibleAndLeaveGlobalStreamAlone(tc)
before = rng;
a = ch16_member("",3);
b = ch16_member("",3);
verifyEqual(tc,rng,before);
verifyEqual(tc,a.rides,b.rides);
verifyEqual(tc,a.sweep.count(:,3),a.sweep.count(:,1),'AbsTol',3e-14);
verifyGreaterThan(tc,max(a.sweep.two(:,3)),0.1);
verifyEqual(tc,a.rides.summary.meanAboveTwo(1),0);
verifySize(tc,a.rides.count,[10,3,3]);
end
