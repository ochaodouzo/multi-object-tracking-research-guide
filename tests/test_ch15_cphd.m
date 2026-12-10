function tests = test_ch15_cphd
%TEST_CH15_CPHD Verify count and intensity against a finite Bayes reference.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename('fullpath')));
tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples')));
end

function testHandFromPredictionToMass(tc)
h = ch15_cphd_hand();
verifyEqual(tc, h.info.predicted.pmf, [1;2;1]/4, 'AbsTol', 1e-14);
verifyEqual(tc, h.info.predicted.mass, [0.5;0.5], 'AbsTol', 1e-14);
verifyEqual(tc, exp(h.info.logCountLikelihood), [4;6;5]/16, 'AbsTol', 1e-14);
verifyEqual(tc, h.post.pmf, [4;12;5]/21, 'AbsTol', 1e-14);
verifyEqual(tc, h.info.missedMass, [5;5]/21, 'AbsTol', 1e-14);
verifyEqual(tc, h.info.fromReports, [9,0;3,0]/21, 'AbsTol', 1e-14);
verifyEqual(tc, h.post.mass, [14;8]/21, 'AbsTol', 1e-14);
verifyEqual(tc, sum(h.post.mass), (0:2)*h.post.pmf, 'AbsTol', 1e-14);
end

function testIndependentEnumerationOfOccupiedCellsAndReports(tc)
h = ch15_cphd_hand();
c = h.model;
c.transition = [0.8,0.3;0.2,0.7];
c.survival = [0.25;0.75];
c.detection = [0.85;0.60];
c.response = [0.8,0.35;0.2,0.65];
c.clutter = [0.14;0.20];
prior = struct('mass',[0.8;1.2],'pmf',[0;0;1]);
birth = struct('spatial',[0.25;0.75],'pmf',[0.7;0.3]);
y = [2;1];
[post,info] = ch15_cphd_step(prior,birth,y,c);
% Each of two IID riders survives with probability 0.4*0.25+0.6*0.75.
rho = conv([0.45^2;2*0.45*0.55;0.55^2], [0.7;0.3]);
mass = c.transition*[0.2;0.9] + 0.3*birth.spatial;
verifyEqual(tc,info.predicted.pmf,rho,'AbsTol',1e-13);
verifyEqual(tc,info.predicted.mass,mass,'AbsTol',1e-13);
[expected, density, evidence] = enumerateCells(rho,mass/sum(mass),c,y);
verifyEqual(tc,post.pmf,expected,'AbsTol',2e-13);
verifyEqual(tc,post.mass,density,'AbsTol',2e-13);
verifyEqual(tc,exp(info.logScanProbability),evidence,'AbsTol',2e-13);
end

function [post, mass, evidence] = enumerateCells(rho, shape, c, y)
% Sum over all (left,right) population counts. For each configuration,
% convolve each individual rider's categorical outcome with the clutter.
clutter = 1;
for b = 1:2
    n = 0:y(b);
    p = exp(-c.clutter(b)) * c.clutter(b).^n ./ factorial(n);
    if b == 1
        clutter = p.';
    else
        clutter = clutter * p;
    end
end
post = zeros(size(rho));
mass = zeros(2,1);
for n = 0:numel(rho)-1
    for left = 0:n
        occupancy = [left;n-left];
        probability = rho(n+1)*nchoosek(n,left)*prod(shape.^occupancy);
        observed = clutter;
        for i = 1:2
            hit = c.detection(i)*c.response(:,i);
            kernel = [1-c.detection(i),hit(2);hit(1),0];
            for j = 1:occupancy(i)
                next = conv2(observed,kernel);
                observed = next(1:y(1)+1,1:y(2)+1);
            end
        end
        joint = probability * observed(end,end);
        post(n+1) = post(n+1) + joint;
        mass = mass + occupancy*joint;
    end
end
evidence = sum(post);
post = post/evidence;
mass = mass/evidence;
end

function testBlindPerfectRareAndImpossibleScans(tc)
c = struct('transition',1,'survival',1,'detection',0,'response',1,'clutter',0.25);
prior = struct('mass',1.1,'pmf',[0.2;0.5;0.3]);
blind = ch15_cphd_step(prior,[],3,c);
verifyEqual(tc,blind.pmf,prior.pmf,'AbsTol',1e-13);
verifyEqual(tc,blind.mass,prior.mass,'AbsTol',1e-13);
c.detection = 1;
c.clutter = 0;
perfect = ch15_cphd_step(prior,[],2,c);
verifyEqual(tc,perfect.pmf,[0;0;1],'AbsTol',1e-13);
verifyEqual(tc,perfect.mass,2,'AbsTol',1e-13);
verifyError(tc,@() ch15_cphd_step(prior,[],3,c),'ch15:ImpossibleScan');
empty = struct('mass',0,'pmf',1);
verifyEqual(tc,ch15_cphd_step(empty,[],[],c),empty);
verifyError(tc,@() ch15_cphd_step(empty,[],1,c),'ch15:ImpossibleScan');
c.clutter = 1e-12;
c.detection = 0.6;
fixed = struct('mass',1,'pmf',[0;1]);
[rare,info] = ch15_cphd_step(fixed,[],80,c);
verifyLessThan(tc,info.logScanProbability,log(realmin));
verifyEqual(tc,rare.pmf,fixed.pmf,'AbsTol',1e-13);
verifyEqual(tc,rare.mass,1,'AbsTol',2e-11);
c.survival = 0;
gone = ch15_cphd_step(prior,[],[],c);
verifyEqual(tc,gone.mass,0);
verifyEqual(tc,gone.pmf,[1;0;0]);
bad = struct('mass',1,'pmf',1);
verifyError(tc,@() ch15_cphd_step(bad,[],[],c),'ch15:InconsistentState');
% Cells that nobody occupies cannot change certain survival of the riders.
c = struct('transition',eye(3),'survival',[1;1;0.2],'detection',zeros(3,1),...
    'response',eye(3),'clutter',zeros(3,1));
pair = struct('mass',[0.7;1.3;0],'pmf',[0;0;1]);
[unchanged,info] = ch15_cphd_step(pair,[],[],c);
verifyEqual(tc,info.predicted.pmf,pair.pmf);
verifyEqual(tc,unchanged.mass,pair.mass,'AbsTol',1e-14);
end

function testPermutationRectangularSensorAndZeroClutter(tc)
h = ch15_cphd_hand();
c = h.model;
c.response = [0.7,0.2;0.2,0.5;0.1,0.3];
c.clutter = [0;0.1;0.2];
c.survival = [0.8;0.9];
c.detection = [1;0.7];
y = [1;0;1];
post = ch15_cphd_step(h.previous,h.birth,y,c);
order = [3,1,2];
c.response = c.response(order,[2,1]);
c.clutter = c.clutter(order);
c.transition = c.transition([2,1],[2,1]);
c.survival = flip(c.survival);
c.detection = flip(c.detection);
g = h.previous;
g.mass = flip(g.mass);
b = h.birth;
b.spatial = flip(b.spatial);
other = ch15_cphd_step(g,b,y(order),c);
verifyEqual(tc,post.pmf,other.pmf,'AbsTol',1e-13);
verifyEqual(tc,post.mass,flip(other.mass),'AbsTol',1e-13);
end

function testPoissonPredictionRecoversOnePhdUpdate(tc)
h = ch15_cphd_hand();
c = h.model;
c.survival(:) = 1;
c.detection = [0.75;0.9];
n = (0:25).';
% The omitted tail of Poisson(1.2) is below 4e-25.
rho = exp(-1.2)*1.2.^n./factorial(n);
rho = rho/sum(rho);
mass = (n.'*rho)*[0.65;0.35];
post = ch15_cphd_step(struct('pmf',rho,'mass',mass),[],[2;1],c);
reference = ch13_phd_step(mass,[0;0],[2;1],c);
verifyEqual(tc,post.mass,reference,'AbsTol',2e-13);
verifyEqual(tc,n.'*post.pmf,sum(reference),'AbsTol',2e-13);
end

function testEmptyScanCountLawsAndDependence(tc)
c = struct('transition',1,'survival',1,'detection',0.8,'response',1,'clutter',0);
known = ch15_cphd_step(struct('pmf',[0;1],'mass',1),[],[],c);
pairs = ch15_cphd_step(struct('pmf',[0.5;0;0.5],'mass',1),[],[],c);
verifyEqual(tc,known.mass,1,'AbsTol',1e-14);
verifyEqual(tc,pairs.mass,1/13,'AbsTol',1e-14);
s = ch15_cphd("",1);
v = s.coverage;
p = v.detection;
verifyEqual(tc,v.iid,[2*(1-p)./(2-p),2./(2-p)],'AbsTol',5e-14);
verifyEqual(tc,sum(v.iid,2),2*ones(size(p)),'AbsTol',5e-14);
end

function testPairedScoresAndReproducibility(tc)
before = rng;
a = ch15_cphd("",3);
verifyEqual(tc,rng,before);
verifyEqual(tc,a,ch15_cphd("",3));
s = a.rides;
for j = 1:3
    err = s.count(:,:,j)-s.trueCount;
    verifyEqual(tc,s.summary.countRMSE(j),sqrt(mean(err.^2,'all')),'AbsTol',1e-14);
    err = s.mass(:,:,:,j)-s.truth;
    verifyEqual(tc,s.summary.cellRMSE(j),sqrt(mean(err.^2,'all')),'AbsTol',1e-14);
end
for j = 1:2
    score = zeros(size(s.trueCount));
    for k = 1:size(score,1)
        for t = 1:size(score,2)
            law = s.pmf(:,k,t,j);
            verifyEqual(tc,sum(law),1,'AbsTol',2e-13);
            verifyEqual(tc,(0:4)*law,s.count(k,t,j),'AbsTol',2e-13);
            score(k,t) = -log(law(s.trueCount(k,t)+1));
        end
    end
    verifyEqual(tc,s.summary.countLogLoss(j),mean(score,'all'),'AbsTol',1e-14);
end
verifyTrue(tc,isnan(s.summary.countLogLoss(3)));
end
