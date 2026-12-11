function [lab, figures] = ch17_glmb(outputDir, trials)
%CH17_GLMB Study label dependence, past assignments and global truncation.
%   LAB = ch17_glmb() returns a two-scan hand calculation, a motion sweep
%   and 120 independent four-scan trials. Use ch17_glmb("",3) for a quick run.
%   Request a second output to plot, or give a directory to export figures.
%   Uses base MATLAB and a private random stream.

arguments
    outputDir (1,1) string = ""
    trials (1,1) double {mustBeReal, mustBeFinite, mustBePositive, mustBeInteger} = 120
end
model = struct('birthScan',[1;1],'birthExistence',[1;1], ...
    'birthSpatial',[0.6,0.4;0.4,0.6],'detection',[1;1],'survival',[1;1], ...
    'response',eye(2),'clutter',[0;0]);
model.transition = cat(3,[1/4,3/4;3/4,1/4],[1,1/2;0,1/2]);
[first,info1] = ch17_glmb_step([],[1;2],model);
[second,info2] = ch17_glmb_step(first,[1;1],model);
one = ch17_glmb_step([],[1;2],model,1);
joint = ch17_label_pair(first);
lab.hand = struct('model',model,'first',first,'second',second,'firstInfo',info1, ...
    'secondInfo',info2,'joint',joint,'independent',sum(joint,2)*sum(joint,1), ...
    'historyMass',[firstReport(first),firstReport(second)]);
sweep.strength = (0:0.05:1).';
sweep.likelihood = zeros(numel(sweep.strength),2);
sweep.probability = zeros(numel(sweep.strength),2);
for k = 1:numel(sweep.strength)
    a = sweep.strength(k);
    changed = model;
    changed.transition = (1-a)*0.5 + a*model.transition;
    leftA = changed.transition(1,:,1);
    leftB = changed.transition(1,:,2);
    sweep.likelihood(k,:) = [leftA(1)*leftB(2),leftA(2)*leftB(1)];
    full = ch17_glmb_step(first,[1;1],changed);
    capped = ch17_glmb_step(one,[1;1],changed,1);
    fullMass = firstReport(full);
    cappedMass = firstReport(capped);
    sweep.probability(k,:) = [fullMass(2),cappedMass(2)];
end
lab.sweep = sweep;
lab.study = pairedStudy(trials);
if nargout ~= 1 || strlength(outputDir)>0
    figures = ch17_glmb_figures(lab,outputDir);
end
end

function probability = firstReport(hypotheses)
% Sum descendants by the report assigned to A at scan 1.
probability = zeros(2,1);
for h = 1:numel(hypotheses)
    j = hypotheses(h).history(1,1);
    probability(j) = probability(j) + hypotheses(h).weight;
end
end

function study = pairedStudy(trials)
scans = 4;
model = struct('birthScan',[1;2],'birthExistence',[0.88;0.72], ...
    'birthSpatial',[0.78,0.24;0.22,0.76],'detection',[0.87;0.74], ...
    'survival',[0.96;0.91],'response',[0.88,0.15;0.12,0.85],'clutter',[0.11;0.08]);
model.transition = cat(3,[0.76,0.24;0.24,0.76],[0.44,0.70;0.56,0.30]);
caps = [Inf,5,1];
seed = 2013;
stream = RandStream('mt19937ar','Seed',seed);
tv = zeros(scans,trials,numel(caps));
countTV = zeros(size(tv));
brier = zeros(size(tv));
kept = zeros(size(tv));
expanded = zeros(size(tv));
for t = 1:trials
    [truth, reports] = drawRide(stream,model,scans);
    states = cell(size(caps));
    exact = zeros(3);
    exact(1,1) = 1;
    for k = 1:scans
        counts = reports(:,k);
        points = repelem((1:2).',counts);
        [exact,cardinality] = referenceScan(exact,model,k,counts);
        outcome = sub2ind([3,3],truth(1,k)+1,truth(2,k)+1);
        for j = 1:numel(caps)
            [states{j},info] = ch17_glmb_step(states{j},points,model,caps(j));
            estimated = ch17_label_pair(states{j});
            tv(k,t,j) = sum(abs(estimated-exact),'all')/2;
            countTV(k,t,j) = sum(abs(info.countPmf-cardinality))/2;
            brier(k,t,j) = 1-2*estimated(outcome)+sum(estimated.^2,'all');
            kept(k,t,j) = info.kept;
            expanded(k,t,j) = info.expanded;
        end
    end
end
method = ["All histories";"Top 5";"Top 1"];
meanKept = reshape(mean(kept,[1,2]),[],1);
meanCountTV = reshape(mean(countTV,[1,2]),[],1);
meanJointTV = reshape(mean(tv,[1,2]),[],1);
jointBrier = reshape(mean(brier,[1,2]),[],1);
study.summary = table(method,meanKept,meanCountTV,meanJointTV,jointBrier);
study.jointTVByScan = reshape(mean(tv,2),scans,[]);
study.keptByScan = reshape(mean(kept,2),scans,[]);
study.expandedByScan = reshape(mean(expanded,2),scans,[]);
study.maxFullTV = max(tv(:,:,1),[],'all');
study.model = model;
study.trials = trials;
study.seed = seed;
end

function [joint,pmf] = referenceScan(previous,model,scan,counts)
% Independently propagate both label slots in a dense table. Reuse the
% Chapter 16 count likelihood with an identity prediction for this update.
motion = zeros(3,3,2);
for i = 1:2
    motion(:,:,i) = [1,1-model.survival.'; zeros(2,1),model.transition(:,:,i).*model.survival.'];
    if model.birthScan(i)==scan
        r = model.birthExistence(i);
        motion(:,1,i) = [1-r;r*model.birthSpatial(:,i)];
    end
end
predicted = motion(:,:,1)*previous*motion(:,:,2).';
sensor = model;
sensor.survival = ones(2,1);
sensor.transition = eye(2);
[joint,pmf] = ch16_exact_two(predicted,counts,sensor);
end

function [truth, reports] = drawRide(stream,model,scans)
% Generate the hidden labeled states. The filters receive only report counts.
state = zeros(2,1);
truth = zeros(2,scans);
reports = zeros(2,scans);
for k = 1:scans
    for i = 1:2
        if k == model.birthScan(i)
            if rand(stream)<model.birthExistence(i)
                state(i) = 1 + (rand(stream)>=model.birthSpatial(1,i));
            end
        elseif state(i)>0
            old = state(i);
            if rand(stream)<model.survival(old)
                state(i) = 1 + (rand(stream)>=model.transition(1,old,i));
            else
                state(i) = 0;
            end
        end
        if state(i)>0 && rand(stream)<model.detection(state(i))
            b = 1 + (rand(stream)>=model.response(1,state(i)));
            reports(b,k) = reports(b,k)+1;
        end
    end
    truth(:,k) = state;
    for b = 1:2
        arrival = -log(rand(stream));
        while arrival<=model.clutter(b)
            reports(b,k) = reports(b,k)+1;
            arrival = arrival-log(rand(stream));
        end
    end
end
end
