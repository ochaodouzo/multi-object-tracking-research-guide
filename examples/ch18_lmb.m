function [lab, figures] = ch18_lmb(outputDir, scans)
%CH18_LMB Study what the LMB projection preserves and loses.
%   LAB = ch18_lmb() runs a hand example, a sensor-coverage sweep, and
%   every observation sequence of length four on a two-label route. The
%   exhaustive study has 6^scans final sequences. Use ch18_lmb("",2) for
%   a short run. Request a second output to plot, or a directory to export.
%   Uses base MATLAB. The experiments are deterministic.

arguments
    outputDir (1,1) string = ""
    scans (1,1) double {mustBeReal, mustBeFinite, mustBeInteger, mustBePositive} = 4
end
model = struct('birthScan',[1;1],'birthExistence',[3/5;1/2], ...
    'birthSpatial',eye(2),'survival',[1;1],'transition',eye(2), ...
    'detection',[1;1],'response',[1,1],'clutter',0);
[projected,info] = ch18_lmb_step([],1,model);
slots = [1-model.birthExistence.';model.birthSpatial.*model.birthExistence.'];
[exact,pmf] = ch16_exact_two(slots(:,1)*slots(:,2).',1,model);
lab.hand = struct('model',model,'projected',projected,'exactJoint',exact, ...
    'exactCount',pmf,'projectedJoint',productJoint(projected),'info',info);

sweep.detection = (0:0.05:1).';
sweep.exactR = zeros(numel(sweep.detection),2);
sweep.lmbR = zeros(size(sweep.exactR));
sweep.emptyProbability = zeros(size(sweep.detection));
for j = 1:numel(sweep.detection)
    model.detection = [sweep.detection(j);0];
    [joint,~,~,logProbability] = ch16_exact_two(exact,0,model);
    state = ch18_lmb_step(projected,[],model);
    sweep.exactR(j,:) = [sum(joint(2:end,:),'all'),sum(joint(:,2:end),'all')];
    sweep.lmbR(j,:) = state.r.';
    sweep.emptyProbability(j) = exp(logProbability);
end
lab.sweep = sweep;
lab.study = allSequences(scans);
if nargout~=1 || strlength(outputDir)>0
    figures = ch18_lmb_figures(lab,outputDir);
end
end

function study = allSequences(scans)
% Paths are weighted by their true probability from an independent dense
% Bayes filter. Depth-first traversal stores only the current path.
model = struct('birthScan',[1;1],'birthExistence',[0.72;0.55], ...
    'birthSpatial',[0.80,0.25;0.20,0.75],'survival',[0.96;0.92], ...
    'transition',[0.82,0.19;0.18,0.81],'detection',[0.93;0.68], ...
    'response',[0.78,0.26;0.22,0.74],'clutter',[0;0]);
slots = [1-model.birthExistence.';model.birthSpatial.*model.birthExistence.'];
firstPrior = slots(:,1)*slots(:,2).';
% One column per possible pair of bin counts, including the empty scan.
patterns = [0,1,0,2,1,0;0,0,1,0,1,2];
probabilityByScan = zeros(scans,1);
sequencesByScan = zeros(scans,1);
distances = zeros(scans,4,2);
visit(1,firstPrior,[],1);
method = ["Project exact at this scan";"Recursive LMB"];
last = reshape(distances(end,:,:),4,2).';
study.summary = table(method,last(:,1),last(:,2),last(:,3),last(:,4), ...
    'VariableNames',{'method','meanLabelTV','meanCountTV','meanJointTV','meanCountGap'});
study.metricsByScan = distances;
study.totalProbability = probabilityByScan;
study.sequencesByScan = sequencesByScan;
study.model = model;

    function visit(k,parentJoint,parentLmb,pathProbability)
        sensor = model;
        if k==1
            % The prior already contains the newborns at their birth cells.
            sensor.survival = ones(2,1);
            sensor.transition = eye(2);
        end
        for b = 1:size(patterns,2)
            counts = patterns(:,b);
            [reference,referencePmf,~,logEvidence] = ch16_exact_two(parentJoint,counts,sensor);
            probability = pathProbability*exp(logEvidence);
            reports = repelem((1:2).',counts);
            state = ch18_lmb_step(parentLmb,reports,model);
            projectedJoint = sum(reference,2)*sum(reference,1);
            directErrors = differences(projectedJoint,reference,referencePmf);
            recursiveErrors = differences(productJoint(state),reference,referencePmf);
            distances(k,:,1) = distances(k,:,1)+probability*directErrors;
            distances(k,:,2) = distances(k,:,2)+probability*recursiveErrors;
            probabilityByScan(k) = probabilityByScan(k)+probability;
            sequencesByScan(k) = sequencesByScan(k)+1;
            if k<scans
                visit(k+1,reference,state,probability);
            end
        end
    end
end

function joint = productJoint(state)
slots = [1-state.r.';state.spatial.*state.r.'];
joint = slots(:,1)*slots(:,2).';
end

function errors = differences(joint,reference,referencePmf)
change = joint-reference;
% Each slot law includes absence. Average the two total variations.
labelTV = (sum(abs(sum(change,1)))+sum(abs(sum(change,2))))/4;
pmf = [joint(1,1);sum(joint(2:end,1))+sum(joint(1,2:end));sum(joint(2:end,2:end),'all')];
countTV = sum(abs(pmf-referencePmf))/2;
jointTV = sum(abs(change),'all')/2;
meanGap = abs((0:2)*(pmf-referencePmf));
errors = [labelTV,countTV,jointTV,meanGap];
end
