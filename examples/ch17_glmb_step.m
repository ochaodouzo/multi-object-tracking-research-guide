function [post, info] = ch17_glmb_step(previous, reportBins, model, maxHypotheses)
%CH17_GLMB_STEP Enumerate a finite-cell delta-GLMB prediction and update.
%   POST = ch17_glmb_step([],BINS,MODEL) starts at scan one. Pass POST
%   back at the next scan. BINS lists one bin index per individual report.
%   Each label has one birth opportunity, MODEL.birthScan, with probability
%   birthExistence and conditional cell probabilities in birthSpatial.
%   transition(:,:,i) moves label i given survival. A common matrix is
%   also supported. survival and detection are cell probabilities, response
%   holds bin probabilities by state cell, and clutter holds Poisson means.
%   Each history column records -1 for absent, 0 for missed, or a positive
%   report index. A present label has a normalized spatial column.
%   The default keeps all hypotheses. A finite cap keeps the globally
%   heaviest children after scoring the scan. Intended for small examples.
%   See B.-N. Vo, B.-T. Vo and D. Phung (2014), Propositions 3 and 4.

arguments
    previous
    reportBins (:,1) double {mustBeReal, mustBeFinite, mustBeInteger, mustBePositive}
    model (1,1) struct
    maxHypotheses (1,1) double {mustBeReal, mustBePositive} = Inf
end
if maxHypotheses ~= fix(maxHypotheses)
    error('ch17:InvalidCap','Use a positive integer cap or Inf.');
end
[cells, labels] = checkLabeledCellModel(model);
empty = struct('weight',1,'spatial',zeros(cells,labels),'history',zeros(labels,0));
if isequal(previous,[])
    previous = empty;
end
[scan, couldSurvive] = checkParents(previous,cells,model.birthScan);
birth = model.birthScan == scan;
possible = couldSurvive | (birth & model.birthExistence > 0);
events = labeledScanEvents(reportBins,model,possible);
scores = cell(numel(previous),1);
parentIndex = cell(size(scores));
mapIndex = cell(size(scores));
shapes = cell(size(scores));
for h = 1:numel(previous)
    priorMass = previous(h).spatial;
    absent = double(~any(priorMass,1)).';
    [value,shapes{h}] = labeledEventScores(priorMass,absent,model,birth,events,previous(h).weight);
    feasible = isfinite(value);
    scores{h} = value(feasible);
    mapIndex{h} = find(feasible);
    parentIndex{h} = repmat(h,nnz(feasible),1);
end
scores = vertcat(scores{:});
if isempty(scores)
    error('ch17:ImpossibleScan','No retained hypothesis can explain the reports.');
end
parentIndex = vertcat(parentIndex{:});
mapIndex = vertcat(mapIndex{:});
[ordered,order] = sort(scores,'descend');
scaled = exp(ordered-ordered(1));
total = sum(scaled);
kept = min(maxHypotheses,nnz(scaled));
weights = scaled(1:kept) / sum(scaled(1:kept));
post = repmat(empty,kept,1);
for j = 1:kept
    h = parentIndex(order(j));
    event = mapIndex(order(j));
    post(j).weight = weights(j);
    post(j).spatial = shapes{h}(:,events.indices(event,:));
    post(j).history = [previous(h).history, events.maps(event,:).'];
end
if nargout > 1
    info.scan = scan;
    info.expanded = numel(scores);
    info.kept = kept;
    info.discardedMass = sum(scaled(kept+1:end)) / total;
    info.logEvidence = ordered(1) + log(total) + events.logBinFactor;
    info.mass = zeros(cells,labels);
    info.countPmf = zeros(labels+1,1);
    for j = 1:kept
        n = nnz(post(j).history(:,end) >= 0);
        info.countPmf(n+1) = info.countPmf(n+1) + weights(j);
        info.mass = info.mass + weights(j)*post(j).spatial;
    end
    info.existence = sum(info.mass,1).';
end
end

function [scan,possible] = checkParents(parents,cells,birthScan)
validateattributes(parents,{'struct'},{'vector','nonempty'});
labels = numel(birthScan);
scan = size(parents(1).history,2)+1;
possible = false(labels,1);
for h = 1:numel(parents)
    p = parents(h);
    validateattributes(p.weight,{'double'},{'scalar','real','finite','nonnegative'});
    validateattributes(p.spatial,{'double'},{'size',[cells,labels],'real','finite','nonnegative'});
    validateattributes(p.history,{'double'},{'size',[labels,scan-1],'real','finite','integer','>=',-1});
    active = any(p.spatial>0,1).';
    sums = sum(p.spatial,1).';
    if any(abs(sums(active)-1)>1e-12) || (scan>1 && any((p.history(:,end)>=0)~=active))
        error('ch17:InvalidParent','Parent state columns must agree with their active labels.');
    end
    if scan==1
        if any(active)
            error('ch17:InvalidBirthHistory','The population before the first birth scan must be empty.');
        end
    else
        alive = p.history>=0;
        entered = alive & ~[false(labels,1),alive(:,1:end-1)];
        if any(entered & (birthScan~=(1:scan-1)),'all')
            error('ch17:InvalidBirthHistory','A label can enter only at its registered birth scan.');
        end
    end
    possible = possible | active;
end
if abs(sum([parents.weight])-1)>1e-10
    error('ch17:InvalidWeights','Parent weights must sum to one.');
end
end
