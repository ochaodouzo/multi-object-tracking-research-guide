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
[cells, labels, bins] = checkModel(model);
if any(reportBins > bins)
    error('ch17:InvalidBin','A report lies outside the sensor bins.');
end
empty = struct('weight',1,'spatial',zeros(cells,labels),'history',zeros(labels,0));
if isequal(previous,[])
    previous = empty;
end
[scan, couldSurvive] = checkParents(previous,cells,model.birthScan);
birth = model.birthScan == scan;
possible = couldSurvive | (birth & model.birthExistence > 0);
maps = associationMaps(labels,numel(reportBins),possible);
% Multiply clutter intensities for unused reports. This also handles a
% clutter-free bin without dividing target likelihoods by zero.
logClutter = zeros(size(maps,1),1);
for j = 1:numel(reportBins)
    unused = ~any(maps == j,2);
    logClutter(unused) = logClutter(unused) + log(model.clutter(reportBins(j)));
end
available = isfinite(logClutter);
maps = maps(available,:);
logClutter = logClutter(available);
options = numel(reportBins) + 2;
indices = maps + 2 + (0:labels-1)*options;
psi = [1-model.detection, model.detection .* model.response(reportBins,:).'];
scores = cell(numel(previous),1);
parentIndex = cell(size(scores));
mapIndex = cell(size(scores));
shapes = cell(size(scores));
for h = 1:numel(previous)
    [local,shapes{h}] = labelOptions(previous(h).spatial,model,birth,psi);
    value = log(previous(h).weight) + logClutter + sum(reshape(log(local(indices)),size(maps)),2);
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
    post(j).spatial = shapes{h}(:,indices(event,:));
    post(j).history = [previous(h).history, maps(event,:).'];
end
if nargout > 1
    info.scan = scan;
    info.expanded = numel(scores);
    info.kept = kept;
    info.discardedMass = sum(scaled(kept+1:end)) / total;
    multiplicity = accumarray(reportBins,ones(size(reportBins)),[bins,1]);
    info.logEvidence = ordered(1) + log(total) - sum(model.clutter) - sum(gammaln(multiplicity+1));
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

function [probability, spatial] = labelOptions(old,model,birth,psi)
[cells,labels] = size(old);
options = size(psi,2) + 1;
probability = zeros(options,labels);
spatial = zeros(cells,options*labels);
for i = 1:labels
    if birth(i)
        predicted = model.birthExistence(i)*model.birthSpatial(:,i);
        absent = 1-model.birthExistence(i);
    elseif any(old(:,i))
        page = min(i,size(model.transition,3));
        predicted = model.transition(:,:,page) * (model.survival .* old(:,i));
        absent = (1-model.survival).' * old(:,i);
    else
        probability(1,i) = 1;
        continue
    end
    mass = predicted .* psi;
    evidence = sum(mass,1);
    probability(:,i) = [absent; evidence.'];
    positive = evidence > 0;
    columns = (i-1)*options + 1 + find(positive);
    spatial(:,columns) = mass(:,positive) ./ reshape(evidence(positive),1,[]);
end
end

function maps = associationMaps(labels,reports,possible)
% Positive indices are exclusive. Absence and a miss can repeat freely.
maps = -ones(1,labels);
for i = find(possible).'
    blocks = cell(reports+2,1);
    for choice = -1:reports
        choices = maps;
        if choice > 0
            choices = maps(~any(maps==choice,2),:);
        end
        choices(:,i) = choice;
        blocks{choice+2} = choices;
    end
    maps = vertcat(blocks{:});
end
end

function [cells,labels,bins] = checkModel(m)
validateattributes(m.survival,{'double'},{'column','nonempty','real','>=',0,'<=',1});
validateattributes(m.clutter,{'double'},{'column','nonempty','real','finite','nonnegative'});
validateattributes(m.birthScan,{'double'},{'column','nonempty','real','finite','positive','integer'});
cells = numel(m.survival);
bins = numel(m.clutter);
labels = numel(m.birthScan);
validateattributes(m.detection,{'double'},{'size',[cells,1],'real','>=',0,'<=',1});
validateattributes(m.birthExistence,{'double'},{'size',[labels,1],'real','>=',0,'<=',1});
pages = size(m.transition,3);
if pages ~= 1 && pages ~= labels
    error('ch17:InvalidMotion','Supply one transition matrix or one per label.');
end
checkColumns(m.transition,[cells,cells,pages]);
checkColumns(m.response,[bins,cells]);
checkColumns(m.birthSpatial,[cells,labels]);
end

function checkColumns(matrix,expectedSize)
validateattributes(matrix,{'double'},{'size',expectedSize,'real','finite','nonnegative'});
if any(abs(sum(matrix,1)-1)>1e-12,'all')
    error('ch17:InvalidDistribution','Probability columns must sum to one.');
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
