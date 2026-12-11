function [post, info, usedByOld] = ch19_pmbm_step(prior, model, reportBins)
%CH19_PMBM_STEP Exact point-target PMBM scan on a finite grid of road cells.
%   prior.undetected is a column of Poisson means. Each element of
%   prior.hypotheses has a normalized weight and a mass matrix. A column
%   of mass is r*p(x) for one track under that global hypothesis.
%   transition and response are column-stochastic. survival and detection
%   are cell probabilities, birth and clutter are Poisson means per cell
%   and report bin. reportBins lists individual reports, including repeats.
%   info.sourceProbability has one column per report. Its rows give the
%   probabilities of an old track, a first detection, and clutter.
%   usedByOld(h,j) is true when child h assigns report j to an old track.
%   Its unused reports supply new mass columns in report-index order.
%
%   Garcia-Fernandez et al., IEEE TAES, 2018, Sec. III-B to III-D.
%   https://doi.org/10.1109/TAES.2018.2805153

arguments
    prior (1,1) struct
    model (1,1) struct
    reportBins (:,1) double {mustBeInteger, mustBePositive}
end
checkInputs(prior,model,reportBins);
predicted = model.birth + model.transition*(model.survival.*prior.undetected);
post.undetected = (1-model.detection).*predicted;
detectedMass = model.detection.*predicted;
firstRate = model.response*detectedMass;
unusedRate = firstRate + model.clutter;
newMass = divideColumns(detectedMass.*model.response(reportBins,:).',unusedRate(reportBins).');
newExistence = sum(newMass,1);
parents = prior.hypotheses([prior.hypotheses.weight]>0);
oldUse = cell(numel(parents),1);
children = cell(size(oldUse));
logWeights = cell(size(oldUse));
for h = 1:numel(parents)
    parent = parents(h);
    predictedMass = model.transition*(model.survival.*parent.mass);
    [children{h},logWeights{h},oldUse{h}] = extendParent(predictedMass, ...
        model,reportBins,newMass,unusedRate(reportBins));
    logWeights{h} = log(parent.weight) + logWeights{h};
end
logWeights = vertcat(logWeights{:});
if isempty(logWeights) || ~isfinite(max(logWeights))
    error('ch19:ImpossibleScan','Every explanation of this scan has zero probability.');
end
largest = max(logWeights);
relative = exp(logWeights-largest);
weights = relative/sum(relative);
hypotheses = vertcat(children{:});
for h = 1:numel(hypotheses)
    hypotheses(h).weight = weights(h);
end
post.hypotheses = hypotheses;
usedByOld = vertcat(oldUse{:});
oldProb = weights.'*usedByOld;
freeProb = weights.'*(~usedByOld);
info.sourceProbability = [oldProb; freeProb.*newExistence; freeProb.*(1-newExistence)];
info.predictedUndetected = predicted;
info.firstRate = firstRate;
info.newExistenceGivenUnused = newExistence;
% An unused report is an impossible condition if both source rates vanish.
info.newExistenceGivenUnused(unusedRate(reportBins)==0) = NaN;
multiplicity = accumarray(reportBins,ones(size(reportBins)),[numel(unusedRate),1]);
info.logLikelihood = largest + log(sum(relative)) - sum(unusedRate) - sum(gammaln(multiplicity+1));
end

function [children, scores, used] = extendParent(predicted,model,bins,newMass,unusedRate)
reports = numel(bins);
tracks = size(predicted,2);
weights = zeros(reports+1,tracks);
updated = cell(reports+1,1);
missed = (1-model.detection).*predicted;
weights(1,:) = max(0,1-sum(predicted,1)) + sum(missed,1);
updated{1} = divideColumns(missed,weights(1,:));
for j = 1:reports
    hit = (model.detection.*model.response(bins(j),:).').*predicted;
    weights(j+1,:) = sum(hit,1);
    updated{j+1} = divideColumns(hit,weights(j+1,:));
end
[maps,scores] = exclusiveChoices(weights);
used = false(numel(scores),reports);
for j = 1:reports
    used(:,j) = any(maps==j,2);
    free = ~used(:,j);
    scores(free) = scores(free) + log(unusedRate(j));
end
feasible = isfinite(scores);
maps = maps(feasible,:);
scores = scores(feasible);
used = used(feasible,:);
children = repmat(struct('weight',0,'mass',[]),numel(scores),1);
for h = 1:numel(scores)
    mass = zeros(size(predicted));
    for i = 1:tracks
        mass(:,i) = updated{1+maps(h,i)}(:,i);
    end
    children(h).mass = [mass, newMass(:,~used(h,:))];
end
end

function [maps,scores] = exclusiveChoices(weights)
% Zero denotes no assigned report. A positive report index can occur once.
maps = zeros(1,0);
scores = 0;
for i = 1:size(weights,2)
    choices = find(weights(:,i)>0);
    branches = cell(numel(choices),1);
    terms = cell(size(branches));
    for k = 1:numel(choices)
        j = choices(k)-1;
        keep = (j==0) | ~any(maps==j,2);
        branches{k} = [maps(keep,:), repmat(j,nnz(keep),1)];
        terms{k} = scores(keep) + log(weights(j+1,i));
    end
    maps = vertcat(branches{:});
    scores = vertcat(terms{:});
    if isempty(scores)
        return
    end
end
end

function mass = divideColumns(mass,scale)
% A zero-weight option will never be selected. Leave its zero mass alone.
scale(scale==0) = 1;
mass = mass./scale;
end

function checkInputs(prior,model,bins)
cells = numel(prior.undetected);
nBins = numel(model.clutter);
validateattributes(prior.undetected,{'double'},{'size',[cells,1],'nonempty','real','finite','nonnegative'});
for name = ["survival","detection"]
    validateattributes(model.(name),{'double'},{'size',[cells,1],'real','finite','>=',0,'<=',1});
end
validateattributes(model.birth,{'double'},{'size',[cells,1],'real','finite','nonnegative'});
validateattributes(model.clutter,{'double'},{'size',[nBins,1],'nonempty','real','finite','nonnegative'});
validateattributes(model.response,{'double'},{'size',[nBins,cells],'real','finite','nonnegative'});
validateattributes(model.transition,{'double'},{'size',[cells,cells],'real','finite','nonnegative'});
tol = 1e-12;
if any(abs(sum(model.response,1)-1)>tol) || any(abs(sum(model.transition,1)-1)>tol) || any(bins>nBins)
    error('ch19:InvalidModel','Check column probabilities and report-bin indices.');
end
parents = prior.hypotheses;
for h = 1:numel(parents)
    validateattributes(parents(h).weight,{'double'},{'scalar','real','finite','nonnegative'});
    validateattributes(parents(h).mass,{'double'},{'2d','real','finite','nonnegative','nrows',cells});
    if any(sum(parents(h).mass,1)>1+tol)
        error('ch19:InvalidPrior','Track existence probabilities must be at most one.');
    end
end
if isempty(parents) || abs(sum([parents.weight])-1)>tol
    error('ch19:InvalidPrior','Global hypothesis weights must sum to one.');
end
end
