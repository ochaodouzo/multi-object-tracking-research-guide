function [post, info, usedByOld] = pmbmUpdate(predicted, parents, model, reportBins)
%PMBMUPDATE Update a predicted PPP and positive-weight Bernoulli mixtures.
%   Rows may index current cells or entire paths. Only the detection
%   probabilities, report-bin responses and clutter enter this update.
post.undetected = (1-model.detection).*predicted;
detectedMass = model.detection.*predicted;
firstRate = model.response*detectedMass;
unusedRate = firstRate + model.clutter;
newMass = divideColumns(detectedMass.*model.response(reportBins,:).',unusedRate(reportBins).');
newExistence = sum(newMass,1);
oldUse = cell(numel(parents),1);
children = cell(size(oldUse));
logWeights = cell(size(oldUse));
for h = 1:numel(parents)
    parent = parents(h);
    [children{h},logWeights{h},oldUse{h}] = extendParent(parent.mass, ...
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
