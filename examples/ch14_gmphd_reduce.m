function [out, info] = ch14_gmphd_reduce(g, threshold, mergeDistance, maxTerms)
%CH14_GMPHD_REDUCE Truncate, moment-match nearby terms and cap the mixture.
%   Vo and Ma (2006), Table II. MERGEDISTANCE is a squared Mahalanobis
%   threshold in each candidate's covariance. THRESHOLD is an absolute
%   expected count. The weights retain their units after reduction.

arguments
    g (1,1) struct
    threshold (1,1) double {mustBeReal, mustBeFinite, mustBeNonnegative} = 0.001
    mergeDistance (1,1) double {mustBeReal, mustBeNonnegative} = 4
    maxTerms (1,1) double {mustBeFinite, mustBeInteger, mustBePositive} = 40
end
g = ch14_gmphd_mixture(g.w, g.m, g.P);
active = g.w > threshold;
pruned = sum(g.w(~active));
factors = cell(1, numel(g.w));
for i = find(active)
    factors{i} = chol(g.P(:, :, i), 'lower');
end
merged = g;
groups = 0;
while any(active)
    candidates = find(active);
    [~, seed] = max(g.w(candidates));
    center = g.m(:, candidates(seed));
    distance = zeros(size(candidates));
    for j = 1:numel(candidates)
        i = candidates(j);
        delta = factors{i} \ (g.m(:, i) - center);
        distance(j) = sum(delta.^2);
    end
    group = candidates(distance <= mergeDistance);
    active(group) = false;
    groups = groups + 1;
    weight = sum(g.w(group));
    proportion = g.w(group) / weight;
    meanState = g.m(:, group) * proportion.';
    P = zeros(size(g.m, 1));
    for j = 1:numel(group)
        i = group(j);
        delta = g.m(:, i) - meanState;
        P = P + proportion(j) * (g.P(:, :, i) + delta * delta.');
    end
    merged.w(groups) = weight;
    merged.m(:, groups) = meanState;
    merged.P(:, :, groups) = (P + P.') / 2;
end
[~, byWeight] = sort(merged.w(1:groups), 'descend');
keep = byWeight(1:min(groups, maxTerms));
out = ch14_gmphd_mixture(merged.w(keep), merged.m(:, keep), merged.P(:, :, keep));
if nargout > 1
    info.prunedMass = pruned;
    info.cappedMass = sum(merged.w(byWeight(numel(keep)+1:end)));
    info.mergedGroups = groups;
end
end
