function [reduced, info] = ch07_reduce(g, minWeight, maxCost)
%CH07_REDUCE Prune once and greedily merge a scalar Gaussian mixture.
%   Remove normalized weights below MINWEIGHT, then renormalize. Choose
%   the least costly pair using Runnalls (2007), Eq. (21). MAXCOST bounds
%   each accepted pair score in nats. Use Inf to merge down to one Gaussian.

arguments
    g (1, 1) struct
    minWeight (1, 1) double {mustBeReal, mustBeFinite, mustBeNonnegative}
    maxCost (1, 1) double {mustBeReal, mustBeNonnegative}
end

g = ch07_mixture(g.w, g.m, g.P);
keep = g.w >= minWeight;
if ~any(keep)
    error('ch07:PruneAll', 'The weight threshold removes every component.');
end
reduced = ch07_mixture(g.w(keep), g.m(keep), g.P(keep));
n = numel(reduced.w);
costs = zeros(1, n - 1);
count = 0;
while numel(reduced.w) > 1
    [cost, i, j, merged] = cheapestPair(reduced);
    if cost > maxCost
        break
    end
    count = count + 1;
    costs(count) = cost;
    reduced.w(i) = merged.w;
    reduced.m(i) = merged.m;
    reduced.P(i) = merged.P;
    reduced.w(j) = [];
    reduced.m(j) = [];
    reduced.P(j) = [];
end

if nargout > 1
    info.removedMass = sum(g.w(~keep));
    info.afterPruning = n;
    info.mergeCosts = costs(1:count);
end
end

function [cost, i, j, merged] = cheapestPair(g)
% Enumerate the upper triangle once per merge. Ties use the first pair.
n = numel(g.w);
[a, b] = find(triu(true(n, n), 1));
i = a.';
j = b.';
w = g.w(i) + g.w(j);
u = g.w(i) ./ w;
v = g.w(j) ./ w;
m = u .* g.m(i) + v .* g.m(j);
P = u .* g.P(i) + v .* g.P(j) + u .* v .* (g.m(i) - g.m(j)).^2;
scores = 0.5 * (g.w(i) .* log(P ./ g.P(i)) + g.w(j) .* log(P ./ g.P(j)));
% The bound is nonnegative. Roundoff can give a tiny negative for duplicates.
[cost, index] = min(max(scores, 0));
i = i(index);
j = j(index);
merged = struct('w', w(index), 'm', m(index), 'P', P(index));
end
