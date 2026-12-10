function [pairs, clutter] = twoTrackAssignments(Z, c)
%TWOTRACKASSIGNMENTS List feasible single-scan assignments and log clutter factors.
% Positive report indices must be distinct. Both cyclists can be missed.
m = size(Z, 2);
[a, b] = ndgrid(0:m, 0:m);
legal = (a == 0) | (a ~= b);
pairs = [a(legal), b(legal)];
clutter = zeros(size(pairs, 1), 1);
area = prod(c.clutterBox(:, 2) - c.clutterBox(:, 1));
inside = all(Z >= c.clutterBox(:, 1) & Z <= c.clutterBox(:, 2), 1);
logIntensity = log((c.clutterMean / area) * inside);
for j = 1:m
    unused = all(pairs ~= j, 2);
    clutter(unused) = clutter(unused) + logIntensity(j);
end
end
