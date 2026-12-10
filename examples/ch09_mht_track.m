function out = ch09_mht_track(reports, initial, initialP, c, cap, relativeFloor)
%CH09_MHT_TRACK Track two labelled points by enumerating global histories.
%   OUT = ch09_mht_track(REPORTS, INITIAL, INITIALP, C, CAP, RELATIVEFLOOR)
%   predicts once per scan. REPORTS is a column cell array of 2-by-m scans.
%   An empty scan may be [] or zeros(2,0). Each INITIAL column is the
%   [x;y;vx;vy] estimate of one identified cyclist before the first scan.
%   Both tracks start with the same covariance and independent errors.
%   C is the model from ch09_mht_config. CAP=1 gives the one-scan GNN.
%   RELATIVEFLOOR is the smallest retained weight relative to the best.
%   OUT.estimate is the best current branch at each scan. The rows of
%   parent, assignment and weight identify surviving children in rank order.
%   Assignment columns are A and B. Zero means a miss. Positive indices
%   refer to columns of the original scan. Weights sum to one per scan.

arguments
    reports (:, 1) cell
    initial (4, 2) double {mustBeReal, mustBeFinite}
    initialP (4, 4) double {mustBeReal, mustBeFinite}
    c (1, 1) struct
    cap (1, 1) double {mustBeInteger, mustBePositive, mustBeFinite}
    relativeFloor (1, 1) double {mustBeInRange(relativeFloor, 0, 1)}
end

validateattributes(c.PD, {'double'}, {'scalar', '>=', 0, '<=', 1});
validateattributes(c.clutterMean, {'double'}, {'scalar', 'finite', 'nonnegative'});
validateattributes(c.clutterBox, {'double'}, {'size', [2, 2], 'finite'});
if any(c.clutterBox(:, 1) >= c.clutterBox(:, 2))
    error('ch09:ClutterBox', 'The clutter box must have positive width and height.');
end
n = numel(reports);
out.estimate = zeros(4, 2, n);
out.expanded = zeros(n, 1);
out.retained = zeros(n, 1);
out.weight = cell(n, 1);
out.parent = cell(n, 1);
out.assignment = cell(n, 1);
means = initial;
covariances = repmat(initialP, 1, 1, 2);
logWeight = 0;
for k = 1:n
    Z = reports{k};
    if isequal(Z, [])
        Z = zeros(2, 0);
    end
    validateattributes(Z, {'double'}, {'real', 'finite', '2d', 'nrows', 2});
    % A coordinate-based order makes exact ties reproducible after shuffling.
    [rows, order] = sortrows(Z.');
    Z = rows.';
    [pairs, clutter] = scanAssignments(Z, c);
    nParents = numel(logWeight);
    scores = zeros(size(pairs, 1), nParents);
    options = cell(2, nParents);
    for p = 1:nParents
        factors = cell(1, 2);
        for t = 1:2
            [options{t, p}, factors{t}] = trackOptions( ...
                means(:, t, p), covariances(:, :, t, p), Z, c);
        end
        scores(:, p) = logWeight(p) + clutter ...
            + factors{1}(1 + pairs(:, 1)) + factors{2}(1 + pairs(:, 2));
    end

    [ranked, index] = sort(scores(:), 'descend');
    if ~isfinite(ranked(1))
        error('ch09:ImpossibleScan', 'The observation at scan %d has zero probability.', k);
    end
    out.expanded(k) = nnz(isfinite(ranked));
    count = min(cap, nnz(isfinite(ranked) & ranked >= ranked(1) + log(relativeFloor)));
    [row, parent] = ind2sub(size(scores), index(1:count));
    choices = pairs(row, :);
    shifted = ranked(1:count) - ranked(1);
    logWeight = shifted - log(sum(exp(shifted)));
    means = zeros(4, 2, count);
    covariances = zeros(4, 4, 2, count);
    for child = 1:count
        for t = 1:2
            opt = options{t, parent(child)};
            j = choices(child, t);
            means(:, t, child) = opt.state(:, 1 + j);
            covariances(:, :, t, child) = opt.covariance(:, :, 1 + (j > 0));
        end
    end
    originalIndex = [0; order(:)];
    out.assignment{k} = reshape(originalIndex(1 + choices), size(choices));
    out.weight{k} = exp(logWeight);
    out.parent{k} = parent;
    out.retained(k) = count;
    out.estimate(:, :, k) = means(:, :, 1);
end
end

function [pairs, clutter] = scanAssignments(Z, c)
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

function [opt, logFactor] = trackOptions(previous, previousP, Z, c)
% One prediction and one gain suffice for every report at this parent.
m = c.F * previous;
P = c.F * previousP * c.F.' + c.Q;
innovation = Z - c.H * m;
S = c.H * P * c.H.' + c.R;
L = chol(S, 'lower');
whitened = L \ innovation;
logDensity = -log(2 * pi) - sum(log(diag(L))) - 0.5 * sum(whitened.^2, 1);
logFactor = [log1p(-c.PD); log(c.PD) + logDensity.'];
K = (P * c.H.') / S;
opt.state = [m, m + K * innovation];
B = eye(4) - K * c.H;
updatedP = B * P * B.' + K * c.R * K.';
opt.covariance = cat(3, P, (updatedP + updatedP.') / 2);
end
