function [states, covariances, extent] = ch08_pdaf_track(scans, c, method)
%CH08_PDAF_TRACK Run a filter on one sequence of report matrices.
%   The third output gives each gate's exact axis-aligned bounding box as
%   [centerX; centerY; radiusX; radiusY]. No truth or labels are used here.

n = numel(scans);
states = zeros(4, n);
covariances = zeros(4, 4, n);
x = c.initial;
P = c.initialP;
if nargout > 2
    extent = zeros(4, n);
end
for k = 1:n
    if nargout > 2
        [x, P, info] = ch08_pdaf_step(x, P, scans{k}, c, method);
        radius = sqrt(info.gamma * diag(info.S));
        extent(:, k) = [info.predictedState(1:2); radius];
    else
        [x, P] = ch08_pdaf_step(x, P, scans{k}, c, method);
    end
    states(:, k) = x;
    covariances(:, :, k) = P;
end
end
