function [updated, covariance, probLeft] = ch03_update(predicted, prior, reports, R, method)
%CH03_UPDATE Associate two horizontal positions and update two tracks.
%   Each column of PREDICTED is [position; velocity] for one track.
%   PRIOR(:,:,i) is its 2-by-2 covariance. REPORTS has two unlabeled
%   positions in meters. R is the common measurement variance in m^2.
%   METHOD is 'GNN' or 'JPDA'. PROBLEFT is the probability that A
%   produced the smaller measurement, before any hard decision.
%
%   Independent Gaussian predictions, exactly one report per target,
%   no clutter or gating. The two column permutations have equal priors.
%   See Chapter 3, Section 3.4, for the derivation and limitations.

arguments
    predicted (2, 2) double {mustBeReal, mustBeFinite}
    prior (2, 2, 2) double {mustBeReal, mustBeFinite}
    reports (2, 1) double {mustBeReal, mustBeFinite}
    R (1, 1) double {mustBePositive, mustBeFinite}
    method (1, 1) string {mustBeMember(method, ["GNN", "JPDA"])}
end

% Rows index tracks A and B. Columns index left and right reports.
z = sort(reports);
innovation = z.' - predicted(1, :).';
S = reshape(prior(1, 1, :), 2, 1) + R;
cost = innovation.^2 ./ S;
% Each event uses both tracks once, so the density normalizers cancel.
logWeight = -0.5 * [cost(1, 1) + cost(2, 2), cost(1, 2) + cost(2, 1)];
weight = exp(logWeight - max(logWeight));
probLeft = weight(1) / sum(weight);

if method == "GNN"
    % Break exact ties deterministically by giving A the left report.
    left = double(logWeight(1) >= logWeight(2));
else
    left = probLeft;
end
beta = [left, 1 - left; 1 - left, left];

updated = zeros(2, 2);
covariance = zeros(2, 2, 2);
H = [1, 0];
for i = 1:2
    P = prior(:, :, i);
    K = P * H.' / S(i);
    average = beta(i, :) * innovation(i, :).';
    updated(:, i) = predicted(:, i) + K * average;

    % Total covariance = within-assignment covariance + spread of means.
    C = eye(2) - K * H;
    within = C * P * C.' + K * R * K.';
    spread = beta(i, :) * ((innovation(i, :) - average).^2).';
    covariance(:, :, i) = within + K * spread * K.';
end
end
