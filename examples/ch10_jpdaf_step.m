function [state, P, info] = ch10_jpdaf_step(previous, previousP, Z, c)
%CH10_JPDAF_STEP Predict two tracks, sum joint events and update their moments.
%   Each state column holds [x; y; vx; vy]. PREVIOUSP(:,:,i) is the
%   covariance of track i before prediction. Z is a 2-by-m Cartesian scan
%   in meters. Use [] for an empty scan. C follows ch09_mht_config.
%   INFO.beta(i,j+1) gives P(track i generated report j); j=0 is a miss.
%   INFO.pairs and INFO.eventProbability list the current joint events.
%   Cross-track covariance is available as a diagnostic for this scan.

arguments
    previous (4, 2) double {mustBeReal, mustBeFinite}
    previousP (4, 4, 2) double {mustBeReal, mustBeFinite}
    Z double {mustBeReal, mustBeFinite}
    c (1, 1) struct
end
Z = validateTwoTrackScan(previousP, Z, c);

[pairs, clutterLog] = twoTrackAssignments(Z, c);
options = cell(2, 1);
logWeight = clutterLog;
for i = 1:2
    [options{i}, logFactor] = trackReportOptions(previous(:, i), previousP(:, :, i), Z, c);
    logWeight = logWeight + logFactor(1 + pairs(:, i));
end
largest = max(logWeight);
if ~isfinite(largest)
    error('ch10:ImpossibleScan', 'No assignment has positive likelihood under this model.');
end
scaled = exp(logWeight - largest);
probability = scaled / sum(scaled);

nOptions = size(Z, 2) + 1;
beta = zeros(2, nOptions);
state = zeros(4, 2);
P = zeros(4, 4, 2);
spread = zeros(4, 4, 2);
offset = cell(2, 1);
for i = 1:2
    % Sum complete events containing the same track-report link.
    beta(i, :) = accumarray(1 + pairs(:, i), probability, [nOptions, 1]).';
    [state(:, i), P(:, :, i), spread(:, :, i), offset{i}] = ...
        mixTrackOptions(options{i}, beta(i, :));
end
if nargout > 2
    info.pairs = pairs;
    info.eventProbability = probability;
    info.beta = beta;
    info.spread = spread;
    info.clutterProbability = zeros(1, nOptions - 1);
    for j = 1:(nOptions - 1)
        info.clutterProbability(j) = sum(probability(all(pairs ~= j, 2)));
    end
    % Given an event, independent track errors have zero cross covariance.
    left = offset{1}(:, 1 + pairs(:, 1));
    right = offset{2}(:, 1 + pairs(:, 2));
    info.crossCovariance = (left .* probability.') * right.';
end
end
