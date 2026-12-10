function [state, P, existence, info] = ch12_jipda_step(previous, previousP, previousExistence, Z, c)
%CH12_JIPDA_STEP Update two tentative Cartesian tracks from one unlabelled scan.
%   State columns are [x; y; vx; vy]. Supply two conditional covariances,
%   a two-entry column of existence probabilities and a 2-by-m scan (or []).
%   C uses the Chapter 9 observation model plus the one-scan survival PS.
%   Both priors are independent, all reports are considered and there are no births.
%   INFO.assignment(i,j+1) is the unconditional mass for link i to j.
%   Column one means unassigned. INFO.beta conditions on presence, so its
%   first column means present but missed. A zero-existence candidate has
%   a zero beta row and a predicted state placeholder with zero mass.

arguments
    previous (4, 2) double {mustBeReal, mustBeFinite}
    previousP (4, 4, 2) double {mustBeReal, mustBeFinite}
    previousExistence (2, 1) double {mustBeReal, mustBeInRange(previousExistence, 0, 1)}
    Z double {mustBeReal, mustBeFinite}
    c (1, 1) struct
end
Z = validateTwoTrackScan(previousP, Z, c);
validateattributes(c.PS, {'double'}, {'real', 'scalar', '>=', 0, '<=', 1});
prior = c.PS * previousExistence;
miss = prior * (1 - c.PD);
absent = 1 - prior;
unassigned = absent + miss;
eta = zeros(2, 1);
possible = unassigned > 0;
eta(possible) = miss(possible) ./ unassigned(possible);

[pairs, logWeight] = twoTrackAssignments(Z, c);
options = cell(2, 1);
for i = 1:2
    [options{i}, logFactor] = trackReportOptions(previous(:, i), previousP(:, :, i), Z, c);
    logFactor(1) = log(unassigned(i));
    logFactor(2:end) = log(prior(i)) + logFactor(2:end);
    logWeight = logWeight + logFactor(1 + pairs(:, i));
end
peak = max(logWeight);
if ~isfinite(peak)
    error('ch12:ImpossibleScan', 'No joint assignment has positive likelihood.');
end
scaled = exp(logWeight - peak);
event = scaled / sum(scaled);

n = size(Z, 2) + 1;
assignment = zeros(2, n);
beta = zeros(2, n);
state = zeros(4, 2);
P = zeros(4, 4, 2);
existence = zeros(2, 1);
for i = 1:2
    h = accumarray(1 + pairs(:, i), event, [n, 1]).';
    assignment(i, :) = h;
    present = [h(1) * eta(i), h(2:end)];
    presentMass = sum(present);
    absentMass = 0;
    if possible(i)
        absentMass = h(1) * (absent(i) / unassigned(i));
    end
    existence(i) = presentMass / (presentMass + absentMass);
    if presentMass > 0
        beta(i, :) = present / presentMass;
        [state(:, i), P(:, :, i)] = mixTrackOptions(options{i}, beta(i, :));
    else
        state(:, i) = options{i}.state(:, 1);
        P(:, :, i) = options{i}.covariance(:, :, 1);
    end
end

if nargout > 3
    info.predictedExistence = prior;
    info.pairs = pairs;
    info.eventProbability = event;
    info.assignment = assignment;
    info.beta = beta;
    info.presentIfUnassigned = eta;
    info.clutterProbability = zeros(1, n - 1);
    for j = 1:(n - 1)
        info.clutterProbability(j) = sum(event(all(pairs ~= j, 2)));
    end
    % Given an assignment the remaining existence indicators factorize.
    t = ones(size(pairs));
    for i = 1:2
        t(pairs(:, i) == 0, i) = eta(i);
    end
    info.cardinality = event.' * [(1 - t(:, 1)) .* (1 - t(:, 2)), ...
        t(:, 1) .* (1 - t(:, 2)) + t(:, 2) .* (1 - t(:, 1)), t(:, 1) .* t(:, 2)];
end
end
