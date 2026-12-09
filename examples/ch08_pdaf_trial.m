function trial = ch08_pdaf_trial(stream, c)
%CH08_PDAF_TRIAL Generate one ride shared by all methods and settings.
%   The clutter process is uniform on a square centered at the nominal
%   position. The simulation checks that each validation gate fits inside.
%   Detection and clutter levels share the same underlying random draws.

n = size(c.cases, 1);
trial.reports = cell(c.scans, n);
trial.known = cell(c.scans, n);
trial.truth = zeros(4, c.scans);
trial.nominal = zeros(2, c.scans);
nominal = c.initial;
truth = nominal + chol(c.initialP, 'lower') * randn(stream, 4, 1);
L = chol(c.R, 'lower');
area = (2 * c.halfWidth)^2;
maxCountMean = area * max(c.cases(:, 2));
for k = 1:c.scans
    nominal = c.F * nominal;
    truth = c.F * truth + c.G * (c.accelStd * randn(stream, 2, 1));
    trial.truth(:, k) = truth;
    trial.nominal(:, k) = nominal(1:2);
    report = truth(1:2) + L * randn(stream, 2, 1);
    detected = rand(stream) < c.cases(:, 1);
    slot = rand(stream);

    % Unit-rate exponential arrival times give Poisson counts up to lambda*A.
    % Taking a shorter prefix couples lower intensities to the same process.
    times = arrivals(stream, maxCountMean);
    clutter = nominal(1:2) + c.halfWidth * (2 * rand(stream, 2, numel(times)) - 1);
    for j = 1:n
        count = nnz(times <= c.cases(j, 2) * area);
        Z = clutter(:, 1:count);
        if detected(j)
            trial.known{k, j} = report;
            % Insert the target uniformly so column order conveys no label.
            index = 1 + floor(slot * (count + 1));
            Z = [Z(:, 1:(index - 1)), report, Z(:, index:end)];
        end
        trial.reports{k, j} = Z;
    end
end
end

function t = arrivals(stream, limit)
% Draw in blocks for speed. Extend a block whenever it ends before the limit.
n = max(16, ceil(limit + 6 * sqrt(limit)));
t = cumsum(-log(rand(stream, 1, n)));
while t(end) <= limit
    t = [t, t(end) + cumsum(-log(rand(stream, 1, n)))]; %#ok<AGROW>
end
t = t(t <= limit);
end
