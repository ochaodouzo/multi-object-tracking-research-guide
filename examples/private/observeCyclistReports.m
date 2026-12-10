function reports = observeCyclistReports(stream, truth, c)
%OBSERVECYCLISTREPORTS Simulate shuffled point reports for the Chapter 9 crossing.
% Uniform positions and a Poisson count define the clutter process.
reports = cell(c.scans, 1);
L = chol(c.R, 'lower');
width = c.clutterBox(:, 2) - c.clutterBox(:, 1);
for k = 1:c.scans
    hit = rand(stream, 1, 2) < c.PD;
    target = truth(1:2, hit, k) + L * randn(stream, 2, nnz(hit));
    count = 0;
    arrival = -log(rand(stream));
    while arrival <= c.clutterMean
        count = count + 1;
        arrival = arrival - log(rand(stream));
    end
    clutter = c.clutterBox(:, 1) + width .* rand(stream, 2, count);
    Z = [target, clutter];
    reports{k} = Z(:, randperm(stream, size(Z, 2)));
end
end
