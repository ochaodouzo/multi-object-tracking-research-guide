function c = ch08_pdaf_config()
%CH08_PDAF_CONFIG Model and paired Monte Carlo settings for Chapter 8.
%   Positions are in meters. Clutter intensity is per square meter per scan.

c.dt = 1;
c.accelStd = 0.10;
c.F = [eye(2), c.dt * eye(2); zeros(2), eye(2)];
c.G = [0.5 * c.dt^2 * eye(2); c.dt * eye(2)];
c.Q = c.accelStd^2 * (c.G * c.G.');
c.R = eye(2);
c.initial = [0; 0; 3; 0.5];
c.initialP = diag([1, 1, 0.25^2, 0.25^2]);
c.PD = 0.90;
c.PG = 0.99;
c.lambda = 0.02;

c.seed = 81;
c.trials = 300;
c.scans = 25;
c.halfWidth = 128;
c.lossRadius = 6;
c.lossScans = 3;
c.intensities = [0.002, 0.01, 0.02, 0.04];
c.detectionLevels = [0.60, 0.75, 0.90, 1.00];
% Each row is [detection probability, clutter intensity]. Share the baseline.
a = [repmat(c.PD, numel(c.intensities), 1), c.intensities.'];
b = [c.detectionLevels.', repmat(c.lambda, numel(c.detectionLevels), 1)];
c.cases = unique([a; b], 'rows', 'stable');
c.baseline = find(c.cases(:, 1) == c.PD & c.cases(:, 2) == c.lambda);
end
