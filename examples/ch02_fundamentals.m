function [lab, figures] = ch02_fundamentals(outputDir)
%CH02_FUNDAMENTALS Explore motion, measurement error and position correction.
%   LAB = ch02_fundamentals() returns the data without opening figures.
%   [LAB, FIGURES] = ch02_fundamentals() also draws all seven figures.
%   ch02_fundamentals('figures') writes a seven-page vector PDF there.
%   Requires only base MATLAB. A local stream preserves the user's RNG.

arguments
    outputDir (1, 1) string = ""
end

lab.seed = 42;
stream = RandStream('mt19937ar', 'Seed', lab.seed);
lab.step = oneStep();
lab.motion = compareMotion();
lab.trajectory = sampleTrajectory(stream);
lab.process = processErrors(stream);
lab.sensor = sensorErrors(stream);
lab.ellipse = errorEllipses(stream);
lab.experiment = compareGains(stream);

if nargout ~= 1 || strlength(outputDir) > 0
    figures = ch02_figures(lab, outputDir);
end
end

function step = oneStep()
% At t = 1 s the cyclist is at -1 m and moving right at 2 m/s.
dt = 1;
F = [1, dt; 0, 1];
H = [1, 0];
state = [-1; 2];
predicted = H * F * state;
measured = 1.6;
gain = 0.5;
[corrected, innovation, residual] = ch02_correct(predicted, measured, gain);
step = table(predicted, measured, gain, innovation, corrected, residual, ...
    'VariableNames', {'prediction_m', 'report_m', 'gain', 'innovation_m', ...
    'corrected_m', 'residual_m'});
end

function motion = compareMotion()
% Same initial state for constant velocity, acceleration and turn rate.
t = 0:0.05:6;
speed = 2;                        % m/s, initially along positive x
a = 0.5;                          % m/s^2, along positive y
omega = pi / 12;                  % rad/s, counterclockwise
motion.time_s = t;
motion.x_m = [speed * t; speed * t; speed * sin(omega * t) / omega];
motion.y_m = [zeros(size(t)); 0.5 * a * t.^2; speed * (1 - cos(omega * t)) / omega];
motion.heading_deg = [zeros(size(t)); atan2d(a * t, speed); rad2deg(omega * t)];
end

function path = sampleTrajectory(stream)
% Extend the initial motion from Chapter 1. Reports are already associated.
path.time_s = 0:10;
path.true_m = [-3 + 2 * path.time_s; path.time_s];
path.sigma_m = 0.6;
path.reports_m = path.true_m + path.sigma_m * randn(stream, size(path.true_m));
end

function process = processErrors(stream)
% Acceleration is constant within a step and independent across steps.
dt = 1;
F = [1, dt; 0, 1];
G = [dt^2 / 2; dt];
process.time_s = 0:dt:10;
process.accelSD_mps2 = [0.05, 0.25];
n = numel(process.time_s);
draws = randn(stream, 12, n - 1);
process.error_m = zeros(size(draws, 1), n, 2);
process.sd_m = zeros(2, n);
process.Q = zeros(2, 2, 2);
for j = 1:2
    sd = process.accelSD_mps2(j);
    process.Q(:, :, j) = sd^2 * (G * G.');
    deviation = zeros(2, size(draws, 1));
    P = zeros(2);
    for k = 2:n
        deviation = F * deviation + G * (sd * draws(:, k - 1).');
        P = F * P * F.' + process.Q(:, :, j);
        process.error_m(:, k, j) = deviation(1, :).';
        process.sd_m(j, k) = sqrt(P(1, 1));
    end
end
end

function sensor = sensorErrors(stream)
% Repeat the same scan with two noise scales and matched standard draws.
sensor.sigma_m = [0.3, 1.2];
sensor.position_m = [1; 2];
draws = randn(stream, 2, 160);
for j = 1:2
    sensor.reports_m(:, :, j) = sensor.position_m + sensor.sigma_m(j) * draws;
end
end

function result = errorEllipses(stream)
% These joint regions apply to zero-mean bivariate Gaussian position errors.
result.cov_m2 = cat(3, [4, 0; 0, 1], [4, 1.5; 1.5, 1]);
result.probability = 0.95;
% For two degrees of freedom the chi-square quantile has a closed form.
result.threshold = -2 * log(1 - result.probability);
angle = linspace(0, 2 * pi, 361);
circle = sqrt(result.threshold) * [cos(angle); sin(angle)];
draws = randn(stream, 2, 10000);
for j = 1:2
    L = chol(result.cov_m2(:, :, j), 'lower');
    errors = L * draws;
    inside = sum((L \ errors).^2, 1) <= result.threshold;
    result.contour_m(:, :, j) = L * circle;
    result.coverage(j) = mean(inside);
    result.samples_m(:, :, j) = errors(:, 1:180);
    result.inside(j, :) = inside(1:180);
end
end

function experiment = compareGains(stream)
% One sensor record per trial. All gains see exactly the same measurements.
experiment.trials = 500;
experiment.sigma_m = 1;
experiment.time_s = 1:16;
experiment.change_s = 8;
dt = 1;
speed = 2;
start = -3;
t = experiment.time_s;
truth = start + speed * t + 0.5 * max(t - experiment.change_s, 0);
measurements = truth + experiment.sigma_m * randn(stream, experiment.trials, numel(t));
gains = (0:40).' / 40;
position = start * ones(numel(gains), experiment.trials);
mse = zeros(numel(gains), numel(t));
for k = 1:numel(t)
    % The predictor always uses 2 m/s. Only scoring sees the true path.
    prediction = position + speed * dt;
    position = ch02_correct(prediction, measurements(:, k).', gains);
    mse(:, k) = mean((position - truth(k)).^2, 2);
end
early = t <= experiment.change_s;
steady = sqrt(mean(mse(:, early), 2));
changed = sqrt(mean(mse(:, ~early), 2));
experiment.summary = table(gains, steady, changed, ...
    'VariableNames', {'gain', 'steadyRMSE_m', 'changedRMSE_m'});
experiment.truth_m = truth;
experiment.reports_m = measurements;
end
