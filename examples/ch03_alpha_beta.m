function [lab, figures] = ch03_alpha_beta(outputDir)
%CH03_ALPHA_BETA Explore how position measurements correct velocity.
%   LAB = ch03_alpha_beta() returns the examples without opening figures.
%   [LAB, FIGURES] = ch03_alpha_beta() also draws the three figures.
%   ch03_alpha_beta('figures') exports three PNGs and a vector PDF.
%   Requires base MATLAB and the Chapter 2 examples in this folder.

arguments
    outputDir (1, 1) string = ""
end

alpha = 0.5;
beta = 0.2;
lab.hand = handCalculation(alpha, beta);
lab.rides = compareRides(alpha, beta);

% Reuse the exact 500 records from Chapter 2, including their noise draws.
chapter2 = ch02_fundamentals();
lab.experiment = compareGains(chapter2.experiment, alpha);
lab.convergence = initialVelocityError();

if nargout ~= 1 || strlength(outputDir) > 0
    figures = ch03_ab_figures(lab, outputDir);
end
end

function steps = handCalculation(alpha, beta)
state = [-1; 2];
dt = 1;
reports = [1.6, 3.2];
rows = zeros(numel(reports), 7);
for k = 1:numel(reports)
    [state, nu, predicted] = ch03_ab_step(state, reports(k), dt, alpha, beta);
    nextPosition = state(1) + dt * state(2);
    rows(k, :) = [k + 1, predicted(1), reports(k), nu, state.', nextPosition];
end
steps = array2table(rows, 'VariableNames', {'time_s', 'predicted_m', 'report_m', ...
    'innovation_m', 'position_m', 'velocity_mps', 'nextPrediction_m'});
end

function rides = compareRides(alpha, beta)
% At 2 s the same report can come from a sensor error or a faster ride.
t = 2:10;
reference = -3 + 2 * t;
offset = [0.6 * (t == 2); 0.6 * (t - 1)];
rides.time_s = t;
rides.reports_m = reference + offset;
rides.offset_m = offset;
rides.velocity_mps = zeros(size(offset));
state = repmat([-1; 2], 1, 2);
for k = 1:numel(t)
    state = ch03_ab_step(state, rides.reports_m(:, k).', 1, alpha, beta);
    rides.velocity_mps(:, k) = state(2, :).';
end
end

function experiment = compareGains(data, alpha)
% Score after each correction. The speed refers to the preceding interval.
t = data.time_s;
dt = t(1);
beta = [0; 0.1; 0.2; 0.6];
velocity = diff([-3, data.truth_m]) / dt;
positionMSE = zeros(numel(beta), numel(t));
velocityMSE = zeros(size(positionMSE));
for j = 1:numel(beta)
    state = repmat([-3; 2], 1, data.trials);
    for k = 1:numel(t)
        state = ch03_ab_step(state, data.reports_m(:, k).', dt, alpha, beta(j));
        positionMSE(j, k) = mean((state(1, :) - data.truth_m(k)).^2);
        velocityMSE(j, k) = mean((state(2, :) - velocity(k)).^2);
    end
end
early = t <= data.change_s;
experiment.alpha = alpha;
experiment.time_s = t;
experiment.change_s = data.change_s;
experiment.trials = data.trials;
experiment.positionRMSE_m = sqrt(positionMSE);
experiment.velocityRMSE_mps = sqrt(velocityMSE);
% Pool squared errors before taking the square root over each window.
experiment.summary = table(beta, sqrt(mean(positionMSE(:, early), 2)), ...
    sqrt(mean(positionMSE(:, ~early), 2)), sqrt(mean(velocityMSE(:, early), 2)), ...
    sqrt(mean(velocityMSE(:, ~early), 2)), 'VariableNames', {'beta', ...
    'positionBefore_m', 'positionAfter_m', 'velocityBefore_mps', 'velocityAfter_mps'});
end

function result = initialVelocityError()
% With alpha = 1 and exact positions, each step multiplies the velocity
% error by 1 - beta. The two boundary cases keep the initial error magnitude.
result.alpha = 1;
result.beta = [0; 0.5; 2];
result.time_s = 0:8;
speed = 2;
result.error_mps = zeros(numel(result.beta), numel(result.time_s));
for j = 1:numel(result.beta)
    state = [0; 1];
    result.error_mps(j, 1) = state(2) - speed;
    for k = 2:numel(result.time_s)
        report = speed * result.time_s(k);
        state = ch03_ab_step(state, report, 1, result.alpha, result.beta(j));
        result.error_mps(j, k) = state(2) - speed;
    end
end
end
