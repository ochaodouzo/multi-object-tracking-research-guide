function [lab, figures] = ch04_kalman_filter(outputDir)
%CH04_KALMAN_FILTER Compute the examples in Chapter 4 using base MATLAB.
%   LAB = ch04_kalman_filter() returns the data without opening figures.
%   [LAB, FIGURES] = ch04_kalman_filter() also plots the three figures.
%   ch04_kalman_filter('figures') writes three PNG files and a vector PDF.
%   Keep the Chapter 2 and 3 functions in the same examples directory.

arguments
    outputDir (1, 1) string = ""
end

lab.hand = twoScans();
lab.gap = changingSensor();
chapter2 = ch02_fundamentals();
lab.replay = replayReports(chapter2.experiment);
lab.matched = matchedMotion(lab.replay.time_s, lab.replay.checkSD_mps2);

if nargout ~= 1 || strlength(outputDir) > 0
    figures = ch04_kf_figures(lab, outputDir);
end
end

function hand = twoScans()
% Choose P so the first correction matches the fixed gains in Chapter 3.
state = [-1; 2];
P = diag([0.6, 0.4]);
reports = [1.6, 3.2];
rows = zeros(2, 8);
for k = 1:2
    [state, P, step] = ch04_kf_step(state, P, reports(k), 1, zeros(2), 1);
    rows(k, :) = [k + 1, step.predictedState(1), step.innovation, step.S, ...
        step.K.', state.'];
    hand.predictedState(:, k) = step.predictedState;
    hand.predictedP(:, :, k) = step.predictedP;
    hand.state(:, k) = state;
    hand.P(:, :, k) = P;
end
hand.summary = array2table(rows, 'VariableNames', {'time_s', 'prediction_m', ...
    'innovation_m', 'S_m2', 'Kp', 'Kv_per_s', 'position_m', 'velocity_mps'});

% Expected position error for any scalar gain at the first update.
hand.gain = linspace(0, 1, 201);
hand.R_m2 = [1; 4];
priorVariance = hand.predictedP(1, 1, 1);
hand.mse_m2 = (1 - hand.gain).^2 * priorVariance + hand.R_m2 * hand.gain.^2;
hand.bestGain = priorVariance ./ (priorVariance + hand.R_m2);
end

function gap = changingSensor()
% A deterministic schedule isolates the covariance recursion. Both gains
% are independent of the measured positions for this linear model.
t = 1:22;
gap.time_s = t;
gap.R_m2 = ones(size(t));
gap.R_m2(t >= 9) = 4;
gap.hasReport = t < 12 | t > 14;
gap.gain = nan(2, numel(t));
gap.priorSD_m = zeros(size(t));
gap.posteriorSD_m = zeros(size(t));
state = [0; 2];
P = diag([0.6, 0.4]);
Q = accelerationCovariance(1, 0.2);
for k = 1:numel(t)
    report = [];
    if gap.hasReport(k)
        report = 2 * t(k);
    end
    [state, P, step] = ch04_kf_step(state, P, report, 1, Q, gap.R_m2(k));
    if gap.hasReport(k)
        gap.gain(:, k) = step.K;
    end
    gap.priorSD_m(k) = sqrt(step.predictedP(1, 1));
    gap.posteriorSD_m(k) = sqrt(P(1, 1));
end
end

function replay = replayReports(data)
% Share the exact Chapter 2 report matrix across every method.
t = data.time_s;
dt = t(1);
R = data.sigma_m^2;
speed = diff([-3, data.truth_m]) / dt;
accelSD = [0; 0.1; 0.5];
method = ["Alpha-beta"; "KF, SD = " + string(accelSD)];
positionMSE = zeros(numel(method), numel(t));
velocityMSE = zeros(size(positionMSE));
replay.velocitySD_mps = nan(size(velocityMSE));
for j = 1:numel(method)
    state = repmat([-3; 2], 1, data.trials);
    P = zeros(2);
    if j > 1
        Q = accelerationCovariance(dt, accelSD(j - 1));
    end
    for k = 1:numel(t)
        report = data.reports_m(:, k).';
        if j == 1
            state = ch03_ab_step(state, report, dt, 0.5, 0.2);
        else
            [state, P] = ch04_kf_step(state, P, report, dt, Q, R);
            replay.velocitySD_mps(j, k) = sqrt(P(2, 2));
        end
        positionMSE(j, k) = mean((state(1, :) - data.truth_m(k)).^2);
        velocityMSE(j, k) = mean((state(2, :) - speed(k)).^2);
    end
end
early = t <= data.change_s;
replay.trials = data.trials;
replay.time_s = t;
replay.change_s = data.change_s;
replay.accelSD_mps2 = accelSD;
replay.checkSD_mps2 = accelSD(2);
replay.positionRMSE_m = sqrt(positionMSE);
replay.velocityRMSE_mps = sqrt(velocityMSE);
replay.summary = table(method, sqrt(mean(positionMSE(:, early), 2)), ...
    sqrt(mean(positionMSE(:, ~early), 2)), sqrt(mean(velocityMSE(:, early), 2)), ...
    sqrt(mean(velocityMSE(:, ~early), 2)), 'VariableNames', {'method', ...
    'positionBefore_m', 'positionAfter_m', 'velocityBefore_mps', 'velocityAfter_mps'});
end

function matched = matchedMotion(t, accelSD)
% Generate independent paths under the same motion law the filter assumes.
matched.trials = 5000;
matched.seed = 42;
stream = RandStream('mt19937ar', 'Seed', matched.seed);
dt = t(1);
F = [1, dt; 0, 1];
G = [dt^2 / 2; dt];
Q = accelerationCovariance(dt, accelSD);
R = 1;
state = repmat([-3; 2], 1, matched.trials);
truth = state;
P = zeros(2);
matched.rmse = zeros(2, numel(t));
matched.sd = zeros(size(matched.rmse));
for k = 1:numel(t)
    acceleration = accelSD * randn(stream, 1, matched.trials);
    truth = F * truth + G * acceleration;
    report = truth(1, :) + sqrt(R) * randn(stream, 1, matched.trials);
    [state, P] = ch04_kf_step(state, P, report, dt, Q, R);
    matched.rmse(:, k) = sqrt(mean((state - truth).^2, 2));
    matched.sd(:, k) = sqrt(diag(P));
end
end

function Q = accelerationCovariance(dt, accelSD)
% One independent acceleration draw per interval, held over that interval.
G = [dt^2 / 2; dt];
Q = accelSD^2 * (G * G.');
end
