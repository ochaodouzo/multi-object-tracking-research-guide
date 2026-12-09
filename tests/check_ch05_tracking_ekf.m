function result = check_ch05_tracking_ekf()
%CHECK_CH05_TRACKING_EKF Optional comparison with MathWorks trackingEKF.
%   From the repository root, add examples and tests to the MATLAB path.
%   This check needs trackingEKF. The chapter and unit tests use base MATLAB.

lab = ch05_extended_kalman_filter();
hand = lab.hand;
ref = referenceFilter(hand.initial, hand.initialP, 1, zeros(4), hand.R);
predict(ref);
estimate = correct(ref, hand.report);
stateError = norm(estimate - hand.state, inf);
covError = norm(ref.StateCovariance - hand.P, inf);

ride = lab.ride;
ref = referenceFilter(ride.initial, ride.initialP, ride.dt, ride.Q, ride.R);
for k = 1:numel(ride.time_s)
    predict(ref);
    estimate = correct(ref, ride.reports(:, k));
    stateError = max(stateError, norm(estimate - ride.state(:, k), inf));
    covError = max(covError, norm(ref.StateCovariance - ride.P(:, :, k), inf));
end

result = table(1 + numel(ride.time_s), stateError, covError, ...
    'VariableNames', {'updates', 'maxStateDifference', 'maxCovarianceDifference'});
% The reference filter differentiates the sensor model numerically.
assert(max(stateError, covError) < 1e-5, 'Reference comparison exceeded tolerance.');
end

function ref = referenceFilter(x, P, dt, Q, R)
F = [eye(2), dt * eye(2); zeros(2), eye(2)];
ref = trackingEKF('StateTransitionFcn', @(x) F * x, ...
    'StateTransitionJacobianFcn', @(x) F, 'MeasurementFcn', @measurement, ...
    'HasMeasurementWrapping', true, 'State', x, 'StateCovariance', P, ...
    'ProcessNoise', Q, 'MeasurementNoise', R);
end

function [z, bounds] = measurement(x)
% Return wrapping limits in the same row order and units as the report.
z = [norm(x(1:2)); atan2(x(2), x(1))];
bounds = [-Inf, Inf; -pi, pi];
end
