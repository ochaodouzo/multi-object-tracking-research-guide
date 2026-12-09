function [state, P, step] = ch05_ekf_step(previous, previousP, report, dt, Q, R)
%CH05_EKF_STEP Predict planar motion and correct with range and bearing.
%   PREVIOUS is [px; py; vx; vy]. DT is in seconds. PREVIOUSP and Q are
%   4-by-4 state covariances. R is a 2-by-2 covariance in meters and radians.
%   REPORT is [range; bearing] or [] for a missing report. Multiple columns
%   represent independent alternatives at one scan with the same prior.
%   Use a separate call per track when the priors differ.

arguments
    previous double {mustBeReal, mustBeFinite}
    previousP double {mustBeReal, mustBeFinite}
    report double {mustBeReal, mustBeFinite}
    dt (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
    Q double {mustBeReal, mustBeFinite}
    R double {mustBeReal, mustBeFinite}
end

if ~isequal(size(previous), [4, 1])
    error('ch05:StateSize', 'Supply a single column [px; py; vx; vy].');
end
if ~isempty(report) && (~ismatrix(report) || size(report, 1) ~= 2)
    error('ch05:ReportSize', 'Each report column must contain range and bearing.');
end
checkCovariance(previousP, 4);
checkCovariance(Q, 4);
checkCovariance(R, 2);
[~, flag] = chol(R);
if flag ~= 0
    error('ch05:Noise', 'This example requires a positive definite R.');
end

F = [eye(2), dt * eye(2); zeros(2), eye(2)];
state = F * previous;
P = F * previousP * F.' + Q;
step.predictedState = state;
step.predictedP = P;
step.predictedReport = [];
step.H = [];
step.innovation = [];
step.S = [];
step.K = [];
if isempty(report)
    return
end

% Evaluate the full sensor model at the prediction. H acts on errors.
[step.predictedReport, step.H] = ch05_range_bearing(state);
step.innovation = report - step.predictedReport;
angle = step.innovation(2, :);
step.innovation(2, :) = mod(angle + pi, 2 * pi) - pi;
step.S = step.H * P * step.H.' + R;
step.K = (P * step.H.') / step.S;
state = state + step.K * step.innovation;

% Joseph update for the locally linearized observation.
A = eye(4) - step.K * step.H;
P = A * P * A.' + step.K * R * step.K.';
P = (P + P.') / 2;
end

function checkCovariance(C, n)
if ~isequal(size(C), [n, n])
    error('ch05:CovarianceSize', 'Expected a %d-by-%d covariance matrix.', n, n);
end
tolerance = 32 * eps(norm(C, 'fro'));
if norm(C - C.', 'fro') > tolerance || min(eig((C + C.') / 2)) < -tolerance
    error('ch05:Covariance', 'Covariances must be symmetric and positive semidefinite.');
end
end
