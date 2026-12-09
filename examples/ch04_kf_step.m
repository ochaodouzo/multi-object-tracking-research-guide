function [state, P, step] = ch04_kf_step(previous, previousP, report, dt, Q, R)
%CH04_KF_STEP Predict position and velocity, then use a position report.
%   Each column of PREVIOUS holds [position in m; velocity in m/s].
%   All trials share DT (seconds), the 2-by-2 covariances PREVIOUSP and Q,
%   and the position measurement variance R (m^2). Q is already in state
%   coordinates. Supply one associated report per column or [] to predict
%   only for every column. STEP records the intermediate quantities.

arguments
    previous double {mustBeReal, mustBeFinite, mustBeNonempty}
    previousP double {mustBeReal, mustBeFinite}
    report double {mustBeReal, mustBeFinite}
    dt (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
    Q double {mustBeReal, mustBeFinite}
    R (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
end

if ~ismatrix(previous) || size(previous, 1) ~= 2
    error('ch04:StateSize', 'Each state column must contain position and velocity.');
end
checkCovariance(previousP);
checkCovariance(Q);
if ~isempty(report) && (~isrow(report) || numel(report) ~= size(previous, 2))
    error('ch04:ReportCount', 'Supply a row of positions, one per state column, or [].');
end

F = [1, dt; 0, 1];
H = [1, 0];
state = F * previous;
P = F * previousP * F.' + Q;
step.predictedState = state;
step.predictedP = P;
if isempty(report)
    step.innovation = [];
    step.S = [];
    step.K = [];
    return
end

step.innovation = report - H * state;
step.S = H * P * H.' + R;
step.K = (P * H.') / step.S;
state = state + step.K * step.innovation;

% Joseph form keeps both sources of error explicit. Remove roundoff asymmetry.
A = eye(2) - step.K * H;
P = A * P * A.' + step.K * R * step.K.';
P = (P + P.') / 2;
end

function checkCovariance(C)
% Zero variance and rank-one process noise are both valid.
if ~isequal(size(C), [2, 2])
    error('ch04:CovarianceSize', 'Supply a 2-by-2 covariance in state coordinates.');
end
tolerance = 32 * eps(norm(C, 'fro'));
if norm(C - C.', 'fro') > tolerance || min(eig((C + C.') / 2)) < -tolerance
    error('ch04:Covariance', 'Covariances must be symmetric and positive semidefinite.');
end
end
