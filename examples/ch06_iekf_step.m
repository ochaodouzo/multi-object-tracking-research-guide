function [state, P, info] = ch06_iekf_step(previous, previousP, report, dt, Q, R, ...
    maxIterations, tolerance_m)
%CH06_IEKF_STEP Predict once and iterate one range and bearing update.
%   State order is [px; py; vx; vy]. Time is in seconds, range in meters,
%   and bearing in radians. Supply one 2-by-1 report or [] to predict only.
%   The default cap is 12 linearizations. The default tolerance is 1e-6 m.
%   INFO records the initial prediction and every iterate. A capped solve
%   returns the last iterate with INFO.converged false.

arguments
    previous double {mustBeReal, mustBeFinite}
    previousP double {mustBeReal, mustBeFinite}
    report double {mustBeReal, mustBeFinite}
    dt (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
    Q double {mustBeReal, mustBeFinite}
    R double {mustBeReal, mustBeFinite}
    maxIterations (1, 1) double {mustBeFinite, mustBeInteger, mustBePositive} = 12
    tolerance_m (1, 1) double {mustBeReal, mustBeFinite, mustBePositive} = 1e-6
end

if ~isempty(report) && ~isequal(size(report), [2, 1])
    error('ch06:ReportSize', 'Supply one column [range; bearing] or [].');
end

% Reuse the Chapter 5 prediction and covariance checks. Keep this prior fixed.
[m, priorP] = ch05_ekf_step(previous, previousP, [], dt, Q, R);
state = m;
P = priorP;
record = nargout >= 3;
if record
    info = struct('predictedState', m, 'predictedP', priorP, 'iterations', 0, ...
        'converged', false, 'status', "missing", 'states', m, 'step_m', [], ...
        'innovation', [], 'adjusted', [], 'H', [], 'K', []);
end
if isempty(report)
    return
end

if record
    states = zeros(4, maxIterations + 1);
    states(:, 1) = m;
    steps = zeros(1, maxIterations);
    innovations = zeros(2, maxIterations);
    adjusted = zeros(2, maxIterations);
end

for i = 1:maxIterations
    [predictedReport, H] = ch05_range_bearing(state);
    residual = report - predictedReport;
    residual(2) = mod(residual(2) + pi, 2 * pi) - pi;
    % Only the physical angle difference is periodic.
    innovation = residual + H * (state - m);
    S = H * priorP * H.' + R;
    K = (priorP * H.') / S;
    candidate = m + K * innovation;
    change = candidate - state;
    step_m = max(norm(change(1:2)), dt * norm(change(3:4)));
    state = candidate;
    if record
        states(:, i + 1) = state;
        steps(i) = step_m;
        innovations(:, i) = residual;
        adjusted(:, i) = innovation;
    end
    if step_m <= tolerance_m
        break
    end
end

% Use the same linearization as the final state update, exactly once.
A = eye(4) - K * H;
P = A * priorP * A.' + K * R * K.';
P = (P + P.') / 2;
if record
    info.iterations = i;
    info.converged = step_m <= tolerance_m;
    info.status = "limit";
    if info.converged
        info.status = "tolerance";
    end
    info.states = states(:, 1:(i + 1));
    info.step_m = steps(1:i);
    info.innovation = innovations(:, 1:i);
    info.adjusted = adjusted(:, 1:i);
    info.H = H;
    info.K = K;
end
end
