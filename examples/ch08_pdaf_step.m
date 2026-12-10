function [state, P, info] = ch08_pdaf_step(previous, previousP, reports, c, method)
%CH08_PDAF_STEP Predict one track and process a scan of 2-D positions.
%   State order is [px; py; vx; vy]. REPORTS is 2-by-N or [] for an empty
%   scan. C comes from ch08_pdaf_config. Use the default 'PDAF' for normal
%   operation. 'NNKF' chooses the closest validated report. 'Known' accepts
%   only a preidentified target report or []. 'NoSpread' is an ablation.
%   INFO.beta has one entry per input column, including zeros for exclusions.
%   INFO.beta0 is the weight on the unchanged prediction.
%   For PDAF and NoSpread, INFO.logEvidenceRatio compares the validated
%   scan under target presence with the same scan under clutter alone.

arguments
    previous (4, 1) double {mustBeReal, mustBeFinite}
    previousP (4, 4) double {mustBeReal, mustBeFinite}
    reports double {mustBeReal, mustBeFinite}
    c (1, 1) struct
    method (1, 1) string {mustBeMember(method, ["PDAF", "NNKF", "Known", "NoSpread"])} ...
        = "PDAF"
end

if isequal(size(reports), [0, 0])
    reports = zeros(2, 0);
end
if ~ismatrix(reports) || size(reports, 1) ~= 2
    error('ch08:ReportSize', 'Supply one column per 2-D position or [].');
end
if method == "Known" && size(reports, 2) > 1
    error('ch08:KnownReport', 'The reference KF needs a labelled report or [].');
end
if ~(isscalar(c.PD) && c.PD >= 0 && c.PD <= 1 && isscalar(c.PG) ...
        && c.PG > 0 && c.PG < 1 && isscalar(c.lambda) && isfinite(c.lambda) ...
        && c.lambda > 0)
    error('ch08:Model', 'Require 0 <= PD <= 1, 0 < PG < 1 and positive finite lambda.');
end
checkCovariance(previousP, 4, false);
checkCovariance(c.Q, 4, false);
checkCovariance(c.R, 2, true);

% H = [I 0]. A triangular solve gives each squared Mahalanobis distance.
m = c.F * previous;
priorP = c.F * previousP * c.F.' + c.Q;
priorP = (priorP + priorP.') / 2;
S = priorP(1:2, 1:2) + c.R;
L = chol(S, 'lower');
nu = reports - m(1:2);
d2 = sum((L \ nu).^2, 1);
gamma = -2 * log1p(-c.PG);
inGate = d2 <= gamma;
if method == "Known"
    selected = true(size(d2));
else
    selected = inGate;
end

K = priorP(:, 1:2) / S;
A = eye(4) - [K, zeros(4, 2)];
conditionalP = A * priorP * A.' + K * c.R * K.';
weights = zeros(size(d2));
beta0 = 1;
logNoHit = log1p(-c.PD * c.PG);
logEvidenceRatio = logNoHit;
if any(selected)
    if method == "Known" || method == "NNKF"
        candidates = find(selected);
        [~, nearest] = min(d2(candidates));
        weights(candidates(nearest)) = 1;
        beta0 = 0;
    elseif c.PD > 0
        % The gate probability enters the null event only. Use the full
        % untruncated Gaussian density for each validated measurement.
        logScale = log(c.PD) - log(c.lambda) - log(2 * pi) - sum(log(diag(L)));
        logs = [logNoHit, logScale - 0.5 * d2(selected)];
        peak = max(logs);
        scaled = exp(logs - peak);
        total = sum(scaled);
        probabilities = scaled / total;
        logEvidenceRatio = peak + log(total);
        beta0 = probabilities(1);
        weights(selected) = probabilities(2:end);
    end
end

% A centered outer product includes the zero innovation of the null event.
active = weights > 0;
values = [zeros(2, 1), nu(:, active)];
beta = [beta0, weights(active)];
combined = values * beta.';
state = m + K * combined;
spread = zeros(4);
if numel(beta) > 1 && (method == "PDAF" || method == "NoSpread")
    offsets = K * (values - combined);
    spread = (offsets .* beta) * offsets.';
end
P = beta0 * priorP + (1 - beta0) * conditionalP;
if method ~= "NoSpread"
    P = P + spread;
end
P = (P + P.') / 2;

if nargout > 2
    info.predictedState = m;
    info.predictedP = priorP;
    info.innovation = nu;
    info.S = S;
    info.K = K;
    info.d2 = d2;
    info.gamma = gamma;
    info.gateArea = pi * gamma * prod(diag(L));
    info.inGate = inGate;
    info.beta0 = beta0;
    info.beta = weights;
    info.combined = combined;
    info.conditionalP = conditionalP;
    info.spread = spread;
    if method == "PDAF" || method == "NoSpread"
        info.logEvidenceRatio = logEvidenceRatio;
    end
end
end

function checkCovariance(C, n, positive)
if ~isequal(size(C), [n, n]) || ~isreal(C) || any(~isfinite(C), 'all')
    error('ch08:Covariance', 'Check covariance size and entries.');
end
tol = 32 * eps(norm(C, 'fro'));
if norm(C - C.', 'fro') > tol || min(eig(C)) < -tol
    error('ch08:Covariance', 'The covariance must be symmetric positive semidefinite.');
end
if positive
    [~, flag] = chol(C);
    if flag ~= 0
        error('ch08:Covariance', 'The measurement covariance must be positive definite.');
    end
end
end
