function [post, info] = ch07_gsf_step(g, z, F, Q, R, sensor)
%CH07_GSF_STEP Predict a scalar Gaussian sum and process one report.
%   The motion is xNew = F*x + noise, with process variance Q. Supply
%   'position' for h(x) = x or 'range' for h(x) = abs(x), and measurement
%   variance R. Use [] for a missing report. G comes from ch07_mixture.
%   INFO contains predicted quantities in the original component order.

arguments
    g (1, 1) struct
    z double {mustBeReal, mustBeFinite}
    F (1, 1) double {mustBeReal, mustBeFinite}
    Q (1, 1) double {mustBeReal, mustBeFinite, mustBeNonnegative}
    R (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
    sensor (1, 1) string {mustBeMember(sensor, ["position", "range"])} = "position"
end

if ~isempty(z) && ~isscalar(z)
    error('ch07:ReportSize', 'Supply one scalar measurement or [].');
end

% A common linear motion model leaves the component probabilities unchanged.
prior = ch07_mixture(g.w, F * g.m, F^2 * g.P + Q);
post = prior;
if nargout > 1
    info = struct('prior', prior, 'H', [], 'innovation', [], 'S', [], ...
        'K', [], 'logLikelihood', [], 'logEvidence', []);
end
if isempty(z)
    return
end

if sensor == "range"
    if any(prior.m == 0)
        error('ch07:Origin', 'The derivative of abs(x) is undefined at zero.');
    end
    h = abs(prior.m);
    H = sign(prior.m);
else
    h = prior.m;
    H = ones(size(prior.m));
end

% Weigh each explanation using how well it predicted the report.
innovation = z - h;
S = H.^2 .* prior.P + R;
logLikelihood = -0.5 * (log(2 * pi) + log(S) + (innovation ./ sqrt(S)).^2);
logJoint = log(prior.w) + logLikelihood;
peak = max(logJoint);
if ~isfinite(peak)
    error('ch07:Scale', 'Rescale the inputs to obtain finite log likelihoods.');
end
relative = exp(logJoint - peak);

% Each component uses its own gain and scalar Joseph covariance update.
K = prior.P .* H ./ S;
m = prior.m + K .* innovation;
P = (1 - K .* H).^2 .* prior.P + K.^2 * R;
post = ch07_mixture(relative, m, P);
if nargout > 1
    info.H = H;
    info.innovation = innovation;
    info.S = S;
    info.K = K;
    info.logLikelihood = logLikelihood;
    info.logEvidence = peak + log(sum(relative));
end
end
