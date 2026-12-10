function [post, info] = ch14_gmphd_step(previous, birth, Z, c, clutter)
%CH14_GMPHD_STEP One linear Gaussian PHD scan before pruning or merging.
%   Supply intensities from ch14_gmphd_mixture or [] for no components.
%   Columns of Z are distinct reports. CLUTTER gives kappa at these
%   reports as one common value or one value per report. C has F, Q,
%   H, R and the scalar survival and detection probabilities pS and pD.
%   INFO.reportWeights(j,r) is the contribution of term j to report r.

arguments
    previous
    birth
    Z double {mustBeReal, mustBeFinite}
    c (1,1) struct
    clutter double {mustBeReal, mustBeFinite, mustBeNonnegative}
end
d = size(c.F, 1);
p = size(c.H, 1);
validateattributes(c.F, {'double'}, {'real','finite','nonempty','size',[d,d]});
validateattributes(c.H, {'double'}, {'real','finite','nonempty','size',[p,d]});
validateattributes(c.pS, {'double'}, {'real','scalar','>=',0,'<=',1});
validateattributes(c.pD, {'double'}, {'real','scalar','>=',0,'<=',1});
checkNoise(c.Q, d, true);
checkNoise(c.R, p, false);
if isequal(Z, [])
    Z = zeros(p, 0);
end
validateattributes(Z, {'double'}, {'2d','nrows',p});
count = size(Z, 2);
if isscalar(clutter)
    clutter = repmat(clutter, 1, count);
elseif numel(clutter) == count && (isvector(clutter) || isempty(clutter))
    clutter = reshape(clutter, 1, []);
else
    error('ch14:ClutterSize', 'Supply one clutter intensity for each report.');
end

g = readMixture(previous, d);
b = readMixture(birth, d);
survivorP = g.P;
for j = 1:numel(g.w)
    survivorP(:, :, j) = c.F * g.P(:, :, j) * c.F.' + c.Q;
end
pred = ch14_gmphd_mixture([c.pS * g.w, b.w], [c.F * g.m, b.m], cat(3, survivorP, b.P));
terms = numel(pred.w);
missed = (1 - c.pD) * pred.w;
logRate = -inf(terms + 1, count);
logRate(end, :) = log(clutter);
updatedMean = zeros(d, terms, count);
updatedP = pred.P;
for j = 1:terms
    P = pred.P(:, :, j);
    S = c.H * P * c.H.' + c.R;
    L = chol((S + S.') / 2, 'lower');
    residual = Z - c.H * pred.m(:, j);
    whitened = L \ residual;
    logQ = -0.5 * (p * log(2*pi) + sum(whitened.^2, 1)) - sum(log(diag(L)));
    logRate(j, :) = log(c.pD) + log(pred.w(j)) + logQ;
    K = ((P * c.H.') / L.') / L;
    updatedMean(:, j, :) = reshape(pred.m(:, j) + K * residual, d, 1, count);
    A = eye(d) - K * c.H;
    updatedP(:, :, j) = A * P * A.' + K * c.R * K.';
end

% Normalize each report against all terms and its own clutter intensity.
peak = max(logRate, [], 1);
if any(~isfinite(peak))
    error('ch14:ImpossibleReport', 'A report has no supported source at this numeric scale.');
end
relative = exp(logRate - peak);
normalizer = sum(relative, 1);
shares = relative ./ normalizer;
detected = shares(1:terms, :);
post = ch14_gmphd_mixture([missed, detected(:).'], ...
    [pred.m, reshape(updatedMean, d, [])], cat(3, pred.P, repmat(updatedP, 1, 1, count)));
if nargout > 1
    info.predicted = pred;
    info.missedWeights = missed;
    info.reportWeights = detected;
    info.clutterProbability = shares(end, :);
    info.logReportIntensity = peak + log(normalizer);
end
end

function g = readMixture(input, d)
if isequal(input, [])
    g = ch14_gmphd_mixture([], zeros(d, 0), zeros(d, d, 0));
else
    g = ch14_gmphd_mixture(input.w, input.m, input.P);
    if size(g.m, 1) ~= d
        error('ch14:MixtureSize', 'The mixture and motion model must have the same state dimension.');
    end
end
end

function checkNoise(C, dim, allowSingular)
validateattributes(C, {'double'}, {'real','finite','size',[dim,dim]});
tol = 64 * dim * eps(norm(C, 'fro'));
if norm(C - C.', 'fro') > tol
    error('ch14:Noise', 'A noise covariance must be symmetric.');
end
C = (C + C.') / 2;
if allowSingular
    if min(eig(C)) < -tol
        error('ch14:Noise', 'The process noise covariance must be positive semidefinite.');
    end
else
    [~, flag] = chol(C);
    if flag ~= 0
        error('ch14:Noise', 'The measurement noise covariance must be positive definite.');
    end
end
end
