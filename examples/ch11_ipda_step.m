function [state, P, existence, info] = ch11_ipda_step(previous, previousP, previousExistence, reports, c)
%CH11_IPDA_STEP Predict and update one candidate with uncertain existence.
%   State order is [x; y; vx; vy]. The mean and covariance describe the
%   candidate conditional on being present. REPORTS is a 2-by-m scan or [].
%   Use ch08_pdaf_config and add PS, the one-scan survival probability.
%   Absence is absorbing. At zero existence the returned state has zero
%   posterior mass. Set PD to zero for a known unavailable sensor.
%   INFO.beta and INFO.beta0 condition on presence. INFO.jointHit and
%   INFO.jointNoHit include the posterior probability of presence.

arguments
    previous (4, 1) double {mustBeReal, mustBeFinite}
    previousP (4, 4) double {mustBeReal, mustBeFinite}
    previousExistence (1, 1) double {mustBeReal, mustBeInRange(previousExistence, 0, 1)}
    reports double {mustBeReal, mustBeFinite}
    c (1, 1) struct
end
validateattributes(c.PS, {'double'}, {'real', 'scalar', '>=', 0, '<=', 1});
predicted = c.PS * previousExistence;
[state, P, pda] = ch08_pdaf_step(previous, previousP, reports, c);

% The same scan normalizer scales the existence odds and the PDA weights.
logOdds = log(predicted) - log1p(-predicted) + pda.logEvidenceRatio;
if logOdds >= 0
    existence = 1 / (1 + exp(-logOdds));
else
    odds = exp(logOdds);
    existence = odds / (1 + odds);
end
if nargout > 3
    info = pda;
    info.predictedExistence = predicted;
    info.absent = 1 - existence;
    info.jointNoHit = existence * pda.beta0;
    info.jointHit = existence * pda.beta;
end
end
