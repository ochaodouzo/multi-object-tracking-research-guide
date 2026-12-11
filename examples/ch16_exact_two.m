function [joint, pmf, mass, logEvidence] = ch16_exact_two(previous, reports, model)
%CH16_EXACT_TWO Exact cell Bayes reference for two potential riders without births.
%   Row and column 1 denote absence. Higher indices denote occupied cells.
%   Each rider survives and moves independently before the scan. Observations
%   are bin counts. No rider identity or report source enters the likelihood.
%   The optional fourth output is the log probability of the observed bin counts.

arguments
    previous double {mustBeReal, mustBeFinite, mustBeNonnegative}
    reports (:,1) double {mustBeReal, mustBeFinite, mustBeInteger, mustBeNonnegative}
    model (1,1) struct
end
cells = numel(model.survival);
bins = numel(model.clutter);
validateattributes(model.clutter, {'double'}, {'column','nonempty','real','finite','nonnegative'});
if isempty(reports)
    reports = zeros(bins,1);
end
validateattributes(previous, {'double'}, {'size',[cells+1,cells+1]});
validateattributes(reports, {'double'}, {'size',[bins,1]});
if abs(sum(previous,'all')-1) > 1e-12
    error('ch16:InvalidJoint','The candidate-state probabilities must sum to one.');
end
% Absence is absorbing. A surviving rider moves to a new cell.
motion = [1, 1-model.survival.'; zeros(cells,1), model.transition .* model.survival.'];
predicted = motion * previous * motion.';
emissions = [1, 1-model.detection.'; zeros(bins,1), model.response .* model.detection.'];
validateattributes(motion, {'double'}, {'size',[cells+1,cells+1],'real','finite','nonnegative'});
validateattributes(emissions, {'double'}, {'size',[bins+1,cells+1],'real','finite','nonnegative'});
if any(abs(sum(motion,1)-1) > 1e-12) || any(abs(sum(emissions,1)-1) > 1e-12)
    error('ch16:InvalidDistribution','Each transition and observation column must sum to one.');
end
% Index 1 means no target report. Every other index supplies one bin.
options = [zeros(bins,1), eye(bins)];
logClutter = -inf(bins+1);
positive = model.clutter > 0;
for i = 1:bins+1
    for j = 1:bins+1
        rest = reports - options(:,i) - options(:,j);
        if all(rest >= 0) && ~any(rest(~positive))
            % The common exp(-sum(clutter)) cancels in Bayes' rule.
            logClutter(i,j) = sum(rest(positive).*log(model.clutter(positive))) ...
                - sum(gammaln(rest+1));
        end
    end
end
% Sum out both riders' report choices and all Poisson clutter counts.
scale = max(logClutter,[],'all');
if ~isfinite(scale)
    error('ch16:ImpossibleScan','No supported clutter or rider pattern can explain this scan.');
end
likelihood = emissions.' * exp(logClutter-scale) * emissions;
joint = predicted .* likelihood;
evidence = sum(joint,'all');
if evidence == 0
    error('ch16:ImpossibleScan','This scan has zero predictive probability.');
end
if nargout > 3
    logEvidence = log(evidence) + scale - sum(model.clutter);
end
joint = joint / evidence;
pmf = [joint(1,1); sum(joint(1,2:end))+sum(joint(2:end,1)); sum(joint(2:end,2:end),'all')];
mass = sum(joint(2:end,:),2) + sum(joint(:,2:end),1).';
end
