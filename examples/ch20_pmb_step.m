function [post, info, mixture] = ch20_pmb_step(prior, model, reportBins)
%CH20_PMB_STEP Track-oriented PMB update on the Chapter 19 road-cell grid.
%   prior carries one MB hypothesis plus the undetected Poisson intensity.
%   post has the same fields. Its mass columns are unconditional track
%   state probabilities r*p(x). Old columns retain their index. Report j
%   gets new column nOld+j, including zero mass if no first detection is
%   possible. Repeated report bins still represent separate measurements.
%   info includes the source probabilities and number of exact scan
%   hypotheses. mixture is the exact PMBM update from this same PMB prior.
%
%   J. L. Williams, IEEE TAES, 2015, Sec. IV-A, equations (61)-(72).
%   https://doi.org/10.1109/TAES.2015.130550

arguments
    prior (1,1) struct
    model (1,1) struct
    reportBins (:,1) double {mustBeInteger, mustBePositive}
end
if numel(prior.hypotheses)~=1
    error('ch20:ExpectedPMB','The PMB prior must carry one multi-Bernoulli hypothesis.');
end
[mixture,info,usedByOld] = ch19_pmbm_step(prior,model,reportBins);
oldTracks = size(prior.hypotheses.mass,2);
nCells = numel(mixture.undetected);
mass = zeros(nCells,oldTracks+numel(reportBins));
for h = 1:numel(mixture.hypotheses)
    branch = mixture.hypotheses(h);
    % A used report has no new track in this branch. Its slot gets zero.
    slots = [1:oldTracks, oldTracks+find(~usedByOld(h,:))];
    mass(:,slots) = mass(:,slots) + branch.weight*branch.mass;
end
post.undetected = mixture.undetected;
post.hypotheses = struct('weight',1,'mass',mass);
info.hypothesisCount = numel(mixture.hypotheses);
end
