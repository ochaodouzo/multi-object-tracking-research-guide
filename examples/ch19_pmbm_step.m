function [post, info, usedByOld] = ch19_pmbm_step(prior, model, reportBins)
%CH19_PMBM_STEP Exact point-target PMBM scan on a finite grid of road cells.
%   prior.undetected is a column of Poisson means. Each element of
%   prior.hypotheses has a normalized weight and a mass matrix. A column
%   of mass is r*p(x) for one track under that global hypothesis.
%   transition and response are column-stochastic. survival and detection
%   are cell probabilities, birth and clutter are Poisson means per cell
%   and report bin. reportBins lists individual reports, including repeats.
%   info.sourceProbability has one column per report. Its rows give the
%   probabilities of an old track, a first detection, and clutter.
%   usedByOld(h,j) is true when child h assigns report j to an old track.
%   Its unused reports supply new mass columns in report-index order.
%
%   Garcia-Fernandez et al., IEEE TAES, 2018, Sec. III-B to III-D.
%   https://doi.org/10.1109/TAES.2018.2805153

arguments
    prior (1,1) struct
    model (1,1) struct
    reportBins (:,1) double {mustBeInteger, mustBePositive}
end
checkPmbmModel(model,reportBins);
checkPmbmPrior(prior,numel(model.birth));
predicted = model.birth + model.transition*(model.survival.*prior.undetected);
parents = prior.hypotheses([prior.hypotheses.weight]>0);
for h = 1:numel(parents)
    parents(h).mass = model.transition*(model.survival.*parents(h).mass);
end
[post,info,usedByOld] = pmbmUpdate(predicted,parents,model,reportBins);
end
