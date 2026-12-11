function [post, info] = ch18_lmb_step(previous, reportBins, model)
%CH18_LMB_STEP Predict, update jointly, and project onto labeled Bernoullis.
%   Start at scan one with []. Each entry of REPORTBINS gives the sensor bin
%   for one individual report. MODEL uses the Chapter 17 finite-cell convention.
%   POST.r(i) is the existence probability for permanent label i.
%   POST.spatial(:,i) is the state given presence, or zero for an absent
%   label. Pass POST back at the next scan. POST.countPmf(n+1) is P(N=n).
%   INFO contains the current scan's feasible assignments and their weights,
%   the exact count law from this input prior, and the bin-count log evidence.
%   Uses Reuter et al. (2014), Propositions 2 and 4. All events are summed.

arguments
    previous
    reportBins (:,1) double {mustBeReal, mustBeFinite, mustBeInteger, mustBePositive}
    model (1,1) struct
end
[cells,labels] = checkLabeledCellModel(model);
if isequal(previous,[])
    scan = 1;
    r = zeros(labels,1);
    mass = zeros(cells,labels);
else
    validateattributes(previous,{'struct'},{'scalar'});
    validateattributes(previous.scan,{'double'},{'scalar','real','finite','positive','integer'});
    if ~isequal(previous.birthScan,model.birthScan)
        error('ch18:ChangedLabels','The label catalogue and birth scans must agree with the previous state.');
    end
    scan = previous.scan+1;
    r = previous.r;
    validateattributes(r,{'double'},{'size',[labels,1],'real','finite','>=',0,'<=',1});
    validateattributes(previous.spatial,{'double'},{'size',[cells,labels],'real','finite','nonnegative'});
    totals = sum(previous.spatial,1).';
    if any(abs(totals(r>0)-1)>1e-12) || any(totals(r==0)~=0) || any(r(model.birthScan>=scan)>0)
        error('ch18:InvalidState','Each live label needs a normalized state and an elapsed birth scan.');
    end
    mass = previous.spatial .* r.';
end

birth = model.birthScan==scan;
possible = r>0 | (birth & model.birthExistence>0);
events = labeledScanEvents(reportBins,model,possible);
[scores,conditional,predicted] = labeledEventScores(mass,1-r,model,birth,events,1);
feasible = isfinite(scores);
if ~any(feasible)
    error('ch18:ImpossibleScan','No assignment has positive probability for this scan.');
end
maps = events.maps(feasible,:);
scores = scores(feasible);
peak = max(scores);
scaled = exp(scores-peak);
total = sum(scaled);
weights = scaled/total;

% Marginalize joint events by label. Only the product of these marginals
% is propagated. Zero-existence labels have no conditional state to store.
options = numel(reportBins)+2;
post.r = zeros(labels,1);
post.spatial = zeros(cells,labels);
post.countPmf = 1;
for i = 1:labels
    eventMass = accumarray(maps(:,i)+2,weights,[options,1]);
    present = sum(eventMass(2:end));
    if present>0
        post.r(i) = present/(eventMass(1)+present);
        columns = (i-1)*options+(2:options);
        post.spatial(:,i) = conditional(:,columns)*(eventMass(2:end)/present);
    end
    post.countPmf = conv(post.countPmf,[1-post.r(i);post.r(i)]);
end
post.countPmf = post.countPmf(:);
post.scan = scan;
post.birthScan = model.birthScan;
if nargout>1
    info.predictedMass = predicted;
    info.assignments = maps;
    info.weights = weights;
    info.countBeforeProjection = accumarray(sum(maps>=0,2)+1,weights,[labels+1,1]);
    info.logEvidence = peak+log(total)+events.logBinFactor;
end
end
