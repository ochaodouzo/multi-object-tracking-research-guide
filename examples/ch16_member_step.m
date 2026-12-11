function [post, info] = ch16_member_step(previous, birth, reportCounts, model, method)
%CH16_MEMBER_STEP Predict and update a multi-Bernoulli population on state cells.
%   Each entry of PREVIOUS.r is an existence probability. Column i of
%   PREVIOUS.spatial gives the cell probabilities conditional on existence.
%   BIRTH has the same format and refers to arrivals at this scan. Use []
%   for no births. REPORTCOUNTS holds unlabelled counts by sensor bin.
%   MODEL uses the column conventions of ch13_phd_step. METHOD selects
%   "MeMBer" or "CBMeMBer". POST.pmf(n+1) gives P(N=n). POST.mass contains
%   expected cell counts. Exactly zero-weight components are omitted.
%   See Vo, Vo and Cantoni (2009), Propositions 1, 2 and 4.

arguments
    previous (1,1) struct
    birth
    reportCounts double {mustBeReal, mustBeFinite, mustBeInteger, mustBeNonnegative}
    model (1,1) struct
    method (1,1) string {mustBeMember(method, ["MeMBer","CBMeMBer"])} = "CBMeMBer"
end
survival = model.survival;
validateattributes(survival, {'double'}, {'column','nonempty','real','>=',0,'<=',1});
cells = numel(survival);
checkColumns(model.transition, cells, cells);
validateattributes(model.detection, {'double'}, {'size',[cells,1],'real','>=',0,'<=',1});
validateattributes(model.clutter, {'double'}, {'column','nonempty','real','finite','nonnegative'});
bins = numel(model.clutter);
checkColumns(model.response, bins, cells);
if isequal(reportCounts, [])
    reportCounts = zeros(bins,1);
end
validateattributes(reportCounts, {'double'}, {'size',[bins,1]});

[r, spatial] = components(previous, cells);
survivors = model.transition * (survival .* spatial);
chance = sum(survivors,1).';
keep = r > 0 & chance > 0;
% Take the mean survival from the input cells before moving the state.
survivalProb = (survival.' * spatial).';
r = reshape(r(keep) .* min(1,survivalProb(keep)),[],1);
spatial = survivors(:,keep) ./ reshape(chance(keep),1,[]);
if ~isequal(birth, [])
    [birthR, birthSpatial] = components(birth, cells);
    r = [r; birthR];
    spatial = [spatial, birthSpatial];
end
if nargout > 1
    info.predicted = summarize(r, spatial);
end

miss = 1 - model.detection;
meanMiss = (miss.' * spatial).';
noReport = (1-r) + r .* meanMiss;
if any(noReport == 0)
    if ~any(reportCounts)
        error('ch16:ImpossibleScan','A certain rider must report, but the scan is empty.');
    end
    error('ch16:SingularUpdate','A certain, always-detected component makes the report-factor equations singular.');
end
legacyR = r .* meanMiss ./ noReport;
legacy = legacyR > 0;
legacySpatial = (miss .* spatial(:,legacy)) ./ reshape(meanMiss(legacy),1,[]);
% Repeated observations in the same bin still correspond to distinct reports.
reportBins = repelem((1:bins).', reportCounts);
psi = model.response .* model.detection.';
hits = psi * spatial;
clearBins = reportBins(model.clutter(reportBins) == 0);
if ~isempty(clearBins) && sprank(sparse(hits(clearBins,:) > 0)) < numel(clearBins)
    error('ch16:ImpossibleScan','The components cannot supply all reports in clutter-free bins.');
end
updatedR = zeros(bins,1);
updatedSpatial = zeros(cells,bins);
for b = find(reportCounts > 0).'
    perComponent = (r ./ noReport) .* hits(b,:).';
    signal = sum(perComponent);
    if signal == 0
        continue
    end
    denominator = model.clutter(b) + signal;
    if method == "MeMBer"
        updatedR(b) = signal / denominator;
        spatialWeights = r ./ noReport;
    else
        updatedR(b) = sum(perComponent .* ((1-r) ./ noReport)) / denominator;
        if updatedR(b) == 0
            continue
        end
        % Equation (38) uses prior existence odds. A single infinite odds
        % term has a unique normalized limit on this report's support.
        contributors = hits(b,:).' > 0;
        certain = contributors & r == 1;
        if nnz(certain) > 1
            error('ch16:UndefinedOdds','Several certain contributors give no unique odds limit for this report.');
        elseif any(certain)
            spatialWeights = double(certain);
        else
            spatialWeights = zeros(size(r));
            spatialWeights(contributors) = r(contributors) ./ (1-r(contributors));
        end
    end
    shape = psi(b,:).' .* (spatial * spatialWeights);
    updatedSpatial(:,b) = shape / sum(shape);
end
keptBins = reportBins(updatedR(reportBins) > 0);
post = summarize([reshape(legacyR(legacy),[],1); reshape(updatedR(keptBins),[],1)], ...
    [legacySpatial, updatedSpatial(:,keptBins)]);
if nargout > 1
    info.legacyR = legacyR;
    info.reportBins = reportBins;
    info.reportR = updatedR(reportBins);
end
end

function [r, spatial] = components(state, cells)
r = state.r;
if isequal(r, [])
    r = zeros(0,1);
end
validateattributes(r, {'double'}, {'column','real','>=',0,'<=',1});
spatial = state.spatial;
checkColumns(spatial, cells, numel(r));
keep = r > 0;
r = reshape(r(keep),[],1);
spatial = spatial(:,keep);
end

function checkColumns(matrix, rows, cols)
validateattributes(matrix, {'double'}, {'size',[rows,cols],'real','finite','nonnegative'});
if any(abs(sum(matrix,1) - 1) > 1e-12)
    error('ch16:InvalidDistribution','Each probability column must sum to one.');
end
end

function state = summarize(r, spatial)
state.r = r;
state.spatial = spatial;
state.mass = spatial * r;
state.pmf = 1;
for j = 1:numel(r)
    state.pmf = conv(state.pmf, [1-r(j); r(j)]);
end
state.pmf = state.pmf(:);
end
