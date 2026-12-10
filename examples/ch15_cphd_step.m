function [post, info] = ch15_cphd_step(previous, birth, reportCounts, model)
%CH15_CPHD_STEP Predict and update a finite-cell population with Poisson clutter.
%   PREVIOUS.mass(i) is the expected count in state cell i. PREVIOUS.pmf(n+1)
%   is P(N=n), starting at zero. BIRTH.pmf and BIRTH.spatial describe the
%   birth count and its conditional IID cell probabilities. Use [] for no births.
%   MODEL uses the same fields and column convention as ch13_phd_step.
%   REPORTCOUNTS(b) includes every report falling in sensor bin b. [] is empty.
%   The input count laws have finite support. All their entries are propagated.

arguments
    previous (1,1) struct
    birth
    reportCounts double {mustBeReal, mustBeFinite, mustBeInteger, mustBeNonnegative}
    model (1,1) struct
end
mass = previous.mass;
validateattributes(mass, {'double'}, {'column','nonempty','real','finite','nonnegative'});
cells = numel(mass);
prior = readPmf(previous.pmf);
oldMean = (0:numel(prior)-1) * prior;
total = sum(mass);
if ~isfinite(total) || (oldMean == 0) ~= (total == 0) ...
        || abs(total-oldMean) > 1e-10 * max(oldMean,total)
    error('ch15:InconsistentState', 'Cell mass must sum to the mean of the count distribution.');
end
validateattributes(model.survival, {'double'}, {'size',[cells,1],'real','>=',0,'<=',1});
checkColumns(model.transition, cells, cells);
pred = predictPopulation(mass, prior, birth, model);
validateattributes(model.clutter, {'double'}, {'column','nonempty','real','finite','nonnegative'});
bins = numel(model.clutter);
validateattributes(model.detection, {'double'}, {'size',[cells,1],'real','>=',0,'<=',1});
checkColumns(model.response, bins, cells);
if isequal(reportCounts, [])
    reportCounts = zeros(bins, 1);
end
validateattributes(reportCounts, {'double'}, {'size',[bins,1]});

shape = pred.mass;
if any(shape)
    shape = shape / sum(shape);
end
% Single-rider miss and hit probabilities, before mixing over the count.
logMiss = log(shape) + log1p(-model.detection);
logHit = log(model.response) + (log(shape) + log(model.detection)).';
logEta = logTotal(logMiss);
logA = -inf(bins, 1);
for b = 1:bins
    logA(b) = logTotal(logHit(b, :));
end
logK = log(model.clutter);
nMax = numel(pred.pmf) - 1;
logL = countLikelihood(reportCounts, logK, logA, logEta, nMax);
logPrior = log(pred.pmf);
logEvidence = logTotal(logPrior + logL);
if ~isfinite(logEvidence)
    error('ch15:ImpossibleScan', 'No supported rider count and clutter pattern can produce this scan.');
end
post.pmf = exp(logPrior + logL - logEvidence);

% Hold one rider aside. The other n-1 riders explain all remaining reports.
tagged = log((1:nMax).') + logPrior(2:end);
missFactor = logTotal(tagged + logL(1:end-1));
missed = exp(logMiss + (missFactor - logEvidence));
fromReports = zeros(cells, bins);
for b = find(reportCounts > 0).'
    others = reportCounts;
    others(b) = others(b) - 1;
    rest = countLikelihood(others, logK, logA, logEta, nMax);
    hitFactor = logTotal(tagged + rest(1:end-1));
    fromReports(:, b) = exp(logHit(b, :).' + log(reportCounts(b)) + (hitFactor - logEvidence));
end
post.mass = missed + sum(fromReports, 2);
if nargout > 1
    info.predicted = pred;
    info.logCountLikelihood = logL;
    info.logScanProbability = logEvidence - sum(model.clutter) - sum(gammaln(reportCounts+1));
    info.missedMass = missed;
    info.fromReports = fromReports;
end
end

function pred = predictPopulation(mass, prior, birth, c)
if isequal(birth, [])
    birthPmf = 1;
    birthMass = zeros(size(mass));
else
    birthPmf = readPmf(birth.pmf);
    validateattributes(birth.spatial, {'double'}, {'size',size(mass),'real','finite','nonnegative'});
    spatial = readPmf(birth.spatial);
    birthMass = ((0:numel(birthPmf)-1) * birthPmf) * spatial;
end
survivorMass = c.survival .* mass;
pred.mass = c.transition * survivorMass + birthMass;
alive = sum(survivorMass);
departed = sum((1 - c.survival) .* mass);
survivors = zeros(size(prior));
if alive == 0
    survivors(1) = 1;
elseif departed == 0
    survivors = prior;
else
    logTotalMass = log(alive + departed);
    logSurvival = log(alive) - logTotalMass;
    logDeparture = log(departed) - logTotalMass;
    for n = find(prior > 0).' - 1
        k = (0:n).';
        logBinom = gammaln(n+1) - gammaln(k+1) - gammaln(n-k+1);
        prob = exp(logBinom + k * logSurvival + (n-k) * logDeparture);
        survivors(k+1) = survivors(k+1) + prior(n+1) * prob;
    end
end
pred.pmf = conv(survivors, birthPmf);
pred.pmf = pred.pmf(:) / sum(pred.pmf);
end

function logL = countLikelihood(y, logK, logA, logEta, nMax)
% h(j+1) is the log coefficient of degree j in the report polynomial.
% Group repeated bins by the binomial theorem. Terms above nMax cannot
% contribute to any supported count and are never needed at lower orders.
h = -inf(nMax+1, 1);
h(1) = 0;
for b = find(y > 0).'
    next = -inf(size(h));
    for j = 0:min(y(b), nMax)
        choose = gammaln(y(b)+1) - gammaln(j+1) - gammaln(y(b)-j+1);
        coefficient = choose + logPower(logK(b), y(b)-j) + logPower(logA(b), j);
        next(j+1:end) = logAdd(next(j+1:end), coefficient + h(1:end-j));
    end
    h = next;
end
logL = -inf(size(h));
for j = 0:min(sum(y), nMax)
    n = (j:nMax).';
    falling = gammaln(n+1) - gammaln(n-j+1);
    term = falling + logPower(logEta, n-j) + h(j+1);
    logL(n+1) = logAdd(logL(n+1), term);
end
end

function value = logPower(logBase, exponent)
% An empty product is one, including at a perfect sensor or zero clutter.
value = zeros(size(exponent));
used = exponent > 0;
value(used) = exponent(used) .* logBase;
end

function result = logAdd(x, y)
peak = max(x, y);
result = peak;
finite = isfinite(peak);
result(finite) = peak(finite) + log1p(exp(-abs(x(finite)-y(finite))));
end

function result = logTotal(x)
result = -inf;
if ~isempty(x)
    peak = max(x);
    if isfinite(peak)
        result = peak + log(sum(exp(x - peak)));
    end
end
end

function v = readPmf(v)
validateattributes(v, {'double'}, {'column','nonempty','real','finite','nonnegative'});
s = sum(v);
if abs(s-1) > 64 * numel(v) * eps
    error('ch15:ProbabilityLaw', 'Probabilities must sum to one.');
end
v = v / s;
end

function checkColumns(A, rows, cols)
validateattributes(A, {'double'}, {'size',[rows,cols],'real','finite','nonnegative'});
if any(abs(sum(A, 1)-1) > 64 * rows * eps)
    error('ch15:ProbabilityMatrix', 'Every transition or response column must sum to one.');
end
end
