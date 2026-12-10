function [mass, info] = ch13_phd_step(previous, birth, reportCounts, model)
%CH13_PHD_STEP Predict and update expected rider counts in spatial cells.
%   PREVIOUS and BIRTH are column vectors of expected counts, in riders per
%   cell. REPORTCOUNTS(b) is the number of reports in sensor bin b. Use []
%   for a scan with no reports. The number of report bins may differ from
%   the number of state cells.
%   TRANSITION(i,j) is the destination probability given survival in j.
%   RESPONSE(b,i) is the report-bin probability given detection in i.
%   SURVIVAL and DETECTION are state-cell columns. CLUTTER is a column
%   of Poisson mean counts per report bin per scan. All are MODEL fields
%   with lower-case names. The update uses the Poisson predicted-population
%   approximation and retains the first moment.

arguments
    previous (:, 1) double {mustBeReal, mustBeFinite, mustBeNonnegative, mustBeNonempty}
    birth (:, 1) double {mustBeReal, mustBeFinite, mustBeNonnegative}
    reportCounts double {mustBeReal, mustBeFinite, mustBeNonnegative, mustBeInteger}
    model (1, 1) struct
end
n = numel(previous);
validateattributes(birth, {'double'}, {'numel', n});
validateattributes(model.clutter, {'double'}, {'column', 'nonempty', 'real', 'finite', 'nonnegative'});
bins = numel(model.clutter);
if isequal(reportCounts, [])
    reportCounts = zeros(bins, 1);
end
validateattributes(reportCounts, {'double'}, {'size', [bins, 1]});
validateattributes(model.survival, {'double'}, {'size', [n, 1], 'real', '>=', 0, '<=', 1});
validateattributes(model.detection, {'double'}, {'size', [n, 1], 'real', '>=', 0, '<=', 1});
checkColumns(model.transition, n, n);
checkColumns(model.response, bins, n);

survivors = model.transition * (model.survival .* previous);
predicted = survivors + birth;
missed = (1 - model.detection) .* predicted;
targetRate = model.response .* (model.detection .* predicted).';
reportRate = model.clutter + sum(targetRate, 2);
if any(~isfinite(predicted)) || any(~isfinite(reportRate))
    error('ch13:RateOverflow', 'A predicted cell count or report rate exceeds the numeric range.');
end
supported = reportRate > 0;
if any(reportCounts(~supported) > 0)
    error('ch13:ImpossibleScan', 'An occupied report bin has zero target and clutter rate.');
end
% Each row gives the contributions from one report in that sensor bin.
cellGivenReport = zeros(bins, n);
cellGivenReport(supported, :) = targetRate(supported, :) ./ reportRate(supported);
fromReports = cellGivenReport.' * reportCounts;
mass = missed + fromReports;

if nargout > 1
    info.survivors = survivors;
    info.predicted = predicted;
    info.missed = missed;
    info.fromReports = fromReports;
    info.reportRate = reportRate;
    info.cellGivenReport = cellGivenReport;
    info.clutterGivenReport = zeros(bins, 1);
    info.clutterGivenReport(supported) = model.clutter(supported) ./ reportRate(supported);
end
end

function checkColumns(values, rows, columns)
validateattributes(values, {'double'}, {'size', [rows, columns], 'real', 'finite', 'nonnegative'});
if any(abs(sum(values, 1) - 1) > 32 * rows * eps)
    error('ch13:ProbabilityMatrix', 'Each transition or response column must sum to one.');
end
end
