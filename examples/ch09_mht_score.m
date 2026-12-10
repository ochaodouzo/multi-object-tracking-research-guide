function s = ch09_mht_score(estimate, truth, time, crossingTime, minSeparation)
%CH09_MHT_SCORE Count pair exchanges from the last clear pre-crossing scan.
%   ESTIMATE and TRUTH each have two labelled state columns per scan. Match
%   their positions by the smaller sum of squared distances. Carry the last
%   match across ties. Score clear scans at/after the crossing. The known
%   initial identity is the reference if there is no clear earlier scan.

arguments
    estimate (4, 2, :) double {mustBeReal, mustBeFinite}
    truth (4, 2, :) double {mustBeReal, mustBeFinite}
    time (:, 1) double {mustBeReal, mustBeFinite}
    crossingTime (1, 1) double {mustBeReal, mustBeFinite}
    minSeparation (1, 1) double {mustBeFinite, mustBeNonnegative}
end

n = numel(time);
if size(estimate, 3) ~= n || size(truth, 3) ~= n || any(diff(time) <= 0)
    error('ch09:ScoreTime', 'Supply matching arrays and strictly increasing scan times.');
end
s.clear = reshape(vecnorm(truth(1:2, 1, :) - truth(1:2, 2, :), 2, 1), [], 1) ...
    >= minSeparation;
s.reversed = NaN(n, 1);
s.exchanges = 0;
previous = false;
for k = 1:n
    if ~s.clear(k)
        continue
    end
    ref = truth(1:2, :, k);
    pos = estimate(1:2, :, k);
    direct = sum((pos - ref).^2, 'all');
    swapped = sum((pos - ref(:, [2, 1])).^2, 'all');
    current = previous;
    if direct ~= swapped
        current = swapped < direct;
    end
    s.reversed(k) = current;
    if time(k) >= crossingTime
        s.exchanges = s.exchanges + (current ~= previous);
    end
    previous = current;
end
last = find(s.clear & time >= crossingTime, 1, 'last');
s.finalReversed = NaN;
if ~isempty(last)
    s.finalReversed = s.reversed(last);
end
end
