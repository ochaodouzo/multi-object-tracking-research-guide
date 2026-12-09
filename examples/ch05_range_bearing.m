function [report, H] = ch05_range_bearing(state)
%CH05_RANGE_BEARING Predict range in meters and bearing in radians.
%   STATE is [px; py; vx; vy]. The sensor is at the origin. Bearing is
%   counterclockwise from +x. H maps small state errors to report errors.

arguments
    state double {mustBeReal, mustBeFinite}
end

if ~isequal(size(state), [4, 1])
    error('ch05:StateSize', 'Supply a single column [px; py; vx; vy].');
end
x = state(1);
y = state(2);
r = hypot(x, y);
if r == 0
    error('ch05:Origin', 'Bearing and its Jacobian are undefined at the sensor.');
end

report = [r; atan2(y, x)];
if nargout > 1
    radial = [x, y] / r;
    tangent = [-radial(2), radial(1)];
    H = [radial, 0, 0; tangent / r, 0, 0];
end
end
