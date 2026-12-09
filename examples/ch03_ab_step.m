function [corrected, innovation, predicted] = ch03_ab_step(previous, report, dt, alpha, beta)
%CH03_AB_STEP Predict and correct one-dimensional position and velocity.
%   Each column of PREVIOUS holds [position in m; velocity in m/s].
%   REPORT gives one associated position per column, DT is in seconds,
%   and ALPHA and BETA are dimensionless. All columns use the same gains.
%   The gains are left unchanged so we can also study boundary cases.

arguments
    previous (2, :) double {mustBeReal, mustBeFinite}
    report (1, :) double {mustBeReal, mustBeFinite}
    dt (1, 1) double {mustBeReal, mustBeFinite, mustBePositive}
    alpha (1, 1) double {mustBeReal, mustBeFinite}
    beta (1, 1) double {mustBeReal, mustBeFinite}
end

if size(previous, 2) ~= numel(report)
    error('ch03:ReportCount', 'Provide one position report per state column.');
end

predicted = [previous(1, :) + dt * previous(2, :); previous(2, :)];
innovation = report - predicted(1, :);
% Both state entries use the same pre-correction difference.
corrected = predicted + [alpha; beta / dt] * innovation;
end
