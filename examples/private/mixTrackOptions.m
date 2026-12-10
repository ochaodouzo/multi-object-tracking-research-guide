function [state, P, spread, offset] = mixTrackOptions(opt, beta)
%MIXTRACKOPTIONS Match a no-hit prediction and conditional Kalman branches.
%   BETA is a row of probabilities conditional on the track being present.
state = opt.state * beta.';
offset = opt.state - state;
within = beta(1) * opt.covariance(:, :, 1) ...
    + sum(beta(2:end)) * opt.covariance(:, :, 2);
spread = (offset .* beta) * offset.';
total = within + spread;
P = (total + total.') / 2;
end
