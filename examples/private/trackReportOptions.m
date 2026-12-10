function [opt, logFactor] = trackReportOptions(previous, previousP, Z, c)
%TRACKREPORTOPTIONS Predict one track and form all conditional Kalman updates.
% One prediction and one gain suffice for every report at this parent.
m = c.F * previous;
P = c.F * previousP * c.F.' + c.Q;
innovation = Z - c.H * m;
S = c.H * P * c.H.' + c.R;
L = chol(S, 'lower');
whitened = L \ innovation;
logDensity = -log(2 * pi) - sum(log(diag(L))) - 0.5 * sum(whitened.^2, 1);
logFactor = [log1p(-c.PD); log(c.PD) + logDensity.'];
K = (P * c.H.') / S;
opt.state = [m, m + K * innovation];
B = eye(4) - K * c.H;
updatedP = B * P * B.' + K * c.R * K.';
opt.covariance = cat(3, P, (updatedP + updatedP.') / 2);
end
