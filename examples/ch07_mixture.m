function g = ch07_mixture(w, m, P)
%CH07_MIXTURE Build a scalar Gaussian mixture from weights, means and variances.
%   G.w, G.m and G.P are row vectors. Zero-weight components are discarded.
%   Use variances in squared units. The weights need not sum to one.

arguments
    w double {mustBeVector, mustBeReal, mustBeFinite, mustBeNonnegative}
    m double {mustBeVector, mustBeReal, mustBeFinite}
    P double {mustBeVector, mustBeReal, mustBeFinite, mustBePositive}
end

if numel(w) ~= numel(m) || numel(w) ~= numel(P)
    error('ch07:Size', 'Supply one mean and one variance for each weight.');
end
if ~any(w > 0)
    error('ch07:Weights', 'At least one weight must be positive.');
end

% Scale before summation so that several large finite weights can coexist.
w = w(:).' / max(w);
m = m(:).';
P = P(:).';
w = w / sum(w);
keep = w > 0;
g = struct('w', w(keep), 'm', m(keep), 'P', P(keep));
end
