function [m, P] = ch07_moments(g)
%CH07_MOMENTS Return the mean and variance of a ch07_mixture.
%   The second term accounts for separation between component means.

m = sum(g.w .* g.m);
P = sum(g.w .* (g.P + (g.m - m).^2));
end
