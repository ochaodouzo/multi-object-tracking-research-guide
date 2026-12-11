function stats = ch19_pmbm_counts(post, maxShown)
%CH19_PMBM_COUNTS Count distribution of the PPP plus a Bernoulli mixture.
%   pmf(k+1) is P(N=k) up to maxShown. tail is the remaining probability.
%   finitePmf is the entire count law of the Bernoulli mixture alone.

arguments
    post (1,1) struct
    maxShown (1,1) double {mustBeNonnegative, mustBeInteger} = 8
end
parents = post.hypotheses;
nTracks = arrayfun(@(h) size(h.mass,2),parents);
finite = zeros(1,max(nTracks)+1);
for h = 1:numel(parents)
    coefficients = 1;
    for r = min(1,sum(parents(h).mass,1))
        coefficients = conv(coefficients,[1-r,r]);
    end
    idx = 1:numel(coefficients);
    finite(idx) = finite(idx) + parents(h).weight*coefficients;
end
lambda = sum(post.undetected);
n = 0:maxShown;
poisson = zeros(size(n));
if lambda==0
    poisson(1) = 1;
else
    poisson = exp(-lambda+n*log(lambda)-gammaln(n+1));
end
total = conv(poisson,finite);
stats.pmf = total(1:maxShown+1);
stats.tail = max(0,1-sum(stats.pmf));
stats.finitePmf = finite;
stats.mean = lambda + (0:numel(finite)-1)*finite.';
stats.occupied = -expm1(-lambda+log(finite(1)));
end
