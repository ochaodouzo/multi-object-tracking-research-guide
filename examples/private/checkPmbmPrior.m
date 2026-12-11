function checkPmbmPrior(prior, cells)
%CHECKPMBMPRIOR Check PPP and Bernoulli masses on the supplied state grid.
validateattributes(prior.undetected,{'double'},{'size',[cells,1],'real','finite','nonnegative'});
tol = 1e-12;
parents = prior.hypotheses;
for h = 1:numel(parents)
    validateattributes(parents(h).weight,{'double'},{'scalar','real','finite','nonnegative'});
    validateattributes(parents(h).mass,{'double'},{'2d','real','finite','nonnegative','nrows',cells});
    if any(sum(parents(h).mass,1)>1+tol)
        error('ch19:InvalidPrior','Track existence probabilities must be at most one.');
    end
end
if isempty(parents) || abs(sum([parents.weight])-1)>tol
    error('ch19:InvalidPrior','Global hypothesis weights must sum to one.');
end
end
