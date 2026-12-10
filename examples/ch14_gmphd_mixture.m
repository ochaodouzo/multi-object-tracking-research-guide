function g = ch14_gmphd_mixture(w, m, P)
%CH14_GMPHD_MIXTURE Store a Gaussian intensity without rescaling its weights.
%   Each column of M is one state mean. P(:,:,j) is its positive definite
%   covariance. W(j) is an expected count. Zero-weight terms are dropped.
%   For an empty d-dimensional intensity use zeros(d,0) and zeros(d,d,0).

arguments
    w double {mustBeReal, mustBeFinite, mustBeNonnegative}
    m double {mustBeReal, mustBeFinite}
    P double {mustBeReal, mustBeFinite}
end
[d, terms] = size(m);
if d == 0 || ~ismatrix(m) || ~(isvector(w) || isempty(w)) || numel(w) ~= terms ...
        || ndims(P) > 3 || size(P, 1) ~= d || size(P, 2) ~= d || size(P, 3) ~= terms
    error('ch14:MixtureSize', 'Supply one weight, state column and covariance per component.');
end
w = reshape(w, 1, []);
keep = w > 0;
for j = find(keep)
    C = P(:, :, j);
    if norm(C - C.', 'fro') > 64 * d * eps(norm(C, 'fro'))
        error('ch14:Covariance', 'A component covariance must be symmetric.');
    end
    C = (C + C.') / 2;
    [~, flag] = chol(C);
    if flag ~= 0
        error('ch14:Covariance', 'A Gaussian component needs a positive definite covariance.');
    end
    P(:, :, j) = C;
end
g = struct('w', w(keep), 'm', m(:, keep), 'P', P(:, :, keep));
end
