function Z = validateTwoTrackScan(previousP, Z, c)
%VALIDATETWOTRACKSCAN Check the shared Cartesian two-track observation model.
if isequal(Z, [])
    Z = zeros(2, 0);
end
validateattributes(Z, {'double'}, {'2d', 'nrows', 2});
validateattributes(c.F, {'double'}, {'size', [4, 4], 'real', 'finite'});
validateattributes(c.H, {'double'}, {'size', [2, 4], 'real', 'finite'});
validateattributes(c.PD, {'double'}, {'scalar', 'real', '>=', 0, '<=', 1});
validateattributes(c.clutterMean, {'double'}, {'scalar', 'real', 'finite', 'nonnegative'});
validateattributes(c.clutterBox, {'double'}, {'size', [2, 2], 'real', 'finite'});
if any(c.clutterBox(:, 1) >= c.clutterBox(:, 2))
    error('ch10:ClutterBox', 'The clutter box must have positive area.');
end
checkCovariance(c.Q, 4, false);
checkCovariance(c.R, 2, true);
for i = 1:2
    checkCovariance(previousP(:, :, i), 4, false);
end
end

function checkCovariance(C, dimension, requirePositive)
validateattributes(C, {'double'}, {'size', [dimension, dimension], 'real', 'finite'});
tolerance = 64 * eps(max(1, norm(C, 'fro')));
if norm(C - C.', 'fro') > tolerance || min(eig((C + C.') / 2)) < -tolerance
    error('ch10:Covariance', 'Covariances must be symmetric positive semidefinite.');
end
if requirePositive
    [~, flag] = chol(C);
    if flag ~= 0
        error('ch10:Covariance', 'Measurement covariance must be positive definite.');
    end
end
end
