function density = ch07_density(g, x)
%CH07_DENSITY Evaluate a scalar Gaussian mixture on a row of positions.
%   Each row of the temporary array corresponds to one component.

arguments
    g (1, 1) struct
    x (1, :) double {mustBeReal, mustBeFinite}
end

scaled = (x - g.m.') ./ sqrt(g.P.');
coefficients = g.w ./ sqrt(2 * pi * g.P);
density = sum(coefficients.' .* exp(-0.5 * scaled.^2), 1);
end
