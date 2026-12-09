function [corrected, innovation, residual] = ch02_correct(predicted, measured, gain)
%CH02_CORRECT Correct a position using a fixed fraction of the innovation.
%   All positions use the same coordinate and unit. GAIN is dimensionless.
%   Compatible arrays let one calculation cover several gains and trials.
%   This scalar example leaves the assumed velocity unchanged.

innovation = measured - predicted;
corrected = predicted + gain .* innovation;
residual = measured - corrected;
end
