function h = ch10_jpdaf_hand()
%CH10_JPDAF_HAND Reproduce the seven events and the two marginal updates.
%   The likelihood ratio for a near report is four. For a far report it is
%   one. Dropping the common all-clutter factor gives small integer scores.

c = ch09_mht_config();
c.Q = zeros(4);
c.R = 0.5 * eye(2);
c.PD = 0.8;
c.clutterBox = [-2, 2; -2, 2];
c.clutterMean = prod(diff(c.clutterBox, 1, 2)) / (2 * pi);
d = sqrt(log(2));
initial = [-d, d; 0, 0; 0, 0; 0, 0];
prior = repmat(diag([0.5, 0.5, 0, 0]), 1, 1, 2);
h.reports = initial(1:2, :);
[h.state, h.P, h.info] = ch10_jpdaf_step(initial, prior, h.reports, c);
h.d = d;
p = h.info.eventProbability;
null = all(h.info.pairs == 0, 2);
h.events = array2table([h.info.pairs, p / p(null), p], ...
    'VariableNames', {'reportA', 'reportB', 'relativeScore', 'probability'});
end
