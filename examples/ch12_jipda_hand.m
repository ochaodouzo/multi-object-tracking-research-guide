function hand = ch12_jipda_hand()
%CH12_JIPDA_HAND Reproduce two tentative tracks competing for one report.
c = ch09_mht_config();
c.F = eye(4);
c.Q = zeros(4);
c.R = 0.5 * eye(2);
c.PD = 0.8;
c.PS = 1;
c.clutterBox = [-2, 2; -2, 2];
c.clutterMean = 16 / (8 * pi);
d = sqrt(2 * log(2));
hand.previous = [-d, d; 0, 0; 0, 0; 0, 0];
hand.previousP = repmat(diag([0.5, 0.5, 0, 0]), 1, 1, 2);
hand.prior = [0.5; 0.5];
hand.report = [0; 0];
hand.config = c;
[hand.state, hand.P, hand.existence, hand.info] = ch12_jipda_step( ...
    hand.previous, hand.previousP, hand.prior, hand.report, c);
end
