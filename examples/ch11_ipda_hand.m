function hand = ch11_ipda_hand()
%CH11_IPDA_HAND Reproduce the three explanations for one in-gate report.
c = ch08_pdaf_config();
c.F = eye(4);
c.Q = zeros(4);
c.R = 0.5 * eye(2);
c.PD = 0.8;
c.PG = 0.9;
c.PS = 1;
c.lambda = 1 / (8 * pi);
hand.report = [sqrt(2 * log(2)); 0];
hand.priorExistence = 0.5;
priorP = diag([0.5, 0.5, 0, 0]);
[hand.state, hand.P, hand.existence, hand.info] = ch11_ipda_step( ...
    zeros(4, 1), priorP, hand.priorExistence, hand.report, c);
end
