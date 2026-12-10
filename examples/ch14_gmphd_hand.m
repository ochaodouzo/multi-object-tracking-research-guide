function hand = ch14_gmphd_hand()
%CH14_GMPHD_HAND Update a survivor and a birth component with one report.
%   The clutter intensity is chosen so that all three source shares are
%   simple fractions. The Gaussian position in each component is in metres.

c = struct('F', 1, 'Q', 0.25, 'H', 1, 'R', 1, 'pS', 0.8, 'pD', 0.75);
hand.previous = ch14_gmphd_mixture(1, 0, 0.75);
hand.birth = ch14_gmphd_mixture(0.4, 2, 1);
hand.z = 1;
hand.q = exp(-0.25) / sqrt(4*pi);
hand.clutter = 0.3 * hand.q;
hand.model = c;
[hand.post, hand.info] = ch14_gmphd_step(hand.previous, hand.birth, hand.z, c, hand.clutter);
end
