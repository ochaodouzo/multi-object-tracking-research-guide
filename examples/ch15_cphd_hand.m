function hand = ch15_cphd_hand()
%CH15_CPHD_HAND One possible survivor, one possible birth and a left-bin report.
hand.previous = struct('mass', [0.5; 0.5], 'pmf', [0; 1]);
hand.birth = struct('pmf', [0.5; 0.5], 'spatial', [0.5; 0.5]);
hand.model = struct('transition', eye(2), 'survival', [0.5; 0.5], ...
    'detection', [0.5; 0.5], 'response', [0.75, 0.25; 0.25, 0.75], 'clutter', [0.25; 0.25]);
hand.reports = [1; 0];
[hand.post, hand.info] = ch15_cphd_step(hand.previous, hand.birth, hand.reports, hand.model);
end
