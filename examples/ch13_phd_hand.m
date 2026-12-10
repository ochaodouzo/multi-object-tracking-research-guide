function hand = ch13_phd_hand()
%CH13_PHD_HAND Compare one and two left-bin reports from the same prediction.
model.transition = [0.75, 0; 0.25, 1];
model.survival = [0.8; 0.8];
model.detection = [0.8; 0.8];
model.response = [0.75, 0.25; 0.25, 0.75];
model.clutter = [0.1; 0.2];
hand.model = model;
hand.previous = [1; 0.25];
hand.birth = [0.4; 0.1];
hand.reportCounts = [1; 0];
[hand.mass, hand.info] = ch13_phd_step(hand.previous, hand.birth, hand.reportCounts, model);
hand.twoReports = ch13_phd_step(hand.previous, hand.birth, [2; 0], model);
end
