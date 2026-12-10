function h = ch09_mht_hand()
%CH09_MHT_HAND Reproduce the full two-scan tree from Chapter 9.
%   The row order in each scan is longitudinal and lateral position.
%   With perfect detection and zero clutter there are four possible leaves.

c = ch09_mht_config();
c.PD = 1;
c.clutterMean = 0;
c.Q = zeros(4);
initial = [-1.1, 1.1; 0, 0; 1, -1; 0, 0];
P = [eye(2), -0.5 * eye(2); -0.5 * eye(2), eye(2)];
h.reports = {[-0.5, 0.5; 0, 0]; [-2, 2; 0, 0]};
h.full = ch09_mht_track(h.reports, initial, P, c, 4, 0);
h.gnn = ch09_mht_track(h.reports, initial, P, c, 1, 0);
% Columns show A's report (left=1, right=2) at each scan; B takes the other.
h.path = [h.full.assignment{1}(h.full.parent{2}, 1), h.full.assignment{2}(:, 1)];
h.leaves = table(h.path(:, 1), h.path(:, 2), h.full.weight{2}, ...
    'VariableNames', {'firstReportA', 'secondReportA', 'probability'});
h.firstGivenBoth = accumarray(h.path(:, 1), h.full.weight{2}, [2, 1]);
end
