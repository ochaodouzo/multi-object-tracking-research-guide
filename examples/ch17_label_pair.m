function joint = ch17_label_pair(hypotheses, labels)
%CH17_LABEL_PAIR Return the joint state law of two distinct labels.
%   Rows refer to labels(1), columns to labels(2). Index 1 means absent.
%   Marginalizing the other labels is exact for this mixture of products.

arguments
    hypotheses (:,1) struct
    labels (1,2) double {mustBeReal, mustBeFinite, mustBePositive, mustBeInteger} = [1,2]
end
if isempty(hypotheses) || labels(1)==labels(2) || max(labels)>size(hypotheses(1).spatial,2)
    error('ch17:InvalidPair','Select two distinct catalogued labels from a nonempty posterior.');
end
cells = size(hypotheses(1).spatial,1);
joint = zeros(cells+1);
for h = 1:numel(hypotheses)
    probabilities = hypotheses(h).spatial(:,labels);
    slots = [~any(probabilities,1); probabilities];
    joint = joint + hypotheses(h).weight * (slots(:,1)*slots(:,2).');
end
end
