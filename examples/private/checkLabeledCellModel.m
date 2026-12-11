function [cells,labels,bins] = checkLabeledCellModel(m)
%CHECKLABELEDCELLMODEL Validate the shared finite-cell sensor and birth catalogue.
validateattributes(m.survival,{'double'},{'column','nonempty','real','>=',0,'<=',1});
validateattributes(m.clutter,{'double'},{'column','nonempty','real','finite','nonnegative'});
validateattributes(m.birthScan,{'double'},{'column','nonempty','real','finite','positive','integer'});
cells = numel(m.survival);
bins = numel(m.clutter);
labels = numel(m.birthScan);
validateattributes(m.detection,{'double'},{'size',[cells,1],'real','>=',0,'<=',1});
validateattributes(m.birthExistence,{'double'},{'size',[labels,1],'real','>=',0,'<=',1});
pages = size(m.transition,3);
if pages ~= 1 && pages ~= labels
    error('ch17:InvalidMotion','Supply one transition matrix or one per label.');
end
checkColumns(m.transition,[cells,cells,pages]);
checkColumns(m.response,[bins,cells]);
checkColumns(m.birthSpatial,[cells,labels]);
end

function checkColumns(matrix,expectedSize)
validateattributes(matrix,{'double'},{'size',expectedSize,'real','finite','nonnegative'});
if any(abs(sum(matrix,1)-1)>1e-12,'all')
    error('ch17:InvalidDistribution','Probability columns must sum to one.');
end
end
