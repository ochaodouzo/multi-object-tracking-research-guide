function checkPmbmModel(model, bins)
%CHECKPMBMMODEL Validate the cell motion, births, sensor and report bins.
cells = numel(model.birth);
nBins = numel(model.clutter);
for name = ["survival","detection"]
    validateattributes(model.(name),{'double'},{'size',[cells,1],'real','finite','>=',0,'<=',1});
end
validateattributes(model.birth,{'double'},{'size',[cells,1],'nonempty','real','finite','nonnegative'});
validateattributes(model.clutter,{'double'},{'size',[nBins,1],'nonempty','real','finite','nonnegative'});
validateattributes(model.response,{'double'},{'size',[nBins,cells],'real','finite','nonnegative'});
validateattributes(model.transition,{'double'},{'size',[cells,cells],'real','finite','nonnegative'});
tol = 1e-12;
if any(abs(sum(model.response,1)-1)>tol) || any(abs(sum(model.transition,1)-1)>tol) || any(bins>nBins)
    error('ch19:InvalidModel','Check column probabilities and report-bin indices.');
end
end
