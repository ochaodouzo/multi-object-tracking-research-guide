function events = labeledScanEvents(reportBins,model,possible)
%LABELEDSCANEVENTS Enumerate exclusive report assignments for one scan.
%   In MAPS, -1 means absent, 0 means missed, and positive indices name
%   individual reports. Repeated bin indices denote distinct reports.
labels = numel(possible);
bins = numel(model.clutter);
if any(reportBins>bins)
    error('ch17:InvalidBin','A report lies outside the sensor bins.');
end
maps = associationMaps(labels,numel(reportBins),possible);
% Multiply clutter intensities for unused reports. This also handles a
% clutter-free bin without dividing target likelihoods by zero.
logClutter = zeros(size(maps,1),1);
for j = 1:numel(reportBins)
    unused = ~any(maps == j,2);
    logClutter(unused) = logClutter(unused) + log(model.clutter(reportBins(j)));
end
available = isfinite(logClutter);
maps = maps(available,:);
logClutter = logClutter(available);
options = numel(reportBins) + 2;
indices = maps + 2 + (0:labels-1)*options;
psi = [1-model.detection, model.detection .* model.response(reportBins,:).'];
events.maps = maps;
events.indices = indices;
events.psi = psi;
events.logClutter = logClutter;
multiplicity = accumarray(reportBins,ones(size(reportBins)),[bins,1]);
events.logBinFactor = -sum(model.clutter) - sum(gammaln(multiplicity+1));
end

function maps = associationMaps(labels,reports,possible)
% Positive indices are exclusive. Absence and a miss can repeat freely.
maps = -ones(1,labels);
for i = find(possible).'
    blocks = cell(reports+2,1);
    for choice = -1:reports
        choices = maps;
        if choice > 0
            choices = maps(~any(maps==choice,2),:);
        end
        choices(:,i) = choice;
        blocks{choice+2} = choices;
    end
    maps = vertcat(blocks{:});
end
end
