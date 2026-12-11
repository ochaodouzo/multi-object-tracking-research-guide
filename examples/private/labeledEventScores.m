function [scores, spatial, predicted] = labeledEventScores(mass,absent,model,birth,events,parentWeight)
%LABELEDEVENTSCORES Predict label masses and score each feasible joint choice.
%   MASS(:,i) integrates to the prior existence probability of label i.
%   ABSENT(i) is its absence probability within this parent. SPATIAL stores
%   the conditional cell density for each label and event, in label order.
[cells,labels] = size(mass);
options = size(events.psi,2)+1;
local = zeros(options,labels);
spatial = zeros(cells,options*labels);
predicted = zeros(cells,labels);
for i = 1:labels
    if birth(i)
        predicted(:,i) = model.birthExistence(i)*model.birthSpatial(:,i);
        noRider = 1-model.birthExistence(i);
    elseif any(mass(:,i))
        page = min(i,size(model.transition,3));
        predicted(:,i) = model.transition(:,:,page)*(model.survival.*mass(:,i));
        noRider = absent(i) + (1-model.survival).'*mass(:,i);
    else
        local(1,i) = absent(i);
        continue
    end
    stateMass = predicted(:,i).*events.psi;
    evidence = sum(stateMass,1);
    local(:,i) = [noRider;evidence.'];
    positive = evidence>0;
    columns = (i-1)*options+1+find(positive);
    spatial(:,columns) = stateMass(:,positive)./reshape(evidence(positive),1,[]);
end
logTerms = reshape(log(local(events.indices)),size(events.maps));
scores = log(parentWeight) + events.logClutter + sum(logTerms,2);
end
