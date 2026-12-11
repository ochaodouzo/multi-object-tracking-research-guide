function ref = ch21_two_rider_reference(model, scans)
%CH21_TWO_RIDER_REFERENCE Direct Bayes on complete pairs of finite-cell paths.
%   Scan 1 has two known riders, one in each cell. SCANS is a cell array
%   of report-bin lists from scan 2 onward. There are no further births.
%   This small reference uses no PMBM hypotheses or recursive track update.

arguments
    model (1,1) struct
    scans cell
end
checkPmbmModel(model,zeros(0,1));
if numel(model.birth)~=2 || any(model.birth~=0)
    error('ch21:ReferenceModel','Use two cells, known starting riders and zero later births.');
end
steps = numel(scans)+1;
[ref.leftPaths,leftPrior] = pathPrior(1,steps,model);
[ref.rightPaths,rightPrior] = pathPrior(2,steps,model);
mass = leftPrior*rightPrior.';
for k = 2:steps
    likelihood = countLikelihood(model,scans{k-1});
    leftCell = ref.leftPaths(:,k)+1;
    rightCell = ref.rightPaths(:,k)+1;
    mass = mass.*likelihood(leftCell,rightCell);
end
evidence = sum(mass,'all');
if evidence==0
    error('ch21:ImpossibleReference','The observed counts have zero probability.');
end
ref.joint = mass/evidence;
ref.logEvidence = log(evidence);
end

function [paths,probability] = pathPrior(start,steps,m)
% Enumerate each possible last scan and every cell sequence up to that scan.
rows = cell(steps,1);
weights = cell(steps,1);
for last = 1:steps
    codes = (0:2^(last-1)-1).';
    pathsAtEnd = zeros(numel(codes),steps);
    pathsAtEnd(:,1) = start;
    prob = ones(size(codes));
    for k = 2:last
        a = pathsAtEnd(:,k-1);
        b = 1+mod(floor(codes/2^(k-2)),2);
        prob = prob.*m.survival(a).*m.transition(sub2ind([2,2],b,a));
        pathsAtEnd(:,k) = b;
    end
    if last<steps
        prob = prob.*(1-m.survival(pathsAtEnd(:,last)));
    end
    rows{last} = pathsAtEnd;
    weights{last} = prob;
end
paths = vertcat(rows{:});
probability = vertcat(weights{:});
end

function likelihood = countLikelihood(model,reports)
% Column 1 denotes a rider no longer present. Row 1 is no target report.
bins = numel(model.clutter);
reports = reports(:);
validateattributes(reports,{'double'},{'real','finite','integer','>=',1,'<=',bins});
observed = accumarray(reports,ones(size(reports)),[bins,1]);
emission = [1, 1-model.detection.'; zeros(bins,1),model.response.*model.detection.'];
increment = [zeros(bins,1),eye(bins)];
likelihood = zeros(3);
for a = 1:bins+1
    for b = 1:bins+1
        clutterCount = observed-increment(:,a)-increment(:,b);
        if all(clutterCount>=0)
            clutterProb = prod(exp(-model.clutter).*model.clutter.^clutterCount./factorial(clutterCount));
            likelihood = likelihood + clutterProb*emission(a,:).'*emission(b,:);
        end
    end
end
end
