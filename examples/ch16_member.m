function [lab, figures] = ch16_member(outputDir, trials)
%CH16_MEMBER Compare MeMBer and CBMeMBer with exact two-candidate Bayes.
%   LAB = ch16_member() returns a hand calculation, a detection sweep and
%   200 paired ten-scan trials. Use ch16_member("",4) for a quick run.
%   Request a second output to plot, or supply a directory to export.
%   Requires base MATLAB. The random stream is private to the experiment.

arguments
    outputDir (1,1) string = ""
    trials (1,1) double {mustBeInteger, mustBePositive, mustBeFinite} = 200
end
model = struct('survival',ones(2,1),'transition',eye(2),'detection',[0.5;0.5], ...
    'response',[0.75,0.25;0.25,0.75],'clutter',[0.125;0.125]);
prior = struct('r',0.5,'spatial',[0.5;0.5]);
joint = [0.5;0.25;0.25] * [1,0,0];
y = [1;0];
[~,pmf,mass] = ch16_exact_two(joint,y,model);
[original,infoM] = ch16_member_step(prior,[],y,model,"MeMBer");
[balanced,infoCB] = ch16_member_step(prior,[],y,model,"CBMeMBer");
lab.hand = struct('prior',prior,'model',model,'reports',y,'exactPmf',pmf, ...
    'exactMass',mass,'original',original,'balanced',balanced,'infoM',infoM,'infoCB',infoCB);
sweep.detection = (0:0.05:1).';
sweep.count = zeros(numel(sweep.detection),3);
sweep.two = zeros(size(sweep.count));
for k = 1:numel(sweep.detection)
    model.detection(:) = sweep.detection(k);
    [~,~,exact] = ch16_exact_two(joint,y,model);
    m = ch16_member_step(prior,[],y,model,"MeMBer");
    cb = ch16_member_step(prior,[],y,model,"CBMeMBer");
    sweep.count(k,:) = [sum(exact),sum(m.r),sum(cb.r)];
    sweep.two(k,:) = [0,sum(m.pmf(3:end)),sum(cb.pmf(3:end))];
end
lab.sweep = sweep;
lab.rides = rideStudy(trials);
if nargout ~= 1 || strlength(outputDir) > 0
    figures = ch16_member_figures(lab,outputDir);
end
end

function ride = rideStudy(trials)
scans = 10;
initial = struct('r',[0.8;0.55],'spatial',[0.85,0.20;0.15,0.80]);
model = struct('transition',[0.82,0.16;0.18,0.84],'survival',[0.98;0.95], ...
    'detection',[0.89;0.76],'response',[0.90,0.16;0.10,0.84],'clutter',[0.12;0.08]);
slots = [1-initial.r.'; initial.spatial .* initial.r.'];
seed = 2009;
stream = RandStream('mt19937ar','Seed',seed);
truth = zeros(2,scans,trials);
reports = zeros(2,scans,trials);
mass = zeros(2,scans,trials,3);
aboveTwo = zeros(scans,trials,3);
tv = zeros(scans,trials,3);
for t = 1:trials
    [truth(:,:,t),reports(:,:,t)] = drawRide(stream,initial,model,scans);
    joint = slots(:,1)*slots(:,2).';
    m = initial;
    cb = initial;
    for k = 1:scans
        y = reports(:,k,t);
        [joint,exact,mass(:,k,t,1)] = ch16_exact_two(joint,y,model);
        m = ch16_member_step(m,[],y,model,"MeMBer");
        cb = ch16_member_step(cb,[],y,model,"CBMeMBer");
        mass(:,k,t,2) = m.mass;
        mass(:,k,t,3) = cb.mass;
        laws = {m.pmf,cb.pmf};
        for j = 1:numel(laws)
            p = laws{j};
            padded = zeros(max(3,numel(p)),1);
            padded(1:numel(p)) = p;
            aboveTwo(k,t,j+1) = sum(padded(4:end));
            tv(k,t,j+1) = (sum(abs(padded(1:3)-exact)) + aboveTwo(k,t,j+1)) / 2;
        end
    end
end
trueCount = reshape(sum(truth,1),scans,trials);
count = reshape(sum(mass,1),scans,trials,3);
error = count - trueCount;
method = ["Exact Bayes";"MeMBer";"CBMeMBer"];
countBias = reshape(mean(error,[1,2]),[],1);
countRMSE = reshape(sqrt(mean(error.^2,[1,2])),[],1);
cellRMSE = reshape(sqrt(mean((mass-truth).^2,[1,2,3])),[],1);
meanCountTV = reshape(mean(tv,[1,2]),[],1);
meanAboveTwo = reshape(mean(aboveTwo,[1,2]),[],1);
ride.summary = table(method,countBias,countRMSE,cellRMSE,meanCountTV,meanAboveTwo);
ride.count = count;
ride.trueCount = trueCount;
ride.reports = reports;
ride.tvByScan = reshape(mean(tv,2),scans,3);
ride.seed = seed;
ride.trials = trials;
end

function [truth,reports] = drawRide(stream,initial,model,scans)
% Sample the physical riders. Only the binned scan reaches the filters.
present = rand(stream,2,1) < initial.r;
cellIndex = 1 + (rand(stream,2,1) >= initial.spatial(1,:).');
cellIndex = cellIndex(present);
truth = zeros(2,scans);
reports = zeros(2,scans);
for k = 1:scans
    cellIndex = cellIndex(rand(stream,numel(cellIndex),1) < model.survival(cellIndex));
    cellIndex = 1 + (rand(stream,numel(cellIndex),1) >= reshape(model.transition(1,cellIndex),[],1));
    truth(:,k) = [nnz(cellIndex==1);nnz(cellIndex==2)];
    hits = cellIndex(rand(stream,numel(cellIndex),1) < model.detection(cellIndex));
    sensorBin = 1 + (rand(stream,numel(hits),1) >= reshape(model.response(1,hits),[],1));
    reports(:,k) = [nnz(sensorBin==1);nnz(sensorBin==2)];
    for b = 1:2
        % Exponential arrival times give the Poisson clutter count in a bin.
        arrival = -log(rand(stream));
        while arrival <= model.clutter(b)
            reports(b,k) = reports(b,k) + 1;
            arrival = arrival - log(rand(stream));
        end
    end
end
end
