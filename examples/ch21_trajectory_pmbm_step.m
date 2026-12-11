function [post, info] = ch21_trajectory_pmbm_step(prior, model, reportBins, scope)
%CH21_TRAJECTORY_PMBM_STEP Exact finite-cell trajectory PMBM with point reports.
%   An empty prior starts before scan 1. MODEL and reportBins have the
%   same meaning as in ch19_pmbm_step. Use "all" to keep completed trips
%   or "alive" to keep only trajectories present at the current scan.
%   The first call defaults to "all". Later calls inherit the prior scope.
%   Each row of post.paths lists one trajectory. Column t holds its cell
%   at scan t or zero outside its lifetime. Mass arrays index these rows.
%   The full path grid and global associations are intended for short runs.
%
%   Granstrom et al., IEEE TAES, 2025, Theorems 1-3.
%   https://doi.org/10.1109/TAES.2024.3517576

arguments
    prior
    model (1,1) struct
    reportBins (:,1) double {mustBeInteger, mustBePositive}
    scope (1,1) string {mustBeMember(scope,["","all","alive"])} = ""
end
checkPmbmModel(model,reportBins);
cells = numel(model.birth);
if isempty(prior)
    if scope==""
        scope = "all";
    end
    prior = struct('scope',scope,'cellCount',cells,'paths',zeros(0,0), ...
        'undetected',zeros(0,1),'hypotheses',struct('weight',1,'mass',zeros(0,0)));
elseif scope==""
    scope = prior.scope;
end
if ~ismember(scope,["all","alive"]) || scope~=prior.scope || prior.cellCount~=cells
    error('ch21:IncompatiblePrior','Keep the same trajectory scope and cell grid across scans.');
end
checkPaths(prior.paths,cells,scope);
checkPmbmPrior(prior,size(prior.paths,1));
[paths,transfer,birthRows] = extendPaths(prior.paths,model,scope);
predicted = full(transfer*prior.undetected);
predicted(birthRows) = predicted(birthRows)+model.birth;
parents = prior.hypotheses([prior.hypotheses.weight]>0);
for h = 1:numel(parents)
    parents(h).mass = full(transfer*parents(h).mass);
end

% Completed trajectories generate no report. Their conditional response
% column is arbitrary because the update multiplies it by zero detection.
endpoint = paths(:,end);
alive = endpoint>0;
sensor.detection = zeros(size(endpoint));
sensor.detection(alive) = model.detection(endpoint(alive));
sensor.response = model.response(:,max(endpoint,1));
sensor.clutter = model.clutter;
[post,info] = pmbmUpdate(predicted,parents,sensor,reportBins);
post.paths = paths;
post.cellCount = cells;
post.scope = scope;
end

function [paths,transfer,birthRows] = extendPaths(previous,model,scope)
[priorSize,previousScan] = size(previous);
cells = numel(model.birth);
endpoint = zeros(priorSize,1);
if previousScan>0
    endpoint = previous(:,end);
end
live = find(endpoint>0);
% One extension for each possible next cell. Zero-probability rows keep
% the dictionary independent of the particular filter weights.
parent = repelem(live,cells,1);
destination = repmat((1:cells).',numel(live),1);
motionIndex = sub2ind([cells,cells],destination,endpoint(parent));
extendWeight = model.survival(endpoint(parent)).*model.transition(motionIndex);
kept = zeros(0,1);
stayWeight = zeros(0,1);
if scope=="all"
    kept = (1:priorSize).';
    stayWeight = ones(priorSize,1);
    stayWeight(live) = 1-model.survival(endpoint(live));
end
paths = [previous(kept,:), zeros(numel(kept),1); ...
         previous(parent,:), destination; ...
         zeros(cells,previousScan), (1:cells).'];
rows = (1:numel(kept)+numel(parent)).';
birthRows = numel(rows)+(1:cells).';
transfer = sparse(rows,[kept;parent],[stayWeight;extendWeight],size(paths,1),priorSize);
end

function checkPaths(paths,cells,scope)
validateattributes(paths,{'double'},{'2d','finite','real','integer','nonnegative','<=',cells});
if size(paths,1)==0
    return
end
occupied = paths>0;
edges = diff(double([false(size(paths,1),1),occupied,false(size(paths,1),1)]),1,2);
if any(sum(edges==1,2)~=1) || size(unique(paths,'rows'),1)~=size(paths,1)
    error('ch21:InvalidPaths','Each row must be a distinct trajectory with one contiguous lifetime.');
end
if scope=="alive" && any(~occupied(:,end))
    error('ch21:InvalidPaths','Each trajectory in an alive-only prior must reach the previous scan.');
end
end
