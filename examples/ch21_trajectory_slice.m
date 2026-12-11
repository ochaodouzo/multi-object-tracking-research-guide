function targets = ch21_trajectory_slice(post, scan)
%CH21_TRAJECTORY_SLICE Marginal PMBM of the target cells at one time.
%   Defaults to the last scan. With an all-trajectories posterior this
%   includes every trip present at the requested time. With an alive-only
%   posterior, earlier slices include only trips still alive at the end.
%   Output uses the state representation of ch19_pmbm_step.

arguments
    post (1,1) struct
    scan (1,1) double {mustBeInteger, mustBePositive} = size(post.paths,2)
end
if scan>size(post.paths,2)
    error('ch21:InvalidScan','The requested scan lies outside the stored interval.');
end
cellAtScan = post.paths(:,scan);
active = find(cellAtScan>0);
selector = sparse(cellAtScan(active),active,ones(numel(active),1),post.cellCount,size(post.paths,1));
targets.undetected = full(selector*post.undetected);
targets.hypotheses = post.hypotheses;
for h = 1:numel(targets.hypotheses)
    targets.hypotheses(h).mass = full(selector*post.hypotheses(h).mass);
end
end
