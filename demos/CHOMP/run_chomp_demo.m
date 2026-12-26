function [Q0,Qopt,info,scene] = run_chomp_demo(source,plotResult)
if nargin<2, plotResult = true; end
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'..','RRT_star'),fullfile(root,'..','STOMP'));
scene = make_panda_scene();
data = load(fullfile(root,'..','STOMP','data','panda_rrtstar_path.mat'));
if source=="linear"
    P = data.qRaw([1 end],:);
else
    P = data.(source);
end
% 同 run_stomp_demo，保留路径折点。
N = 51;
len = vecnorm(diff(P),2,2);
steps = ones(size(len));
for i=1:N-size(P,1)
    [~,j] = max(len./steps);
    steps(j) = steps(j)+1;
end
Q0 = interp1([0;cumsum(steps)],P,(0:N-1)');
options = struct('iterations',60,'smoothWeight',0.15,'damping',0.001,'maxStep',0.15);
timer = tic;
[Qopt,info] = chomp(Q0,scene,options);
info.seconds = toc(timer);
info.options = options;
assert(isequal(Q0([1 end],:),Qopt([1 end],:)));
info.length = [sum(vecnorm(diff(Q0),2,2)),sum(vecnorm(diff(Qopt),2,2))];
info.roughness = [sum(diff(Q0,2).^2,'all'),sum(diff(Qopt,2).^2,'all')];
fprintf('CHOMP %s | valid %d -> %d | iterations %d | cost %.6g -> %.6g | length %.4f -> %.4f | roughness %.6g | %.2f s\n', ...
    source,info.initialValid,info.valid,numel(info.history)-1,info.history(1),info.cost,info.length,info.roughness(end),info.seconds);
if plotResult
    plot_chomp(scene,{Q0,Qopt},["初始","CHOMP"],info,source);
end
end
