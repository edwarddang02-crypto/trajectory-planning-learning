function [Q0,Qopt,info,scene] = run_stomp_demo(source)
%% 采用RRT*规划得到的路径，引入场景
root = fileparts(mfilename("fullpath"));
addpath(fullfile(root,"..","RRT_star"));
scene = make_panda_scene();
data = load(fullfile(root,"data","panda_rrtstar_path.mat"));
%提取路径信息
if source=="linear"
    P = data.qRaw([1 end],:);
else
    P = data.(source);
end
%% 按关节空间长度分配步数，保留全部折点。
N = 51;  %确定可优化点数量
len = vecnorm(diff(P),2,2); %关节空间总长度
steps = ones(size(len));
for i=1:N-size(P,1)
    [~,j] = max(len./steps);
    steps(j) = steps(j)+1;
end
Q0 = interp1([0;cumsum(steps)],P,(0:N-1)'); % 重点：保留所有原有的节点，避免错过拐点

%% 优化过程
options = struct('K',32,'iterations',60,'sigma',0.25, ...
    'h',10,'smoothWeight',0.15,'smoothing',2); % stomp参数设置：每轮随机候选轨迹数量；优化迭代次数；
% 最大扰动标准差；权重差异；平滑性代价权重
previous = rng(1);
timer = tic;
[Qopt,info] = stomp(Q0,scene,options);
info.seconds = toc(timer);
rng(previous);
assert(isequal(Qopt([1 end],:),Q0([1 end],:)));

%% 评价优化效果
roughness = @(q) sum(diff(q,2,1).^2,'all');
info.roughness = [roughness(Q0),roughness(Qopt)];
fprintf('Second difference energy: %.6g -> %.6g\n',info.roughness);
info.options = options;
info.length = [sum(vecnorm(diff(Q0),2,2)),sum(vecnorm(diff(Qopt),2,2))];
fprintf('%s | valid %d -> %d | cost %.6g -> %.6g | length %.4f -> %.4f rad | %.2f s\n', ...
    source,info.initialValid,info.valid,info.history(1),info.cost,info.length(1),info.length(2),info.seconds);

%% 绘图
figure('Position',[100 100 1000 460],'Color','w','Name',"STOMP "+source);
tiledlayout(1,2);
nexttile; hold on;
show(scene.world{1});
H = gobjects(2,1);
for k=1:2
    if k==1, Q=Q0; style='b--'; else, Q=Qopt; style='r-'; end
    xyz = zeros(N,3);
    for i=1:N
        T = getTransform(scene.robot,[Q(i,:) scene.fingerPosition],scene.endEffector);
        xyz(i,:) = T(1:3,4)';
    end
    H(k) = plot3(xyz(:,1),xyz(:,2),xyz(:,3),style,'LineWidth',2);
end
axis tight; daspect([1 1 1]); grid on; view(115,24);
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
legend(H,{'初始','返回轨迹'}); title(sprintf('TCP | 边检测通过 = %d',info.valid));
nexttile; semilogy(0:numel(info.history)-1,info.history,'LineWidth',1.6);
yline(info.cost,'r--'); grid on;
xlabel('迭代次数'); ylabel('总代价'); title(source+" / STOMP");
sgtitle(sprintf('路径长度 %.3f → %.3f rad    |    二阶差分平方和 %.4g → %.4g', ...
    info.length(1),info.length(2),info.roughness(1),info.roughness(2)));
end


