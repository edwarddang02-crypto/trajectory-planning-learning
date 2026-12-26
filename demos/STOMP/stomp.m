function [Q,info] = stomp(Q0,scene,options)
%% 初始化轨迹与矩阵
[N,D] = size(Q0);
assert(D==7 && N>=4 && all(isfinite(Q0),'all'));
assert(scene.configValid(Q0(1,:)) && scene.configValid(Q0(end,:)));
n = N-2;
A = diff(eye(n+2),2,1)';
R = A'*A;
U = chol(R);
C = R\eye(n);
M = C./max(C,[],1)/n;
% 固定两端的平滑正则项，最小化 ||X-Y||² + lambda*||A*X+b||²。
%% 构建辅助平滑项
b = zeros(N,D);
b(1,:) = -Q0(1,:); b(2,:) = Q0(1,:);
b(end-1,:) = Q0(end,:); b(end,:) = -Q0(end,:);
lambda = options.smoothing;
filterMatrix = eye(n)+lambda*R;
scale = options.sigma/sqrt(max(diag(C)));
%% 初始化碰撞模型
box = scene.world{1};
assert(numel(scene.world)==1 && isa(box,'collisionBox') && isequal(box.Pose(1:3,1:3),eye(3)));
model.center = box.Pose(1:3,4);
model.half = [box.X;box.Y;box.Z]/2;
for j=1:D
    model.base{j} = scene.robot.Bodies{j}.Joint.JointToParentTransform;
end   %迭代过程中用球串近似机械臂 快速计算障碍物距离
Q = Q0;
w = options.smoothWeight;
%% 计算代价
[~,cost] = computeCost(Q,model,w);
history = cost;
paths = Q;
for it=1:options.iterations
    E = generateNoise(U,D,options.K,scale);
    samples = min(max(Q+E,scene.qMin),scene.qMax);
    [S,J] = computeCost(samples,model,w);
    %% 在每个时刻分别归一化，加权确定更新方向。
    S = S-min(S,[],2);
    P = exp(-options.h*S./max(max(S,[],2),eps));
    P = P./sum(P,2);
    delta = sum((samples-Q).*reshape(P,N,1,[]),3);
    %% 利用M矩阵更新轨迹
    candidate = Q;
    candidate(2:end-1,:) = Q(2:end-1,:)+M*delta(2:end-1,:);
    candidate(2:end-1,:) = filterMatrix\(candidate(2:end-1,:)-lambda*A'*b);
    candidate = min(max(candidate,scene.qMin),scene.qMax);
    [~,newCost] = computeCost(candidate,model,w);
    [best,k] = min(J);
    if newCost>=cost && best<cost
        candidate = samples(:,:,k);
        newCost = best;
    end
    % 加权更新停滞时允许选择更好的整条样本。
    if newCost<cost
        Q = candidate;
        cost = newCost;
        paths(:,:,end+1) = Q;
    else
        scale = 0.85*scale; %减小下一轮扰动强度
    end
    history(end+1) = cost;
end
% 用原始场景复核每条边，失败时回退至代价最低的已验证轨迹。
info.initialValid = validPath(Q0,scene);
info.valid = false;
for k=size(paths,3):-1:1
    if validPath(paths(:,:,k),scene)
        Q = paths(:,:,k);
        info.valid = true;
        break
    end
end
info.history = history;
[~,info.cost] = computeCost(Q,model,w);
if ~info.valid
    warning('未找到通过边检测的轨迹，返回值仅供诊断。');
end
end

function ok = validPath(Q,scene)
ok = false;
for i=2:size(Q,1)
    if ~scene.edgeValid(Q(i-1,:),Q(i,:)), return; end
end
ok = true;
end

