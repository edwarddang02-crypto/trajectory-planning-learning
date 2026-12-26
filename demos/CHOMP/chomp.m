function [Q,info] = chomp(Q0,scene,options)
% 离散 CHOMP：与 STOMP 共用球串代价，按加速度度量做协变梯度下降。
[N,D] = size(Q0);
assert(D==7 && N>=4 && all(isfinite(Q0),'all'));
assert(scene.configValid(Q0(1,:)) && scene.configValid(Q0(end,:)));
box = scene.world{1};
assert(numel(scene.world)==1 && isa(box,'collisionBox') && isequal(box.Pose(1:3,1:3),eye(3)));
model.center = box.Pose(1:3,4);
model.half = [box.X;box.Y;box.Z]/2;
for j=1:D
    model.base{j} = scene.robot.Bodies{j}.Joint.JointToParentTransform;
end

% 固定首尾，复制边界的差分规则与 computeCost 一致。
idx = 2:N-1;
A = diff(eye(N),2,1)';
metric = A'*A + options.damping*eye(N-2);
w = options.smoothWeight;
Q = Q0;
[~,cost] = computeCost(Q,model,w);
history = cost;
paths = Q;
h = 1e-5;
offset = reshape(h*[eye(D);-eye(D)]',1,D,2*D);
for it=1:options.iterations
    % 每个时刻的障碍物代价独立，一次批量计算所有关节的中心差分。
    c = collisionCOst(Q+offset,model);
    gObs = (c(:,1:D)-c(:,D+1:end))/(2*h);
    acc = diff(Q([1 1:end end],:),2,1);
    grad = gObs(idx,:) + w*A'*acc;
    direction = -(metric\grad);
    % 限制单次关节变化，再回溯到满足充分下降的步长。
    alpha = min(1/w,options.maxStep/max(abs(direction),[],'all'));
    accepted = false;
    for trial=1:16
        Y = Q;
        Y(idx,:) = min(scene.qMax,max(scene.qMin,Q(idx,:)+alpha*direction));
        slope = sum(grad.*(Y(idx,:)-Q(idx,:)),'all');
        [~,value] = computeCost(Y,model,w);
        if slope<0 && value<=cost+1e-4*slope && value<cost
            accepted = true;
            break
        end
        alpha = alpha/2;
    end
    if ~accepted, break; end
    Q = Y;
    cost = value;
    paths(:,:,end+1) = Q;
    history(end+1) = cost;
end

% 按代价从低到高复核，保留通过原场景逐边检查的解。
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
