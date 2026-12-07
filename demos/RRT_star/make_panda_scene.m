function scene = make_panda_scene()
% 创建规划与轨迹演示共同使用的 Panda 场景。
robot = loadrobot("frankaEmikaPanda","DataFormat","row");  %规定统一用一行来表示一个关节配置

%% 添加工具参考坐标系（TCP） 
tcpBody = rigidBody("demo_tcp");
tcpJoint = rigidBodyJoint("demo_tcp_joint","fixed");
setFixedTransform(tcpJoint, trvec2tform([0,0,0.10]));

tcpBody.Joint = tcpJoint;
addBody(robot,tcpBody,"panda_hand");
qReference = [0, -pi/4, 0, -3*pi/4, 0, pi/2, pi/4]; 
fingerPosition = [0.02, 0.02];
endEffector = "demo_tcp";

%% 运动学求解
% 位置，单位：m
pStart = [0.50, -0.30, 0.40];
pGoal  = [0.50,  0.30, 0.40];

% 朝向，单位：rad
% 使用ZYX欧拉角，数组顺序为 [yaw, pitch, roll]
eulStart = [0, 0, pi];
eulGoal  = [0, 0, pi];

% 构造完整位姿：平移矩阵 × 旋转矩阵
TStartDesired = trvec2tform(pStart) * ...
                eul2tform(eulStart, "ZYX");

TGoal = trvec2tform(pGoal) * ...
        eul2tform(eulGoal, "ZYX");

pObject = pGoal - [0,0,0.08]; %小球中心位置
objectRadius = 0.025;

%% 读取七个机械臂关节的限位
jointLimits = zeros(7, 2);

for i = 1:7
    jointLimits(i, :) = robot.Bodies{i}.Joint.PositionLimits;
end

qMin = jointLimits(:, 1)';
qMax = jointLimits(:, 2)';

%% 障碍物与环境设置
obstacle = collisionBox(0.20, 0.18, 0.60);
obstacle.Pose = trvec2tform([0.50, 0, 0.30]);

world = {obstacle};

% 沿用自碰撞跳过规则
skipPairs = cell(robot.NumBodies + 1, 2);

for i = 1:robot.NumBodies
    body = robot.Bodies{i};

    skipPairs{i, 1} = body.Parent.Name;
    skipPairs{i, 2} = body.Name;
end

skipPairs(end, :) = {'panda_link7', 'panda_hand'};

resolution = 0.03; % 关节空间边碰撞检查的采样间隔
% 函数句柄：固定环境参数，只保留变化的配置输入
configValid = @(q) isConfigValid( ...
    q, robot, world, jointLimits, fingerPosition, skipPairs);

edgeValid = @(qA, qB) isEdgeValid( ...
    qA, qB, resolution, ...
    robot, world, jointLimits, fingerPosition, skipPairs);

scene.robot = robot;
scene.fingerPosition = fingerPosition;
scene.endEffector = endEffector;
scene.qReference = qReference;
scene.TStartDesired = TStartDesired;
scene.TGoal = TGoal;
scene.pGoal = pGoal;
scene.pObject = pObject;
scene.objectRadius = objectRadius;
scene.world = world;
scene.qMin = qMin;
scene.qMax = qMax;
scene.configValid = configValid;
scene.edgeValid = edgeValid;
end

%单个配置检测函数
function valid = isConfigValid( ...
    qArm, robot, world, jointLimits, fingerPosition, skipPairs)
    qArm = qArm(:)';

    valid = false;

    if numel(qArm) ~= 7 || any(~isfinite(qArm))
        return;
    end

    % 读取关节限位
    qMin = jointLimits(:, 1)';
    qMax = jointLimits(:, 2)';

    % 检查关节越界
    if any(qArm < qMin | qArm > qMax)
        return;
    end
    qFull = [qArm, fingerPosition];

    % 自碰撞和环境碰撞
    collisionFlags = checkCollision( ...
        robot, qFull, world, ...
        "SkippedSelfCollisions", skipPairs, ...
        "IgnoreSelfCollision", "off", ...
        "Exhaustive", "off");
    valid = ~any(collisionFlags(:));
end

%边插值检测
function valid = isEdgeValid( ...
    qA, qB, resolution, ...
    robot, world, jointLimits, fingerPosition, skipPairs)

    valid = false;

    distance = norm(qB - qA);

    %采样
    numSegments = max(1, ceil(distance / resolution));

    % 检查插值配置
    for i = 0:numSegments

        s = i / numSegments;

        qCheck = qA + s * (qB - qA);
        if ~isConfigValid( ...
                qCheck, robot, world, jointLimits, ...
                fingerPosition, skipPairs)

            return;
        end
    end
    valid = true;

end
