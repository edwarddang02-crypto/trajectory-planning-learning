%% 折线路径的分段五次轨迹
clear;
clc;
close all;

cacheFile = fullfile(fileparts(mfilename("fullpath")), "data", "panda_rrtstar_path.mat");
assert(isfile(cacheFile), "找不到路径缓存，请先运行 generate_plan.m。");
cached = load(cacheFile, "qPath");
assert(isfield(cached, "qPath"), "路径缓存缺少 qPath，请重新运行 generate_plan.m。");
qPath = cached.qPath;
assert(isnumeric(qPath) && isreal(qPath) && ~isempty(qPath) && ...
       size(qPath, 2) == 7 && all(isfinite(qPath(:))), "路径缓存应为有限的 N×7 关节构型矩阵。");

scene = make_panda_scene();
assert(scene.configValid(qPath(1, :)), "缓存路径的起始构型无效。");
for k = 1:size(qPath, 1)-1
    assert(scene.edgeValid(qPath(k, :), qPath(k+1, :)), ...
        "缓存路径第 %d 段未通过当前场景的碰撞检查，请重新规划。", k);
end

%% 分段五次时间参数化
vMax = 0.6 * ones(1, 7);  % rad/s
aMax = 1.2 * ones(1, 7);  % rad/s^2
dt = 0.02;                % 轨迹采样间隔上限，s

t = 0;
q = qPath(1, :);
qd = zeros(1, 7);
qdd = zeros(1, 7);
waypointTimes = zeros(size(qPath, 1), 1);

for k = 1:size(qPath, 1)-1
    qA = qPath(k, :);
    dq = qPath(k+1, :) - qA;

    if all(dq == 0)
        waypointTimes(k+1) = t(end);
        continue;
    end

    % 每个关节分别给出速度和加速度所要求的段时长
    tVel = (15/8) * abs(dq) ./ vMax;
    tAcc = sqrt((10/sqrt(3)) * abs(dq) ./ aMax);
    T = max([tVel, tAcc]);

    % 略过本段起点，避免与上一段终点重复
    numSteps = max(1, ceil(T / dt));
    u = (1:numSteps)' / numSteps;

    sigma   = 10*u.^3 - 15*u.^4 + 6*u.^5;
    dSigma  = 30*u.^2 .* (1-u).^2;
    ddSigma = 60*u .* (1-u) .* (1-2*u);

    t = [t; t(end) + T*u];
    q = [q; qA + sigma*dq];
    qd  = [qd;  (dSigma/T)*dq];
    qdd = [qdd; (ddSigma/T^2)*dq];

    waypointTimes(k+1) = t(end);
end

fprintf("轨迹总时长：%.3f s\n", t(end));
fprintf("最大关节速度：%.3f rad/s\n", max(abs(qd(:))));
fprintf("最大关节加速度：%.3f rad/s^2\n", max(abs(qdd(:))));
fprintf("动画配置数：%d\n", size(q, 1));

%数据可视化图表
figure("Color", "w", "Name", "分段五次轨迹");

subplot(2, 1, 1);
plot(t, qd);
grid on;
ylabel("关节速度 (rad/s)");

subplot(2, 1, 2);
plot(t, qdd);
grid on;
ylabel("关节加速度 (rad/s^2)");
xlabel("时间 (s)");

for panel = 1:2
    subplot(2, 1, panel);
    for k = 2:numel(waypointTimes)-1
        xline(waypointTimes(k), "--");
    end
end

animate_panda(scene, t, q, "折线 + 分段五次");
