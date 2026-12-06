%% RRT* 规划并保存结果
clear;
clc;
close all;
rng(1);

scene = make_panda_scene(); %读取.m文件
robot = scene.robot;
endEffector = scene.endEffector;
fingerPosition = scene.fingerPosition;
qReference = scene.qReference;
TStartDesired = scene.TStartDesired;
TGoal = scene.TGoal;
pGoal = scene.pGoal;
qMin = scene.qMin;
qMax = scene.qMax;
configValid = scene.configValid;
edgeValid = scene.edgeValid;

ik = inverseKinematics("RigidBodyTree",robot);
 weights = [1,1,1,1,1,1]; %等权重

% 给两侧位置分别设置较合适的初始猜测
qSeedStart = qReference;
qSeedStart(1) = -0.6; %对第一个关节进行初始猜测

qSeedGoal = qReference;
qSeedGoal(1) = 0.6;

qStartFull = ik( ...
    endEffector, TStartDesired, weights, ...
    [qSeedStart, fingerPosition]);

qGoalFull = ik( ...
    endEffector, TGoal, weights, ...
    [qSeedGoal, fingerPosition]);  %调用逆解求解器：在给定的猜测下数值求解

% 固定手指位置
qStartFull(8:9) = fingerPosition;
qGoalFull(8:9) = fingerPosition;

% 提取七维规划配置
qStart = qStartFull(1:7);
qGoal = qGoalFull(1:7);
 %正运动学检查逆解误差
 TActual = getTransform(robot,qGoalFull,endEffector);
 pActual = TActual(1:3,4).'; 
 positionError = norm(pActual - pGoal);

 fprintf("TCP目标位置误差：%.6f m\n", positionError);

assert(configValid(qStart), "起始配置无效。");
assert(configValid(qGoal), "目标配置无效。");

maxIterations = 300;
stepSize = 0.20;
goalBias = 0.10;
neighborRadius = 0.60;
goalRadius = 0.30;

%% 用结构体表示树的节点、父节点与节点代价
tree.nodes = qStart;
tree.parents = 0;
tree.costs = 0 ;


found = false;
qPath = [];
goalCandidates = zeros(0, 1); % 已验证能直接连接目标的节点编号
goalEdgeCosts = zeros(0, 1);  % 对应节点到目标的连接代价

bestGoalParent = 0;           % 当前最佳目标连接节点
bestGoalCost = inf;           % 当前最佳完整路径代价

firstSolutionIter = NaN;      % 第一次找到可行路径的迭代次数
costHistory = inf(maxIterations, 1);
%% RRT* 主循环
timer = tic;
costTol = 1e-10;

for iter = 1:maxIterations
    if mod(iter, 100) == 0
    fprintf("迭代 %d/%d | 节点 %d | 最佳代价 %.3f | 已用 %.1f s\n", ...
        iter, maxIterations, size(tree.nodes, 1), bestGoalCost, toc(timer));
    end
    % 扩展失败时，本轮沿用上一次的最佳代价
    costHistory(iter) = bestGoalCost;

    % 采样，找到最近节点，朝采样点扩展一步
    if rand < goalBias
        qRand = qGoal;
    else
        qRand = qMin + rand(1, 7) .* (qMax - qMin);
    end

    distToSample = vecnorm(tree.nodes - qRand, 2, 2);
    [sampleDist, nearIdx] = min(distToSample);
    qNear = tree.nodes(nearIdx, :);

    if sampleDist <= costTol
        continue;
    end

    if sampleDist <= stepSize
        qNew = qRand;
    else
        qNew = qNear + stepSize * (qRand - qNear) / sampleDist;
    end

    if ~edgeValid(qNear, qNew)
        continue;
    end

    %% 2. 给新节点选父节点
    distToNew = vecnorm(tree.nodes - qNew, 2, 2);
    neighbors = find(distToNew <= neighborRadius);

    % 最近节点到 qNew 的边已经通过检测，先用它作为可行解
    parentIdx = nearIdx;
    newCost = tree.costs(nearIdx) + distToNew(nearIdx);

    for k = 1:numel(neighbors)
        idx = neighbors(k);
        candidateCost = tree.costs(idx) + distToNew(idx);

        if candidateCost < newCost - costTol ...
                && edgeValid(tree.nodes(idx, :), qNew)
            parentIdx = idx;
            newCost = candidateCost;
        end
    end

    newIdx = size(tree.nodes, 1) + 1;
    tree.nodes(newIdx, :) = qNew;
    tree.parents(newIdx, 1) = parentIdx;
    tree.costs(newIdx, 1) = newCost;

    %% 3. 尝试把旧节点改接到新节点
    % 沿父指针标出新节点的祖先，避免把祖先接到后代下面
    isAncestor = false(newIdx, 1);
    idx = parentIdx;
    while idx ~= 0
        isAncestor(idx) = true;
        idx = tree.parents(idx);
    end

    for k = 1:numel(neighbors)
        idx = neighbors(k);

        if isAncestor(idx)
            continue;
        end

        rewiredCost = tree.costs(newIdx) + distToNew(idx);
        if rewiredCost < tree.costs(idx) - costTol ...
                && edgeValid(qNew, tree.nodes(idx, :))
            tree.parents(idx) = newIdx;
            tree.costs(idx) = rewiredCost;
            tree = updateDescendantCosts(tree, idx);
        end
    end

    %% 4. 更新目标候选，并用重连后的代价重新比较
    goalDist = norm(qGoal - qNew);

    if goalDist <= goalRadius && edgeValid(qNew, qGoal)
        goalCandidates(end+1, 1) = newIdx;
        goalEdgeCosts(end+1, 1) = goalDist;
    end

    if ~isempty(goalCandidates)
        totalCosts = tree.costs(goalCandidates) + goalEdgeCosts;
        [bestGoalCost, bestIdx] = min(totalCosts);
        bestGoalParent = goalCandidates(bestIdx);

        if isnan(firstSolutionIter)
            firstSolutionIter = iter;
        end
    end

    costHistory(iter) = bestGoalCost;
end

planningTime = toc(timer);

%% 从最佳目标候选回溯路径
found = bestGoalParent ~= 0;

if found
    qPath = tracePath(tree, bestGoalParent);

    % 目标偏置采样可能已经把 qGoal 加进树里
    if ~isequal(qPath(end, :), qGoal)
        qPath(end+1, :) = qGoal;
    end
end

%% 输出结果
if found
    fprintf("RRT* 规划成功！\n");
    fprintf("首次找到路径的迭代：%d\n", firstSolutionIter);
    fprintf("树节点数：%d\n", size(tree.nodes, 1));
    fprintf("首次路径代价：%.4f\n", ...
        costHistory(max(1, firstSolutionIter)));
    fprintf("最终路径代价：%.4f\n", bestGoalCost);
    fprintf("规划耗时：%.3f s\n", planningTime);

    solved = isfinite(costHistory);
    figure("Color", "w", "Name", "RRT* cost history");
    stairs(find(solved), costHistory(solved), "LineWidth", 1.5);
    xlabel("迭代次数");
    ylabel("最佳关节空间路径长度");
    grid on;
else
    fprintf("在 %d 次迭代内未找到路径。\n", maxIterations);
    return;
end
%% Shortcut 路径后处理
qRaw = qPath;  % 保存 RRT* 原始结果
[qPath, numShortcutChecks] = shortcutPath(qRaw, edgeValid);

rawLength = sum(vecnorm(diff(qRaw, 1, 1), 2, 2));
shortLength = sum(vecnorm(diff(qPath, 1, 1), 2, 2));

fprintf("Shortcut 路径节点数：%d -> %d\n", ...
    size(qRaw, 1), size(qPath, 1));
fprintf("Shortcut 关节空间路径长度：%.4f -> %.4f\n", ...
    rawLength, shortLength);
fprintf("Shortcut 候选边检查次数：%d\n", numShortcutChecks);

dataDir = fullfile(fileparts(mfilename("fullpath")), "data");
if ~isfolder(dataDir)
    mkdir(dataDir);
end
cacheFile = fullfile(dataDir, "panda_rrtstar_path.mat");
save(cacheFile, "qRaw", "qPath");
fprintf("路径已保存到 %s\n", cacheFile);

function tree = updateDescendantCosts(tree, rootIdx)
    % rootIdx 自身的代价已经更新，从它开始向下遍历
    pending = rootIdx;

    while ~isempty(pending)
        parentIdx = pending(end);
        pending(end) = [];

        children = find(tree.parents == parentIdx);

        for k = 1:numel(children)
            childIdx = children(k);
            edgeCost = norm(tree.nodes(childIdx, :) ...
                          - tree.nodes(parentIdx, :));

            tree.costs(childIdx) = tree.costs(parentIdx) + edgeCost;
        end

        pending = [pending(:); children(:)];
    end
end
function path = tracePath(tree, nodeIndex)

    path = [];
    currentIndex = nodeIndex;

    while currentIndex ~= 0

        % 将当前节点插到路径最前面
        path = [tree.nodes(currentIndex, :); path];

        % 沿父节点继续回溯
        currentIndex = tree.parents(currentIndex);

    end
end
function [qShort, numChecks] = shortcutPath(qRaw, edgeValid)
    numNodes = size(qRaw, 1);
    numChecks = 0;

    % 记录保留下来的节点在原路径中的行号
    kept = 1;
    i = 1;

    while i < numNodes
        % 原路径的相邻边已经通过碰撞检测，可以直接作为保底
        nextIdx = i + 1;

        for j = numNodes:-1:(i + 2)
            numChecks = numChecks + 1;

            if edgeValid(qRaw(i, :), qRaw(j, :))
                nextIdx = j;
                break;
            end
        end

        kept(end+1) = nextIdx;
        i = nextIdx;
    end

    qShort = qRaw(kept, :);
end
