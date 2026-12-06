function animate_panda(scene, t, q, demoName)
% q 每行是一个七维关节构型，t 是对应的播放时间。
robot = scene.robot;
fingerPosition = scene.fingerPosition;
endEffector = scene.endEffector;
world = scene.world;
pObject = scene.pObject;
objectRadius = scene.objectRadius;
pGoal = scene.pGoal;

%计算每一帧的TCP位置
tcpPath = zeros(size(q, 1), 3);

for k = 1:size(q, 1)

    qFull = [q(k, :), fingerPosition];

    T = getTransform(robot, qFull, endEffector);

    tcpPath(k, :) = T(1:3, 4).';
end

figure("Color", "w", "Name", demoName);

ax = show(robot, [q(1, :), fingerPosition], ...
          "Frames", "off", ...
          "PreservePlot", false);

hold(ax, "on");
for i = 1:numel(world)
    show(world{i}, "Parent", ax);
end
% 目标小球
[sx, sy, sz] = sphere(20);

surf(ax, ...
     objectRadius*sx + pObject(1), ...
     objectRadius*sy + pObject(2), ...
     objectRadius*sz + pObject(3), ...
     "FaceColor", [0.85, 0.2, 0.2], ...
     "EdgeColor", "none");

plot3(ax, pGoal(1), pGoal(2), pGoal(3), ...
      "gx", "MarkerSize", 12, "LineWidth", 2);

plot3(ax, tcpPath(:, 1), tcpPath(:, 2), tcpPath(:, 3), ...
      "b--", "LineWidth", 1.5);

tcpMarker = plot3(ax, ...
    tcpPath(1, 1), tcpPath(1, 2), tcpPath(1, 3), ...
    "bo", "MarkerFaceColor", "b", "MarkerSize", 6);

axis(ax, "equal");
xlim(ax, [-0.5, 0.9]);
ylim(ax, [-0.7, 0.7]);
zlim(ax, [0, 1.1]);

view(ax, 135, 25);
grid(ax, "on");

xlabel(ax, "X / m");
ylabel(ax, "Y / m");
zlabel(ax, "Z / m");

%逐帧播放
animationTimer = tic;
for k = 1:size(q, 1)

    qFull = [q(k, :), fingerPosition];

    show(robot, qFull, ...
         "Parent", ax, ...
         "Frames", "off", ...
         "PreservePlot", false);

    % 更新蓝色TCP标记的位置
    set(tcpMarker, ...
        "XData", tcpPath(k, 1), ...
        "YData", tcpPath(k, 2), ...
        "ZData", tcpPath(k, 3));

    title(ax, sprintf("%s：第 %d / %d 帧", demoName, ...
          k, size(q, 1)));

    drawnow;
    if k < numel(t)
        pause(max(0, t(k+1) - toc(animationTimer)));
    end
end
end
