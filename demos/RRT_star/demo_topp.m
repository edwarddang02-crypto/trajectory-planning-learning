%% 读取已有规划结果
clear;
clc;
close all;

root = fileparts(mfilename("fullpath"));
cached = load(fullfile(root, "data", "panda_rrtstar_path.mat"), "qPath");
qPath = cached.qPath;
scene = make_panda_scene();

%% 构造三次 B 样条，并复查碰撞
order = 4;          % 三次样条的阶数为 4
checkStep = 0.015;  % 相邻检查点间的弧长上限，关节空间 rad
accepted = false;

for subdivisions = [1 2 4 8 16]
    % 沿每段原折线补控制点，避免在拐角处切得太多
    control = qPath(1, :);
    for k = 1:size(qPath, 1)-1
        a = (1:subdivisions)' / subdivisions;
        dq = qPath(k+1, :) - qPath(k, :);
        control = [control; qPath(k, :) + a*dq];
    end

    n = size(control, 1);
    if n < order
        continue;
    end

    inner = (1:(n-order)) / (n-order+1);
    knots = [zeros(1, order), inner, ones(1, order)];
    splinePath = spmak(knots, control.');  % 传入 7×N，每列一个控制点

    pathD1 = fnder(splinePath, 1);
    d1Coef = fnbrk(pathD1, 'coefficients');
    maxD1Norm = max(vecnorm(d1Coef, 2, 1));
    numSteps = max(1, ceil(maxD1Norm / checkStep));
    qCheck = fnval(splinePath, linspace(0, 1, numSteps+1)).';

    valid = true;
    for k = 1:size(qCheck, 1)
        if ~scene.configValid(qCheck(k, :))
            valid = false;
            break;
        end
    end

    fprintf("控制点 %d，采样检查通过：%d\n", n, valid);
    if valid
        accepted = true;
        break;
    end
end

assert(accepted, "B 样条未通过碰撞复查。");

%% 全局五次时间参数化
vMax = 0.6 * ones(1, 7);
aMax = 1.2 * ones(1, 7);
dt = 0.02;

pathD2 = fnder(splinePath, 2);
m1 = max(abs(d1Coef), [], 2).';
m2 = max(abs(fnbrk(pathD2, 'coefficients')), [], 2).';

vBound = (15/8) * m1;
aBound = (15/8)^2 * m2 + (10/sqrt(3)) * m1;
T = max([vBound ./ vMax, sqrt(aBound ./ aMax), dt]);

t = linspace(0, T, ceil(T/dt)+1).';
u = t / T;

s   = 10*u.^3 - 15*u.^4 + 6*u.^5;
sd  = 30*u.^2 .* (1-u).^2 / T;
sdd = 60*u .* (1-u) .* (1-2*u) / T^2;

q   = fnval(splinePath, s.').';
qs  = fnval(pathD1, s.').';
qss = fnval(pathD2, s.').';

qd  = qs .* sd;
qdd = qss .* sd.^2 + qs .* sdd;

fprintf("总时长 %.3f s，峰值速度 %.3f rad/s，峰值加速度 %.3f rad/s^2\n", ...
    T, max(abs(qd(:))), max(abs(qdd(:))));
%% 同一五次曲线按采样峰值重新缩放，作为第二条参考线
ratio=max([max(abs(qd)./vMax,[],'all'),sqrt(max(abs(qdd)./aMax,[],'all'))]);
fprintf('按采样峰值估计的五次时长 %.4f s\n',T*ratio);
sOld=s;
sdOld=sd;
[t,q,qd,qdd,info]=time_parameterize_topp(splinePath,vMax,aMax,dt,300);
fprintf('TOPP-RA %.4f s, peak v %.6f, peak a %.6f, scale %.6f\n',t(end),max(info.peakV),max(info.peakA),info.scale);
figure('Color','w');
tiledlayout(3,1);
nexttile;
plot(sOld,sdOld,sOld,sdOld/ratio,info.s,info.sd,'LineWidth',1.4);
legend('原全局五次','缩时五次（采样估计）','TOPP-RA');
xlabel('路径进度 s'); ylabel('ds/dt'); grid on;
nexttile; plot(t,qd); ylabel('rad/s'); grid on;
nexttile; plot(t,qdd); ylabel('rad/s^2'); xlabel('时间 (s)'); grid on;
animate_panda(scene,t,q,"B 样条 + TOPP-RA");
