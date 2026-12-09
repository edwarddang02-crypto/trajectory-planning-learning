function [t,q,qd,qdd,info] = time_parameterize_topp(curve,vMax,aMax,dt,N)
% 教学版 TOPP-RA。路径参数为 [0,1]，首尾静止，各段路径加速度恒定。
if nargin < 5, N = 300; end
validateattributes(N,{'numeric'},{'scalar','integer','>=',2});
validateattributes(dt,{'numeric'},{'scalar','positive','finite'});
vMax = vMax(:);
aMax = aMax(:);
assert(all(isfinite([vMax;aMax]) & [vMax;aMax]>0));
D = fnder(curve,1);
DD = fnder(curve,2);
assert(numel(fnval(curve,0))==numel(vMax) && numel(vMax)==numel(aMax));
gridS = unique([linspace(0,1,N+1), fnbrk(curve,'knots')]);
gridS = gridS([true,diff(gridS)>1e-13]);
gridS(end)=1;
h = diff(gridS);
N = numel(h);

%% 1. 每段用两个变量 x 和 y 表示两端路径速度的平方
% 段内比例 r 处，速度平方为 (1-r)x+ry，加速度为 (y-x)/(2h)。
% 每条约束存为一行 [A B C]，表示 A*x+B*y <= C。
limits = cell(N,1);
for i=1:N
    rows = [-1 0 0; 0 -1 0];
    for r=[0 0.5 1] % 对起点、中点与终点
        s = gridS(i)+r*h(i);
        p = fnval(D,s);
        b = fnval(DD,s);
        velocity = p.^2 * [1-r,r]; %三个点的速度限制
        accel = b*[1-r,r] + p*[-1,1]/(2*h(i)); %三个点的加速度限制
        rows = [rows; velocity,vMax.^2; accel,aMax; -accel,aMax];
    end
    limits{i}=rows; %limits为元胞数组 存储对应第i组约束
end

%% 2. 反向递推。静止总是满足本例的对称约束，可控区间为 [0,K]。
% 消去 y 求最大 x，等价于解一个二维线性规划。
K = zeros(1,N+1);
for i=N:-1:1
    rows = [limits{i}; 0 1 K(i+1)];
    A=rows(:,1); B=rows(:,2); C=rows(:,3);
    % B=0 的行直接限制 x。其余行分别给出 y 的上界和下界。
    direct = B==0 & A>0;
    bounds = C(direct)./A(direct);
    hi = B>0;
    lo = B<0;
    % 每一对下界 <= 上界，整理为 L*x <= R。
    L = A(hi)*(-B(lo)).' + B(hi)*A(lo).';
    R = C(hi)*(-B(lo)).' + B(hi)*C(lo).';
    K(i)=min([inf;bounds;R(L>0)./L(L>0)]); %同时考虑两类限制：当前机械臂的速度、...
                             % 加速度约束允许下一步达到多快;后续路径要求下一步最多能够多快。
end

%% 3. 正向递推。固定当前 x，选择仍能到达终点的最大 y。
x=zeros(1,N+1);
for i=1:N
    rows=limits{i};
    hi=rows(:,2)>0;
    upper=(rows(hi,3)-rows(hi,1)*x(i))./rows(hi,2);
    x(i+1)=max(0,min([K(i+1);upper]));  %比较
    assert(isfinite(x(i+1)) && all(rows(:,1:2)*x(i:i+1).' <= rows(:,3)+1e-8), ...
        '第 %d 段不可行或路径退化。',i);
end

%% 4. 每段加密检查，必要时统一放慢。
r=(0:40)'/40;
sample=gridS(1:end-1)+r.*h;
speed2=x(1:end-1)+r.*diff(x);
acc=repmat(diff(x)./(2*h),numel(r),1);
p=fnval(D,sample(:).');
b=fnval(DD,sample(:).');
V=p.*sqrt(max(0,speed2(:).'));
Acc=b.*speed2(:).'+p.*acc(:).';
scale=1.001*max([1,max(abs(V)./vMax,[],'all'),sqrt(max(abs(Acc)./aMax,[],'all'))]);
x=x/scale^2;
info.peakV=max(abs(V),[],2)/scale;
info.peakA=max(abs(Acc),[],2)/scale^2;
info.scale=scale;
info.s=gridS;
info.sd=sqrt(x);
info.K=K;

%% 5. 用每段平均速度恢复时间，再按时间采样。
speedSum=sqrt(x(1:end-1))+sqrt(x(2:end));
assert(all(speedSum>0),'存在两端速度均为零的区间，请加密网格。');
times=[0,cumsum(2*h./speedSum)];
u=diff(x)./(2*h);
t=linspace(0,times(end),ceil(times(end)/dt)+1).';
i=discretize(t.',times);
tau=t.'-times(i);
s=gridS(i)+sqrt(x(i)).*tau+0.5*u(i).*tau.^2;
sd=sqrt(x(i))+u(i).*tau;
s([1,end])=[0,1];
sd([1,end])=0;
p=fnval(D,s);
q=fnval(curve,s).';
qd=(p.*sd).';
qdd=(fnval(DD,s).*sd.^2+p.*u(i)).';
end
