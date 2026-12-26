function c = collisionCOst(Q,model)
% 当前 Panda 场景专用。批量计算关节原点，以球串近似连杆和手爪。
[N,~,K] = size(Q);
T = eye(4);
Z = repmat(eye(4),1,1,N*K);
c = zeros(N,K);
for j = 1:7
    a = reshape(Q(:,j,:),1,1,[]);
    Z(1,1,:) = cos(a); Z(2,2,:) = cos(a);
    Z(2,1,:) = sin(a); Z(1,2,:) = -sin(a);
    T = pagemtimes(pagemtimes(T,model.base{j}),Z);
    p = T(1:3,4,:);
    if j > 1
        for u = 0.2:0.2:1
            c = c + penalty(prev + u*(p-prev),0.075);
        end
    end
    prev = p;
end
for z = 0.04:0.04:0.20
    c = c + penalty(p+z*T(1:3,3,:),0.086);
end

    function value = penalty(x,r)
        % 轴对齐盒的有符号距离，减球半径后得到表面间距。
        d = abs(x-model.center)-model.half;
        gap = sqrt(sum(max(d,0).^2,1))+min(max(d,[],1),0)-r;
        value = reshape(max(0,0.035-gap).^2,N,K);
    end
end
