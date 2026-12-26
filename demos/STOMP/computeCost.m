function [state,total] = computeCost(Q,model,w)
% 首尾复制一次，按零边界速度计算二阶差分。
acc = diff(Q([1 1:end end],:,:),2,1); %差分矩阵 求误差代价
smooth = reshape(sum(acc.^2,2),size(Q,1),[]); %平滑代价
state = collisionCOst(Q,model);
total = sum(state + 0.5*w*smooth,1);
end
