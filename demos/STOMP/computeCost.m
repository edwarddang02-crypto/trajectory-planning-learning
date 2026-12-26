function [state,total] = computeCost(Q,model,w)
% 首尾复制一次，按零边界速度计算二阶差分。
acc = diff(Q([1 1:end end],:,:),2,1);
smooth = reshape(sum(acc.^2,2),size(Q,1),[]);
state = collisionCOst(Q,model);
total = sum(state + 0.5*w*smooth,1);
end
