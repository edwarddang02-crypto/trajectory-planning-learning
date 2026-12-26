function E = generateNoise(U,D,K,sigma)
% U'*U = R。每列对应一个关节，每页对应一条候选轨迹。
n = size(U,1);
E = zeros(n+2,D,K);
E(2:end-1,:,:) = reshape(sigma*(U\randn(n,D*K)),n,D,K);
end
