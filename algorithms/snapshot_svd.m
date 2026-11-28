function [U_snap,sigma_snap,V_snap] = snapshot_svd(X,r)
% Recover leading left singular vectors from the temporal Gram matrix.
% X: real, tall n-by-m snapshot matrix. r: number of resolved modes.
% U_snap: n-by-r unit modes. sigma_snap: r-by-1 singular values.
% V_snap: m-by-r temporal vectors. Center X first for covariance PCA.
G = X' * X;
[V_snap,D_snap] = eig(G);
[lambda,idx] = sort(diag(D_snap),'descend');
V_snap = V_snap(:,idx);
assert(r >= 1 && r == fix(r) && r <= min(size(X)), 'Invalid mode count.');
assert(lambda(r) > size(G,1)*eps(max(lambda)), ...
    'Requested mode is unresolved in the Gram matrix.');
sigma_snap = sqrt(max(lambda(1:r),0));
V_snap = V_snap(:,1:r);
U_snap = (X * V_snap) ./ sigma_snap.';
for j = 1:r
    U_snap(:,j) = U_snap(:,j)/norm(U_snap(:,j));
end
end
