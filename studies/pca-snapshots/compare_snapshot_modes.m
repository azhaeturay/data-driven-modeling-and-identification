%% compare temporal Gram modes with a direct economy SVD
% Small deterministic example for the dataset-independent computation.
t = linspace(0,2*pi,24);
z = linspace(-1,1,80).';
X = [ones(size(z)), z, z.^2] * [ones(size(t)); cos(t); sin(t)];
[U_direct,S_direct,~] = svd(X,'econ');
[U_snap,sigma_snap] = snapshot_svd(X,3);
alignment = abs(diag(U_direct(:,1:3)'*U_snap));
disp(table(diag(S_direct(1:3,1:3)),sigma_snap,alignment, ...
    'VariableNames',{'DirectSigma','SnapshotSigma','AbsModeDot'}));
assert(all(alignment > 1-1e-10));
