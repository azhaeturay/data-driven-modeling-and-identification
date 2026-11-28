function [Ahat, Bhat, Ur, Phi, lam] = dmdc(X, Xp, Ups, l, r)
% Estimate reduced dynamics from time-aligned state and input snapshots.
% X, Xp: n-by-m current and successor states. Ups: p-by-m applied inputs.
% l: retained nonzero rank of [X; Ups]. r: retained state rank of Xp.
% Ahat (r-by-r), Bhat (r-by-p): reduced state and input operators.
% Ur (n-by-r): output snapshot basis. Phi (n-by-r): exact modes.
% lam (r-by-1): discrete eigenvalues of Ahat.
   
% determine state dimension
n = size(X,1);

% construct augmented snapshot matrix
Omega = [X; Ups];

% compute economy SVD of Omega
[Uo, So, Vo] = svd(Omega, 'econ');

% truncate the augmented snapshot matrix
Uol = Uo(:, 1:l);
Sol = So(1:l, 1:l);
Vol = Vo(:, 1:l);

% split U
U1 = Uol(1:n, :);
U2 = Uol(n+1:end, :);

% compute SVD of Xp
[U, S, V] = svd(Xp, 'econ');

% truncate U
Ur = U(:, 1:r);

% compute reduced-order system matrices
Ahat = Ur' * Xp * Vol / Sol * U1' * Ur;
Bhat = Ur' * Xp * Vol / Sol * U2';
     
% calculate eigenpairs
[W, D] = eig(Ahat);
lam = diag(D);

% compute exact DMDc modes
Phi = Xp * Vol / Sol * U1' * Ur * W;

end
