function [lam, Phi, b] = exactdmd(X, Xp, r)
% Identify exact DMD modes from adjacent snapshot pairs (columns are times).
% X, Xp: n-by-m current and successor states. r: retained nonzero SVD rank.
% lam: r-by-1 discrete eigenvalues. Phi: n-by-r modes.
% b: r-by-1 least-squares amplitudes fitting the first column of X.

% compute economy SVD
[U,S,V] = svd(X,'econ');

% truncate to rank r
Ur = U(:,1:r);
Sr = S(1:r,1:r);
Vr = V(:,1:r);

% compute reduced operator
A_red = Ur' * Xp * Vr / Sr;

% compute DMD eigenvalues and eigenvectors
[W, D] = eig(A_red);
lam = diag(D);

% extract DMD modes
Phi = Xp * Vr / Sr * W;

% compute amplitudes
b = Phi \ X(:,1);

end
