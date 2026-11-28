close all; clearvars; clc

%% verify exact and projected DMD modes

% initialize snapshots
x0 = [1; 0; 0];
x1 = [0; 1; 0];
x2 = [0.5; 0; 0.5];

X = [x0 x1];
Xp = [x1 x2];
r = 2;

% compute exact DMD
[lamExact, PhiExact, bExact] = exactdmd(X, Xp, r);

% compute SVD of X
[U, S, V] = svd(X, 'econ');

% truncate SVD
Ur = U(:,1:r);
Sr = S(1:r,1:r);
Vr = V(:,1:r);

% compute reduced operator
A_hat = Ur' * Xp * Vr / Sr;

% eigendecomposition
[Wprojected, Dprojected] = eig(A_hat);
lamProjected = diag(Dprojected);

% extract modes
PhiProjected = Ur * Wprojected;

% construct full-order DMD operator
A = Xp * pinv(X);

% identify positive eigenvalue indices
idxExact = find(lamExact > 0, 1);
idxProj = find(lamProjected > 0, 1);

% check residual for exact mode
R_exact = norm(A * PhiExact(:,idxExact) - ...
    PhiExact(:,idxExact) * lamExact(idxExact)) ...
    / norm(PhiExact(:,idxExact));

% check residual for projected mode
R_projected = norm(A * PhiProjected(:,idxProj) - ...
    PhiProjected(:,idxProj) * lamProjected(idxProj)) ...
    / norm(PhiProjected(:,idxProj));

% display positive eigenvalue
disp('Positive Eigenvalue:')
disp(lamExact(idxExact))

% display results
disp('Exact DMD Modes:')
disp(PhiExact);

disp('Projected DMD Modes:')
disp(PhiProjected);

disp('Positive Eigenvalue Exact Mode Residual:')
disp(R_exact)

disp('Positive Eigenvalue Projected Mode Residual:')
disp(R_projected)

%% numerical experiment: 100-state system

% initialize random orthogonal system
rng(1);
n = 100;
m = 10;

[Q,~] = qr(randn(n));
Atrue = 0.9 * Q;

% generate 10 snapshot pairs from random x0
x0 = randn(n,1);
Xall = zeros(n,m+1);
Xall(:,1) = x0;

for k = 1:m
    Xall(:,k+1) = Atrue * Xall(:,k);
end

Xrand = Xall(:,1:m);
Xrandp = Xall(:,2:m+1);

% compute economy SVD
[U,S,V] = svd(Xrand,'econ');

% define truncation ranks
ranks = [4 7 10];

% initialize residual arrays
resExactAr = zeros(numel(ranks),1);
resProjAr = zeros(numel(ranks),1);
resExactTrue = zeros(numel(ranks),1);
resProjTrue = zeros(numel(ranks),1);

% compute DMDs

for i = 1:numel(ranks)
    rRand = ranks(i);

    % compute exact DMD
    [lamExactRank, PhiExactRank] = exactdmd(Xrand, Xrandp, rRand);

    % truncate SVD
    UrRand = U(:,1:rRand);
    SrRand = S(1:rRand,1:rRand);
    VrRand = V(:,1:rRand);

    % construct identified operator Ar
    Ar = Xrandp * VrRand / SrRand * UrRand';

    % calculate reduced operator and eigenpairs
    A_hatRand = UrRand' * Xrandp * VrRand / SrRand;
    [WrandProjected, DrandProjected] = eig(A_hatRand);
    lamRandProjected = diag(DrandProjected);

    % compute projected DMD modes
    PhiRandProjected = UrRand * WrandProjected;

    % calculate all four maximum residuals
    resExactTrue(i) = max(vecnorm(Atrue * PhiExactRank - ...
        PhiExactRank .* lamExactRank.', 2, 1) ./ vecnorm(PhiExactRank, 2, 1));
    resProjTrue(i) = max(vecnorm(Atrue * PhiRandProjected - ...
        PhiRandProjected .* lamRandProjected.', 2, 1) ./ ...
        vecnorm(PhiRandProjected, 2, 1));
    resExactAr(i) = max(vecnorm(Ar * PhiExactRank - ...
        PhiExactRank .* lamExactRank.', 2, 1) ./ vecnorm(PhiExactRank, 2, 1));
    resProjAr(i) = max(vecnorm(Ar * PhiRandProjected - ...
        PhiRandProjected .* lamRandProjected.', 2, 1) ./ ...
        vecnorm(PhiRandProjected, 2, 1));
    
end

% display residual table
fprintf('\nMaximum Eigenvector Residuals\n\n');

fprintf('%4s %12s %12s %12s %12s\n', ...
    'r', 'Exact Ar', 'Proj Ar', 'Exact True', 'Proj True');

for i = 1:numel(ranks)
    fprintf('%4d %12.4e %12.4e %12.4e %12.4e\n', ...
        ranks(i), resExactAr(i), resProjAr(i), ...
        resExactTrue(i), resProjTrue(i));
end
