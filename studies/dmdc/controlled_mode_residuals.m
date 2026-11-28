close all; clearvars; clc

%% DMDc system identification

% initialize snapshots
x0 = [1; 0; 0];
x1 = [0; 1; 0];
x2 = [0.5; 0; 0.5];

X = [x0 x1];
Xp = [x1 x2];
Ups = [1 0];
l = 2;
r = 2;

% compute DMDc
[Ahat, Bhat, Ur, Phi, lam] = dmdc(X, Xp, Ups, l, r);

% eigendecomposition of Ahat
[Z, D] = eig(Ahat);

% compute projected DMDc modes
PhiProj = Ur * Z;

% construct full-order identified system matrices
Omega = [X; Ups];
G = Xp * pinv(Omega);

A = G(:,1:3);
B = G(:,4);

% verify both modes
resExact = max(vecnorm(A * Phi - ...
    Phi * diag(lam), 2, 1) ./ vecnorm(Phi, 2, 1));

resProj = max(vecnorm(A * PhiProj - ...
    PhiProj * D, 2, 1) ./ vecnorm(PhiProj, 2, 1));

% display residuals
fprintf('Exact DMDc mode residual: %.3e\n', resExact);
fprintf('Projected DMDc mode residual: %.3e\n', resProj);
disp('Ahat:');
disp(Ahat);
disp('Bhat:');
disp(Bhat);
disp('Eigenvalues:');
disp(lam);
disp('Exact Modes:');
disp(Phi);
disp('Projected Modes:');
disp(PhiProj);
disp('Arecovered:');
disp(A);
disp('Brecovered:');
disp(B);

%% numerical experiment: 100-state controlled system

% initialize random orthogonal system
rng(1);
n = 100;
p = 2;
m = 10;

[Q,~] = qr(randn(n));
Atrue = 0.9 * Q;
Btrue = randn(n,p);

% generate random initial state and inputs
x0_100 = randn(n,1);
UpsRand = randn(p,m);

% generate 10 snapshots from random x0
Xall = zeros(n,m+1);
Xall(:,1) = x0_100;

for k = 1:m
    Xall(:,k+1) = Atrue * Xall(:,k) + Btrue * UpsRand(:,k);
end

Xrand = Xall(:,1:end-1);
Xrandp = Xall(:,2:end);

% construct omega
OmegaRand = [Xrand; UpsRand];

% construct full-order identified system matrices
G100 = Xrandp * pinv(OmegaRand);
Aidentified = G100(:,1:n);
Bidentified = G100(:,n+1:end);

% truncation ranks
l100 = 10;
ranks = [4 7 10];

% initialize residual arrays
resExactAr = zeros(numel(ranks),1);
resProjAr = zeros(numel(ranks),1);
resExactA = zeros(numel(ranks),1);
resProjA = zeros(numel(ranks),1);

% compute DMDc

for i = 1:numel(ranks)
    r100 = ranks(i);

    % compute DMDc
    [Ahat100, Bhat100, Ur100, Phi100, lam100] = dmdc(Xrand, Xrandp, ... 
        UpsRand, l100, r100);

    % construct rank-restricted operator
    Ar = Aidentified * (Ur100 * Ur100');

    % eigendecomposition of Ahat
    [Z, E] = eig(Ahat100);

    % compute projected DMDc modes
    PhiProj100 = Ur100 * Z;

    % compute exact and projected mode residuals against Ar
    resExactAr(i) = max(vecnorm(Ar * Phi100 - ...
        Phi100 * diag(lam100), 2, 1) ./ vecnorm(Phi100, 2, 1));

    resProjAr(i) = max(vecnorm(Ar * PhiProj100 - ...
        PhiProj100 * E, 2, 1) ./ vecnorm(PhiProj100, 2, 1));

    % compute residuals against identified A
    resExactA(i) = max(vecnorm(Aidentified * Phi100 - ...
        Phi100 * diag(lam100), 2, 1) ./ vecnorm(Phi100, 2, 1));

    resProjA(i) = max(vecnorm(Aidentified * PhiProj100 - ...
        PhiProj100 * E, 2, 1) ./ vecnorm(PhiProj100, 2, 1));
end

% display residual table
fprintf('\nMaximum Eigenvector Residuals\n\n');

fprintf('%4s %12s %12s %12s %12s\n', ...
    'r', 'Exact Ar', 'Proj Ar', 'Exact A', 'Proj A');

for i = 1:numel(ranks)
    fprintf('%4d %12.4e %12.4e %12.4e %12.4e\n', ...
        ranks(i), resExactAr(i), resProjAr(i), ...
        resExactA(i), resProjA(i));
end
