close all; clearvars; clc
results_dir = setup_identification();

%% DMDc system identification

% initialize snapshots
x0 = [1; 0];
x1 = [0.8; 0.6];
x2 = [0.88; 0.16];
x3 = [0.768; -1.224];

X = [x0 x1 x2];
Xp = [x1 x2 x3];
Ups = [1 0 -1];

% define truncation ranks
l = 3;
r = 2;

% perform DMDc
[Ahat, Bhat, Ur, Phi, lam] = dmdc(X, Xp, Ups, l, r);

% recover system matrices
Arecovered = Ur * Ahat * Ur';
Brecovered = Ur * Bhat;

% normalize modes for comparison
Phi_norm = Phi ./ Phi(1,:);

% compute amplitudes
b = Phi_norm \ x0;

% compute modal input gains
beta = Phi_norm \ Brecovered;

% verify modal recurrence
UpsCheck = [Ups 0];
q = zeros(r,5);
q(:,1) = b;

for k = 1:4
    q(:,k+1) = diag(lam) * q(:,k) + beta * UpsCheck(k);
end

% reconstruct states from modal coordinates
Xmodal = real(Phi_norm * q);

disp('Reconstructed x3:')
disp(Xmodal(:,4));

disp('Forecast x4:')
disp(Xmodal(:,5));

% display DMDc results
disp('Ahat:');
disp(Ahat);

disp('Bhat:');
disp(Bhat);

disp('Arecovered:');
disp(Arecovered);

disp('Brecovered:');
disp(Brecovered);

disp('Eigenvalues:');
disp(lam);

disp('Normalized DMDc modes:');
disp(Phi_norm);

disp('Amplitudes:');
disp(b);

disp('Modal Input Gains:')
disp(beta)

%% 60-step random-input simulation
rng(1)


% generate random control inputs 
m = 60;
Ups60 = 2*randi([0,1],1,m) - 1;

% parameters 
dt = 0.2; % s
time = (0:m) * dt; % s
l60 = 3;
r60 = 2;

% initialize system matrices
A = [0.8 0.4; -0.4 0.8];
B = [0; 1];

% initialize state snapshots
Xall = zeros(2,m+1);
Xall(:,1) = [1; 0];

% construct Xall
for k = 1:m
    Xall(:,k+1) = A * Xall(:,k) + B * Ups60(k);
end

% add noise to Xall
stdev = std(Xall,0,2);
noise_unscaled = randn(size(Xall));
noise = 0.02 * diag(stdev) * noise_unscaled;
Xalln = Xall + noise;

% form X matrices
Xn = Xalln(:,1:end-1);
Xnp = Xalln(:,2:end);

% compute DMDc
[Ahat60, Bhat60, Ur60, Phi60, lam60] = dmdc(Xn, Xnp, Ups60, l60, r60);

% compare identified eigenvalues with true ones
disp('Identified Eigenvalues:');
disp(lam60);

disp('True Eigenvalues:');
disp(eig(A));

% construct identified matrices in original coordinates
Aidentified = Ur60 * Ahat60 * Ur60';
Bidentified = Ur60 * Bhat60;

% initialize Xhatall
Xhatall = zeros(2,m+1);
Xhatall(:,1) = [1; 0];

% construct Xhatall
for k = 1:m
    Xhatall(:,k+1) = Aidentified * Xhatall(:,k) + Bidentified * Ups60(k);
end

%% plot true, noisy, and same-input DMDc reconstruction

figure('Theme','dark','Color', 'k');

for j = 1:2
    subplot(2,1,j);

    % plot true system
    plot(time, Xall(j,:), 'c-', 'LineWidth', 1.5);
    hold on;

    % plot noisy measurements
    plot(time, Xalln(j,:), 'y.', 'MarkerSize', 8);

    % plot the fitted model driven by the identification input
    plot(time, Xhatall(j,:), 'm--', 'LineWidth', 1.5);

    % format axes and labels
    set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
    xlabel('Time (s)', 'Color', 'w');
    ylabel(sprintf('x_%d', j), 'Color', 'w');

    title(sprintf('State %d: DMDc same-input replay', j), ...
        'Color', 'w');

    legend('True System', 'Noisy Measurements', 'DMDc same-input replay', ...
        'TextColor', 'w', 'Color', 'k', 'Location', 'best');

    xlim([0 time(end)]);
    grid on;
    hold off;
end

% export figure
exportgraphics(gcf, fullfile(results_dir,'controlled_system_replay.pdf'), 'BackgroundColor', 'k');
