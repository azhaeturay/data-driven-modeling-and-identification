close all; clearvars; clc
results_dir = setup_identification();

%% DMD of two-sensor system

% initialize snapshots
X = [1 0.5; 0 0.5];
Xp = [0.5 0; 0.5 0.5];
r = 2;

% verify the two-sensor eigensystem
[lam, Phi, b] = exactdmd(X,Xp,r);

% display results
disp('Lambda =')
disp(lam);
disp('Phi =')
disp(Phi);
disp('b =')
disp(b);

% normalize DMD modes to match hand calculations
Phi_norm = Phi ./ Phi(1,:);
b_norm = Phi_norm \ X(:,1);

% reconstruct initial state
x0_check = Phi * b;

% forecast x3
x3 = real(Phi * diag(lam.^3) * b);

% display reconstruction
disp('Normalized DMD modes:');
disp(Phi_norm);

disp('Normalized amplitudes:');
disp(b_norm);

disp('Reconstructed x0:');
disp(x0_check);

disp('Forecast x3:');
disp(x3);

%% continuous system simulation

dt = 0.1;     % s
t0 = 0;       % s
tf = 50 * dt; % s
tspan = t0:dt:tf; % s

% build Ac matrix
A = Xp / X;
Ac = logm(A) / dt;

% simulate continuous dynamics
x0 = X(:,1);
Xtrue = zeros(2, numel(tspan));

for i = 1:numel(tspan)
    Xtrue(:, i) = expm(Ac * tspan(i)) * x0;
end


%% verify continuous-time results
omega = log(lam) / dt;
omega1 = omega(imag(omega) > 0);

decay_rate = -real(omega1);
frequency = imag(omega1) / (2*pi);
zeta = -real(omega1) / abs(omega1);
t_decay = log(0.01) / real(omega1);

% predict state at t = 0.25 s
x025 = real(Phi * diag(exp(omega * 0.25)) * b);

disp('Continuous-time eigenvalue:');
disp(omega1);

disp('Decay rate, frequency, damping ratio, and 1% decay time:');
disp([decay_rate, frequency, zeta, t_decay]);

disp('Predicted state at t = 0.25 s:');
disp(x025);

%% noisy DMD identification

% add 2% measurement noise
rng(1)
stdev = std(Xtrue,0,2);
noise_unscaled = randn(size(Xtrue));
noise = 0.02 * diag(stdev) * noise_unscaled;

% construct noisy x matrices
Xnoisy = Xtrue + noise;
Xn = Xnoisy(:,1:end-1);
Xnp = Xnoisy(:,2:end);

% compute DMD of noisy data
[lamNoisy, PhiNoisy, bNoisy] = exactdmd(Xn,Xnp,r);

% compare true and noisy DMD eigenvalues
disp('True eigenvalues:');
disp(eig(A));

disp('Noisy DMD eigenvalues:');
disp(lamNoisy);

%% reconstruction and forecast
% convert noisy DMD eigenvalues to continuous time
omegaNoisy = log(lamNoisy) / dt;

% define reconstruction and forecast time vector
tpred = 0:dt:8;

% calculate reconstructed states
Xdmd = zeros(2, numel(tpred));

for i = 1:numel(tpred)
    Xdmd(:, i) = PhiNoisy * diag(exp(omegaNoisy * tpred(i))) * bNoisy;
end

%% plot reconstruction and forecast
figure('Theme','dark','Color', 'k');

for j = 1:2
    subplot(2,1,j)

    % plot true and noisy measurements
    plot(tspan, Xtrue(j,:), 'c-', 'LineWidth', 1.5);
    hold on;
    plot(tspan, Xnoisy(j,:), 'y.', 'MarkerSize', 8);

    % plot DMD reconstruction and forecast
    plot(tspan, real(Xdmd(j,1:51)), 'g-', 'LineWidth', 1.5);
    plot(tpred(51:end), real(Xdmd(j,51:end)), 'm--', 'LineWidth', 1.5);

    % format axes and labels
    set(gca, 'Color', 'k', 'XColor', 'w', 'YColor', 'w');
    xlabel('Time (s)', 'Color', 'w');
    ylabel(sprintf('x_%d', j), 'Color', 'w');
    title(sprintf('Sensor %d: DMD Reconstruction and Forecast', j), ...
        'Color', 'w');
    legend('True', 'Noisy Data', 'Reconstruction', 'Forecast', ...
        'TextColor', 'w', 'Color', 'k');

    xlim([0 8]);
    grid on;
    hold off;
end

% export figure
exportgraphics(gcf, fullfile(results_dir,'two_sensor_dmd.pdf'), 'BackgroundColor', 'k');
