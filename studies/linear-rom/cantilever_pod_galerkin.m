clear; clc; close all;

%% reference cantilever solution (10 modes)
t = linspace(0,20,2001)';
n = (1:10)';

beta = [1.8751; 4.6941; 7.8548; ...
        (2*(4:10)'-1)*pi/2];

omega = beta.^2;
zeta = 0.001*omega;
omega_d = omega.*sqrt(1-zeta.^2);

% exact mode shapes evaluated at the tip
phiTip = 2*(-1).^(n+1);

% modal coefficients: 10 modes x time samples
A_snap = (phiTip./omega.^2) .* ...
    (1 - exp(-(zeta.*omega)*t') .* ...
    (cos(omega_d*t') + ...
    (zeta./sqrt(1-zeta.^2)).*sin(omega_d*t')));

% reference tip response
uRef = (phiTip'*A_snap)';

%% POD via SVD of modal snapshots
[U,~,~] = svd(A_snap,'econ');

%% allocate results
uAssumed = zeros(length(t),3);
uPOD = zeros(length(t),3);

errAssumed = zeros(3,1);
errPOD = zeros(3,1);

freqAssumed = NaN(3,3);
freqPOD = NaN(3,3);

opts = odeset('RelTol',1e-10,'AbsTol',1e-12);

%% compare r = 1, 2, 3
for r = 1:3

    %% assumed-mode Galerkin ROM
    [i,j] = ndgrid(1:r,1:r);

    M = 1./(i+j+3);
    K = (i.*(i+1).*j.*(j+1))./(i+j-1);

    f = ones(r,1);
    tip = ones(r,1);

    freqAssumed(r,1:r) = ...
        sort(sqrt(eig(K,M)))';

    % state z = [a; a_dot]
    odeA = @(~,z) [z(r+1:end); ...
        M\(f-K*z(1:r)-0.002*K*z(r+1:end))];

    [~,ZA] = ode45(odeA,t,zeros(2*r,1),opts);

    % assumed modes all equal 1 at the tip
    uAssumed(:,r) = ZA(:,1:r)*tip;

    %% POD-Galerkin ROM
    Ur = U(:,1:r);

    Mp = eye(r);
    Kp = Ur'*diag(omega.^2)*Ur;
    fp = Ur'*phiTip;

    % tip values of POD basis
    tipP = Ur'*phiTip;

    freqPOD(r,1:r) = ...
        sort(sqrt(eig(Kp,Mp)))';

    odeP = @(~,z) [z(r+1:end); ...
        Mp\(fp-Kp*z(1:r)-0.002*Kp*z(r+1:end))];

    [~,ZP] = ode45(odeP,t,zeros(2*r,1),opts);

    uPOD(:,r) = ZP(:,1:r)*tipP;

    %% relative tip-response errors
    errAssumed(r) = 100*norm( ...
        uAssumed(:,r)-uRef)/norm(uRef);

    errPOD(r) = 100*norm( ...
        uPOD(:,r)-uRef)/norm(uRef);

    %% print results
    fprintf('\n--- r = %d ---\n',r);

    fprintf('Assumed frequencies: ');
    fprintf('%.4f ',freqAssumed(r,1:r));
    fprintf('\n');

    fprintf('POD frequencies:     ');
    fprintf('%.4f ',freqPOD(r,1:r));
    fprintf('\n');

    fprintf('Assumed response error: %.4f%%\n', ...
        errAssumed(r));
    fprintf('POD response error:     %.4f%%\n', ...
        errPOD(r));
end

%% plot tip responses
figure('Theme','dark','Color','k');

for r = 1:3
    subplot(3,1,r)

    plot(t,uRef,'g-','LineWidth',1.5);
    hold on;

    plot(t,uAssumed(:,r),'r--','LineWidth',1.2);
    plot(t,uPOD(:,r),'c-.','LineWidth',1.2);

    title(sprintf('Tip Response Comparison: r = %d',r));
    xlabel('Time');
    ylabel('Tip Deflection');

    legend('Ten-mode reference','Assumed Modes','POD', ...
           'Location','best');
    grid on;
end

%% plot relative tip-response errors
figure('Theme','dark','Color','k');

plot(1:3,errAssumed,'ro-','LineWidth',1.5);
hold on;
plot(1:3,errPOD,'cs-','LineWidth',1.5);

xlabel('Number of Modes (r)');
ylabel('Relative Tip-Response Error (%)');
title('Assumed Modes vs. POD-Galerkin');
legend('Assumed Modes','POD','Location','best');
xticks(1:3);
grid on;
