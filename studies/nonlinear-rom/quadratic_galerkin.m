clear; clc; close all;

%% full nonlinear system
A = -diag([1 1 2]);
B = [0; 0; 1];

H = [0  0  0   0  0  1/2  0  1/2  0;
     0  0  1/2 0  0  0    1/2 0  0;
     0 -1  0  -1  0  0    0   0  0];

%% Galerkin projection basis
Phi = [1/sqrt(2)  0;
       1/sqrt(2)  0;
       0          1];

%% compute reduced matrices
Ah = Phi'*A*Phi;
Bh = Phi'*B;
Hh = Phi'*H*kron(Phi,Phi);

disp('Reduced A matrix:');
disp(Ah);

disp('Reduced B matrix:');
disp(Bh);

disp('Reduced H matrix:');
disp(Hh);

%% define full and reduced equations (w = 1)
fFull = @(t,x) A*x + B + H*kron(x,x);

fROM = @(t,a) Ah*a + Bh + Hh*kron(a,a);

%% initial conditions and time
X0 = [0.5 0.5 0;
      0.5 0.4 0];

tspan = linspace(0,10,1001);
opts = odeset('RelTol',1e-10,'AbsTol',1e-12);

figure('Theme','dark','Color','k');

for k = 1:2

    x0 = X0(k,:)';
    a0 = Phi'*x0;

    %% full-order simulation
    [t,X] = ode45(fFull,tspan,x0,opts);

    %% reduced-order simulation
    [~,a] = ode45(fROM,tspan,a0,opts);

    % lift ROM solution into 3D space
    Xhat = a*Phi';

    % orthogonal projection of full trajectory
    Xproj = (X*Phi)*Phi';

    %% state errors
    errROM = sqrt(sum((X-Xhat).^2,2));
    errProj = sqrt(sum((X-Xproj).^2,2));

    stateNorm = sqrt(sum(X.^2,2));
    relErr = 100*errROM./stateNorm;

    %% difference between x1 and x2
    d = X(:,1)-X(:,2);

    %% numerical results
    fprintf('\n--- Case %d ---\n',k);

    fprintf('Initial state:\n');
    disp(x0);

    fprintf('Full state at t=10:\n');
    disp(X(end,:)');

    fprintf('ROM state at t=10:\n');
    disp(Xhat(end,:)');

    fprintf('Initial state error: %.8e\n',errROM(1));
    fprintf('Final state error:   %.8e\n',errROM(end));
    fprintf('Final relative error: %.6f%%\n',relErr(end));
    fprintf('Maximum state error: %.8e\n',max(errROM));
    fprintf('Final projection error: %.8e\n',errProj(end));

    fprintf('x1-x2 at t=10: %.8e\n',d(end));

    %% plot state trajectories
    subplot(2,2,2*k-1)

    plot(t,X(:,1),'c-', ...
         t,X(:,2),'r-', ...
         t,X(:,3),'y-', ...
         'LineWidth',1.4);
    hold on;

    plot(t,Xhat(:,1),'c--', ...
         t,Xhat(:,2),'r--', ...
         t,Xhat(:,3),'y--', ...
         'LineWidth',1.2);

    xlabel('Time');
    ylabel('State');
    title(sprintf('Case %d: Full vs. ROM',k));
    legend('x_1','x_2','x_3', ...
           'ROM x_1','ROM x_2','ROM x_3', ...
           'Location','best');
    grid on;

    %% plot ROM and projection errors
    subplot(2,2,2*k)

    semilogy(t,max(errROM,1e-14),'r-', ...
             t,max(errProj,1e-14),'c--', ...
             'LineWidth',1.5);

    xlabel('Time');
    ylabel('Absolute State Error');
    title(sprintf('Case %d: State Errors',k));
    legend('ROM Error','Projection Error', ...
           'Location','best');
    grid on;

end
