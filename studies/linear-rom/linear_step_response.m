clear; clc; close all;

%% full-order system
A = [-6  1  0;
      1 -2  2;
      0  2 -6];

b = [0; 0; 3];
c = b;

u1 = [1; 2; 2]/3;
u2 = [2; 1; -2]/3;

Phi = {u1, [u1 u2]};

%% verify eigenvalues and steady states
xss = -(A\b);
yss = c'*xss;

disp('Full-order eigenvalues:')
disp(sort(eig(A)))

fprintf('Full steady-state output = %.6f\n', yss);

for r = 1:2
    P = Phi{r};

    Ar = P'*A*P;
    br = P'*b;

    ass = -(Ar\br);
    xhss = P*ass;
    xpss = P*(P'*xss);

    errROM = norm(xss-xhss)/norm(xss)*100;
    errProj = norm(xss-xpss)/norm(xss)*100;

    fprintf('\nROM r = %d\n', r);
    disp('Reduced eigenvalues:')
    disp(sort(eig(Ar)))

    fprintf('Output ss = %.6f\n', c'*xhss);
    fprintf('State error = %.4f%%\n', errROM);
    fprintf('Projection error = %.4f%%\n', errProj);
end

%% simulate full-order step response
tspan = linspace(0,3,601)';

[t,X] = ode45(@(~,x) A*x+b, ...
              tspan, zeros(3,1));

y = X*c;

% avoid division by zero at t = 0
denX = sqrt(sum(X.^2,2));
denY = abs(y);

denX(1) = NaN;
denY(1) = NaN;

%% simulate ROMs and compute errors
YROM = cell(1,2);
errState = cell(1,2);
errProj = cell(1,2);
errOutput = cell(1,2);

for r = 1:2
    P = Phi{r};

    Ar = P'*A*P;
    br = P'*b;

    [~,a] = ode45(@(~,z) Ar*z+br, ...
                  tspan, zeros(r,1));

    % lift ROM back into full state space
    Xhat = a*P';
    YROM{r} = Xhat*c;

    % orthogonal projection
    Xproj = X*(P*P');

    % relative errors (%)
    errState{r} = 100*sqrt( ...
        sum((X-Xhat).^2,2))./denX;

    errProj{r} = 100*sqrt( ...
        sum((X-Xproj).^2,2))./denX;

    errOutput{r} = 100*abs( ...
        y-YROM{r})./denY;

    fprintf('\nAt t = 3, r = %d:\n', r);
    fprintf('ROM output = %.6f\n', YROM{r}(end));
    fprintf('Output error = %.4f%%\n', errOutput{r}(end));
    fprintf('State error = %.4f%%\n', errState{r}(end));
    fprintf('Projection error = %.4f%%\n', errProj{r}(end));
end

fprintf('\nFull output at t = 3: %.6f\n', y(end));

%% plot results
figure('Theme','dark','Color','k');

subplot(3,1,1)
plot(t,y,'y-', ...
     t,YROM{1},'c--', ...
     t,YROM{2},'r-.','LineWidth',1.5);
xlabel('Time (s)');
ylabel('Output');
title('Full vs. Reduced-Order Step Responses');
legend('Full','ROM r=1','ROM r=2', ...
       'Location','best');
grid on;

subplot(3,1,2)
plot(t,errState{1},'c-', ...
     t,errProj{1},'c--', ...
     t,errState{2},'r-', ...
     t,errProj{2},'r--','LineWidth',1.5);
xlabel('Time (s)');
ylabel('Relative Error (%)');
title('State Errors vs. Projection Errors');
legend('ROM r=1','Projection r=1', ...
       'ROM r=2','Projection r=2', ...
       'Location','best');
grid on;

subplot(3,1,3)
plot(t,errOutput{1},'c--', ...
     t,errOutput{2},'r-.','LineWidth',1.5);
xlabel('Time (s)');
ylabel('Output Error (%)');
title('Relative Output Errors');
legend('ROM r=1','ROM r=2','Location','best');
grid on;
