clear; clc; close all;

%% full-order system
K = (3/13)*[80 -46  12;
           -46  44 -16;
            12 -16   7];

Phi = [0.137  0.574;
       0.465  0.682;
       0.875 -0.453];

tspan = linspace(0,40,4001)';
opts = odeset('RelTol',1e-10,'AbsTol',1e-12);

%% verify reduced stiffness and frequencies
Khat = Phi'*K*Phi;
Mhat = Phi'*Phi;

disp('Reduced stiffness matrix:');
disp(Khat);

disp('Reduced natural frequencies:');
disp(sort(sqrt(eig(Khat,Mhat))));

%% run both loading cases
figure('Theme','dark','Color','k');

for k = 1:2

    % case 1: tip load e3
    % case 2: middle load e2
    F = zeros(3,1);

    if k == 1
        F(3) = 1;
        loadName = 'Tip Load e3';
    else
        F(2) = 1;
        loadName = 'Middle Load e2';
    end

    %% full-order simulation
    fullODE = @(~,z) [z(4:6);
                      F-K*z(1:3)];

    [t,Z] = ode45(fullODE,tspan,zeros(6,1),opts);

    Q = Z(:,1:3);

    %% reduced-order simulations
    Qhat = cell(1,2);

    fprintf('\n--- %s ---\n',loadName);

    for r = 1:2

        P = Phi(:,1:r);

        Mr = P'*P;
        Kr = P'*K*P;
        fr = P'*F;

        reducedODE = @(~,z) [z(r+1:2*r);
                    Mr\(fr-Kr*z(1:r))];

        [~,Zr] = ode45(reducedODE,tspan, ...
                       zeros(2*r,1),opts);

        % lift reduced states back to 3D
        Qhat{r} = Zr(:,1:r)*P';

        %% relative errors over full time history
        stateErr = 100*norm(Q-Qhat{r},'fro') ...
                       /norm(Q,'fro');

        tipErr = 100*norm(Q(:,3)-Qhat{r}(:,3)) ...
                     /norm(Q(:,3));

        % relative state error at final time
        finalErr = 100*norm(Q(end,:)-Qhat{r}(end,:)) ...
                        /norm(Q(end,:));

        fprintf('\nROM r = %d\n',r);
        fprintf('State history error: %.4f%%\n',stateErr);
        fprintf('Tip response error: %.4f%%\n',tipErr);
        fprintf('Final state error: %.4f%%\n',finalErr);

    end

    %% plot tip responses
    subplot(2,2,2*k-1);

    plot(t,Q(:,3),'y-','LineWidth',1.5);
    hold on;
    plot(t,Qhat{1}(:,3),'c--','LineWidth',1.2);
    plot(t,Qhat{2}(:,3),'r-.','LineWidth',1.2);

    title(['Tip Response: ' loadName]);
    xlabel('Time');
    ylabel('Tip Displacement');
    legend('Full','ROM r=1','ROM r=2', ...
           'Location','best');
    grid on;

    %% plot instantaneous absolute state errors
    subplot(2,2,2*k);

    err1 = sqrt(sum((Q-Qhat{1}).^2,2));
    err2 = sqrt(sum((Q-Qhat{2}).^2,2));

    plot(t,err1,'c--','LineWidth',1.3);
    hold on;
    plot(t,err2,'r-.','LineWidth',1.3);

    title(['State Errors: ' loadName]);
    xlabel('Time');
    ylabel('Absolute State Error');
    legend('ROM r=1','ROM r=2', ...
           'Location','best');
    grid on;

end
