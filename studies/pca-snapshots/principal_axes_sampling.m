%% PCA computation
clear all;
close all;
clc

rng(1);
n = 10000;

% generate standard normal samples
Z = randn(2,n);

% scale and rotate the cloud
theta = pi/3;
D = diag([2, 0.5]);
R = [cos(theta), -sin(theta);
    sin(theta),  cos(theta)];

% shift center to (2,1)
X = R*D*Z + [2;1];

% mean-center the data
xbar = mean(X,2);
B = X - xbar;

% perform PCA using economy SVD
[U,S,V] = svd(B/sqrt(n),'econ');

% display the principal directions and values
disp('Principal directions:');
disp(U);

disp('Singular values:');
disp(diag(S));


%% PCA visualization

% extract the singular values
sigma = diag(S);

% generate points around a unit circle
t = linspace(0, 2*pi, 400);
circle = [cos(t); sin(t)];

% plot the original data cloud
figure('Theme','dark','Color','k');
hold on;
hCloud = plot(X(1,:), X(2,:), '.', ...
    'Color', [0.7 0.7 0.7], 'MarkerSize', 3);

% plot 1, 2, and 3 standard deviation ellipses
for k = 1:3
    ellipse = xbar + k*U*diag(sigma)*circle;

    hEllipse(k) = plot(ellipse(1,:), ellipse(2,:), ...
        'LineWidth', 1.5);
end

% plot principal axes scaled by their singular values
axis1 = xbar + sigma(1)*U(:,1)*[-1 1];
axis2 = xbar + sigma(2)*U(:,2)*[-1 1];

hAxis1 = plot(axis1(1,:), axis1(2,:), 'r-', ...
    'LineWidth', 2.5);

hAxis2 = plot(axis2(1,:), axis2(2,:), 'c-', ...
    'LineWidth', 2.5);

% mark the mean of the data
plot(xbar(1), xbar(2), 'wo', ...
    'MarkerFaceColor', 'w', 'HandleVisibility', 'off');

% format the figure
axis equal;
grid on;
xlabel('x_1');
ylabel('x_2');
title('PCA of 2D Gaussian Data');

legend([hCloud, hEllipse, hAxis1, hAxis2], ...
    {'Data Points', '1\sigma Ellipse', ...
    '2\sigma Ellipse', '3\sigma Ellipse', ...
    'First Principal Axis', 'Second Principal Axis'}, ...
    'Location', 'best');

hold off;


%% variance verification and sample size

% compare SVD variances with MATLAB's built-in PCA
% since SVD was performed on B/sqrt(n), correct for
% the sample covariance divisor (n-1)

variance_SVD = (n/(n-1)) * sigma.^2;

% MATLAB PCA expects observations as rows
[coeff, scores, latent] = pca(X');

fprintf('Variance Comparison (n = 10000):\n');
fprintf('Component    SVD Variance    PCA Variance\n');

for k = 1:2
    fprintf('    %d          %.6f        %.6f\n', ...
        k, variance_SVD(k), latent(k));
end

%% repeat PCA with n = 50

n50 = 50;

% generate, scale, rotate, and shift 50 points
Z50 = randn(2,n50);
X50 = R*D*Z50 + [2;1];

% mean-center the data
xbar50 = mean(X50,2);
B50 = X50 - xbar50;

% perform economy SVD
[U50,S50,V50] = svd(B50/sqrt(n50),'econ');
sigma50 = diag(S50);

% display singular values
fprintf('\nSingular Value Comparison:\n');
fprintf('Component    n = 10000    n = 50\n');

for k = 1:2
    fprintf('    %d          %.4f       %.4f\n', ...
        k, sigma(k), sigma50(k));
end

% compare principal directions with theoretical rotation
fprintf('\nPrincipal Direction Alignment:\n');

for k = 1:2
    alignment10000 = abs(dot(U(:,k),R(:,k)));
    alignment50 = abs(dot(U50(:,k),R(:,k)));

    fprintf('Axis %d: n=10000: %.4f, n=50: %.4f\n', ...
        k, alignment10000, alignment50);
end

% visualize both sample sizes
figure('Theme','dark','Color','k');

subplot(1,2,1);
plot(X(1,:),X(2,:),'.');
axis equal;
grid on;
xlabel('x_1');
ylabel('x_2');
title('n = 10000');

subplot(1,2,2);
plot(X50(1,:),X50(2,:),'o');
axis equal;
grid on;
xlabel('x_1');
ylabel('x_2');
title('n = 50');

sgtitle('Effect of Sample Size on PCA');
