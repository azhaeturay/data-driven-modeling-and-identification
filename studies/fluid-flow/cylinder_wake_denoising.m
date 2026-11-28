% proper orthogonal decomposition of cylinder wake flow

clear;
clc;
close all;

%% load data and compute SVD

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
data_file = getenv('VORTALL_FILE');
if isempty(data_file)
    data_file = fullfile(root,'data','VORTALL.mat');
end
assert(isfile(data_file),'Set VORTALL_FILE or place VORTALL.mat in data/.');
data = load(data_file,'VORTALL');
assert(isfield(data,'VORTALL') && isequal(size(data.VORTALL),[89351 151]), ...
    'Expected an 89351-by-151 VORTALL snapshot matrix.');
X = data.VORTALL;

[n,m] = size(X);

nx = 449;
ny = 199;

% economy SVD
[U,S,V] = svd(X,'econ');

% singular values
sigma = diag(S);

% cumulative energy
E = cumsum(sigma.^2)/sum(sigma.^2);

fprintf('Data Dimensions: %d x %d\n',n,m);
fprintf('Standard Deviation of X: %.6f\n\n',std(X(:)));


%% snapshots and energy

% display snapshots 1 and 75

snapshots = [1 75];

% blue-white-red diverging colormap
half = 128;

bwr = [linspace(0,1,half)', ...
       linspace(0,1,half)', ...
       ones(half,1); ...
       ones(half,1), ...
       linspace(1,0,half)', ...
       linspace(1,0,half)'];

figure('Theme','dark','Color','k');

tiledlayout(1,2);

for j = 1:2

    k = snapshots(j);

    nexttile;

    imagesc(reshape(X(:,k),nx,ny));

    axis image off;
    clim([-5 5]);
    colorbar;

    title(sprintf('Snapshot %d',k));

end

colormap(bwr);


% singular value spectrum and cumulative energy

figure('Theme','dark','Color','k');

tiledlayout(1,2);

nexttile;

semilogy(1:m,sigma,'w.-','LineWidth',1.2);

xlabel('Singular Value Index');
ylabel('Singular Value');
title('Clean Singular Value Spectrum');

grid on;

nexttile;

plot(1:m,E,'c','LineWidth',1.5);

xlabel('Rank r');
ylabel('Cumulative Energy E(r)');
title('Clean Cumulative Energy');

ylim([0 1.05]);
grid on;


% energy-based ranks

r90 = find(E >= 0.90,1,'first');
r99 = find(E >= 0.99,1,'first');
r999 = find(E >= 0.999,1,'first');

fprintf('----- CLEAN ENERGY RANKS -----\n');

fprintf('90%% Energy Rank: %d\n',r90);
fprintf('99%% Energy Rank: %d\n',r99);
fprintf('99.9%% Energy Rank: %d\n\n',r999);


%% first six POD modes

% plot spatial modes

figure('Theme','dark','Color','k');

tiledlayout(2,3);

for i = 1:6

    modeShape = reshape(U(:,i),nx,ny);

    nexttile;

    imagesc(modeShape);

    axis image off;

    % symmetric color limits for each normalized mode
    modeLim = max(abs(modeShape(:)));

    clim([-modeLim modeLim]);

    colorbar;

    title(sprintf('POD Mode %d',i));

end

colormap(bwr);


% plot temporal coefficients

figure('Theme','dark','Color','k');

tiledlayout(2,3);

for i = 1:6

    % temporal coefficient a_i(t_k) = sigma_i * V(k,i)
    ai = sigma(i)*V(:,i);

    nexttile;

    plot(1:m,ai,'w','LineWidth',1.2);

    xlabel('Snapshot Index');
    ylabel('Coefficient');

    title(sprintf('Temporal Coefficient %d',i));

    grid on;

end


% display first singular values for comparison

fprintf('----- FIRST TEN SINGULAR VALUES -----\n');

disp(sigma(1:10));


%% add white noise

rng(1);

sn = 0.5;

Y = X + sn*randn(n,m);

% SVD of noisy matrix

[Uy,Sy,Vy] = svd(Y,'econ');

sigmaY = diag(Sy);

% noise-bulk edge

noiseEdge = sn*(sqrt(n)+sqrt(m));

% clean singular values above noise-bulk edge

cleanAbove = find(sigma > noiseEdge);

fprintf('----- NOISE ANALYSIS -----\n');

fprintf('Noise Standard Deviation: %.4f\n',sn);
fprintf('Data Standard Deviation: %.4f\n',std(X(:)));
fprintf('Noise-Bulk Edge: %.4f\n',noiseEdge);

fprintf('Clean Singular Values Above Edge: %d\n\n', ...
    numel(cleanAbove));


% compare clean and noisy singular values

figure('Theme','dark','Color','k');

semilogy(1:m,sigma,'w-','LineWidth',1.5);

hold on;

semilogy(1:m,sigmaY,'c-','LineWidth',1.5);

yline(noiseEdge,'r--','Noise-Bulk Edge', ...
    'LineWidth',1.2);

xlabel('Singular Value Index');
ylabel('Singular Value (Log Scale)');

title('Clean vs Noisy Singular Value Spectrum');

legend('Clean','Noisy','Noise-Bulk Edge', ...
    'Location','best');

grid on;
hold off;


%% rank selection methods

% energy criteria for noisy matrix

EY = cumsum(sigmaY.^2)/sum(sigmaY.^2);

r90Y = find(EY >= 0.90,1,'first');
r99Y = find(EY >= 0.99,1,'first');


% aspect ratio

beta = m/n;


% Gavish-Donoho known-noise threshold

lambda = sqrt(2*(beta+1) + ...
    8*beta/((beta+1)+sqrt(beta^2+14*beta+1)));

tauKnown = lambda*sqrt(n)*sn;

rGD = sum(sigmaY > tauKnown);


% Gavish-Donoho unknown-noise threshold

omega = 0.56*beta^3 - 0.95*beta^2 ...
      + 1.82*beta + 1.43;

sigmaMed = median(sigmaY);

tauMed = omega*sigmaMed;

rMed = sum(sigmaY > tauMed);


% report thresholds and ranks

fprintf('----- RANK SELECTION -----\n');

fprintf('Beta: %.6f\n',beta);
fprintf('Lambda(Beta): %.6f\n',lambda);
fprintf('Omega(Beta): %.6f\n',omega);

fprintf('Known-Noise Threshold: %.4f\n',tauKnown);
fprintf('Median Threshold: %.4f\n\n',tauMed);

fprintf('90%% Energy Rank: %d\n',r90Y);
fprintf('99%% Energy Rank: %d\n',r99Y);
fprintf('GD Known-Noise Rank: %d\n',rGD);
fprintf('GD Unknown-Noise Rank: %d\n\n',rMed);


% plot noisy spectrum with thresholds

figure('Theme','dark','Color','k');

semilogy(1:m,sigmaY,'w.-','LineWidth',1.2);

hold on;

yline(tauKnown,'r--','Known Noise Threshold');
yline(tauMed,'c-.','Median Threshold');
yline(noiseEdge,'g:','Noise-Bulk Edge');

xlabel('Singular Value Index');
ylabel('Singular Value (Log Scale)');

title('Noisy Spectrum and Rank Thresholds');

grid on;
hold off;


%% reconstruction errors

methodNames = {
    '90% Energy'
    '99% Energy'
    'GD Known Noise'
    'GD Unknown Noise'
    'No Truncation'
};

ranks = [r90Y; r99Y; rGD; rMed; m];

relativeError = zeros(length(ranks),1);

% store reconstructions needed for visualization
Ygd = [];
Y99 = [];

for j = 1:length(ranks)

    r = ranks(j);

    if r == 0

        Yr = zeros(n,m);

    elseif r == m

        % full-rank reconstruction is Y itself
        Yr = Y;

    else

        % rank-r truncated SVD
        Yr = Uy(:,1:r)*Sy(1:r,1:r)*Vy(:,1:r)';

    end

    % error relative to original clean data
    relativeError(j) = norm(X-Yr,'fro')/norm(X,'fro');

    % save selected reconstructions
    if j == 2
        Y99 = Yr;
    elseif j == 3
        Ygd = Yr;
    end

end


% display results table

fprintf('----- RECONSTRUCTION ERRORS -----\n');

resultsTable = table(methodNames,ranks,relativeError, ...
    'VariableNames', ...
    {'Method','Rank','RelativeError'});

disp(resultsTable);


%% visualize snapshot 75 reconstructions

k = 75;

figure('Theme','dark','Color','k');

tiledlayout(2,2);

% original clean snapshot
nexttile;

imagesc(reshape(X(:,k),nx,ny));

axis image off;
clim([-5 5]);
colorbar;

title('Original Clean Snapshot');


% noisy snapshot
nexttile;

imagesc(reshape(Y(:,k),nx,ny));

axis image off;
clim([-5 5]);
colorbar;

title('Noisy Snapshot');


% Gavish-Donoho reconstruction
nexttile;

imagesc(reshape(Ygd(:,k),nx,ny));

axis image off;
clim([-5 5]);
colorbar;

title(sprintf('GD Reconstruction (r=%d)',rGD));


% 99% energy reconstruction
nexttile;

imagesc(reshape(Y99(:,k),nx,ny));

axis image off;
clim([-5 5]);
colorbar;

title(sprintf('99%% Energy Reconstruction (r=%d)',r99Y));

colormap(bwr);
