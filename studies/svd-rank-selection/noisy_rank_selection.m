clear;
clc;
close all;

%% parameters

n = 400;
m = 100;

rTrue = 4;
sigmaNoise = 0.1;

beta = m/n;

sigmaSignal = [52 31 18 6.8];

numTrials = 50;

%% threshold parameters

% Gavish-Donoho threshold (known noise)

lambda = sqrt(2*(beta+1) + ...
    8*beta/((beta+1) + sqrt(beta^2+14*beta+1)));

tauKnown = lambda*sqrt(n)*sigmaNoise;

% Gavish-Donoho threshold (unknown noise)

omega = 0.56*beta^3 - 0.95*beta^2 ...
      + 1.82*beta + 1.43;

% noise-bulk edge

noiseEdge = sigmaNoise*(sqrt(n)+sqrt(m));

%% rank selection methods

methodNames = {
    '90% Energy'
    '99% Energy'
    'GD Known Noise'
    'GD Unknown Noise'
};

rankResults = zeros(numTrials,4);

%% repeat experiment for 50 random seeds

for seed = 1:numTrials

    rng(seed);

    % generate orthonormal matrices

    [U0,~] = qr(randn(n,rTrue),0);
    [V0,~] = qr(randn(m,rTrue),0);

    % construct rank-4 matrix

    X0 = U0*diag(sigmaSignal)*V0';

    % add Gaussian measurement noise

    X = X0 + sigmaNoise*randn(n,m);

    %% compute SVD

    [U,S,V] = svd(X,'econ');

    s = diag(S);

    %% energy criterion

    E = cumsum(s.^2)/sum(s.^2);

    r90 = find(E >= 0.90,1,'first');
    r99 = find(E >= 0.99,1,'first');

    %% Gavish-Donoho (known Noise)

    rGD = sum(s > tauKnown);

    %% Gavish-Donoho (unknown Noise)

    sigmaMed = median(s);

    tauMed = omega*sigmaMed;

    rMed = sum(s > tauMed);

    %% store rank results

    ranks = [r90 r99 rGD rMed];

    rankResults(seed,:) = ranks;

    %% report and plot first experiment

    if seed == 1

        fprintf('----- Seed 1 Results -----\n');

        fprintf('Known Noise Threshold: %.4f\n',tauKnown);
        fprintf('Median Threshold: %.4f\n',tauMed);
        fprintf('Noise-Bulk Edge: %.4f\n\n',noiseEdge);

        %% reconstruction errors

        errors = zeros(4,1);

        for j = 1:4

            r = ranks(j);

            % rank-r reconstruction

            if r == 0
                Xr = zeros(n,m);
            else
                Xr = U(:,1:r)*S(1:r,1:r)*V(:,1:r)';
            end

            % relative Frobenius error against clean data

            errors(j) = norm(X0-Xr,'fro')/norm(X0,'fro');

        end

        %% display results table

        resultsTable = table(methodNames,ranks',errors, ...
            'VariableNames', ...
            {'Method','Rank','RelativeError'});

        disp(resultsTable);

        %% plot singular value spectrum

        figure('Theme','dark','Color','k');

        semilogy(1:length(s),s,'w.-','LineWidth',1.2);

        hold on;

        yline(tauKnown,'r--','Known Noise Threshold');
        yline(tauMed,'c-.','Median Threshold');
        yline(noiseEdge,'g:','Noise-Bulk Edge');

        xlabel('Singular Value Index');
        ylabel('Singular Value (Log Scale)');

        title('Singular Value Spectrum of Noisy Matrix');

        grid on;
        xlim([1 m]);

        hold off;

    end

end

%% count correct rank identifications

correctCounts = sum(rankResults == rTrue,1)';

%% display 50-trial results

fprintf('\n----- Results Across 50 Random Seeds -----\n');

countTable = table(methodNames,correctCounts, ...
    'VariableNames', ...
    {'Method','CorrectRankCount'});

disp(countTable);
