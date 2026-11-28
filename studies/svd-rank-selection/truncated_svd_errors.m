clear;
clc;
close all;

%% define matrix

A = [ 2 -1  0;
    -1  2 -1;
    0 -1  2];

%% compute SVD

[U,S,V] = svd(A);

sigma = diag(S);

fprintf('Singular Values:\n');
disp(sigma);

fprintf('Rank of A: %d\n\n', rank(A));

%% rank-1 and rank-2 approximations

for k = 1:2

    Ak = U(:,1:k)*S(1:k,1:k)*V(:,1:k)';

    % actual errors
    err2 = norm(A-Ak);
    errF = norm(A-Ak,'fro');

    % Eckart-Young predicted errors
    predicted2 = sigma(k+1);
    predictedF = sqrt(sum(sigma(k+1:end).^2));

    % cumulative energy
    E = sum(sigma(1:k).^2)/sum(sigma.^2);

    % relative Frobenius error
    relErr = errF/norm(A,'fro');

    fprintf('----- Rank-%d Approximation -----\n',k);

    fprintf('Ak:\n');
    disp(Ak);

    fprintf('Spectral Error: %.6f\n',err2);
    fprintf('Predicted Spectral Error: %.6f\n',predicted2);

    fprintf('Frobenius Error: %.6f\n',errF);
    fprintf('Predicted Frobenius Error: %.6f\n',predictedF);

    fprintf('Cumulative Energy: %.4f%%\n',100*E);

    fprintf('Relative Frobenius Error: %.6f\n',relErr);
    fprintf('sqrt(1-E): %.6f\n\n',sqrt(1-E));

end

%% alternative rank-1 approximation

e2 = [0;1;0];

C = A*e2*e2';

errC2 = norm(A-C);
errCF = norm(A-C,'fro');

fprintf('----- Alternative Rank-1 Approximation -----\n');

fprintf('C:\n');
disp(C);

fprintf('Spectral Error of C: %.6f\n',errC2);
fprintf('Frobenius Error of C: %.6f\n',errCF);

%% compare rank-1 approximation errors

A1 = U(:,1)*S(1,1)*V(:,1)';

fprintf('\n----- Comparison -----\n');

fprintf('A1 Spectral Error: %.6f\n',norm(A-A1));
fprintf('C Spectral Error: %.6f\n',errC2);

fprintf('A1 Frobenius Error: %.6f\n',norm(A-A1,'fro'));
fprintf('C Frobenius Error: %.6f\n',errCF);
