function test_identification()
% Noise-free algorithm checks, independent of eigenvector scaling and order.
X = [1 0.5;0 0.5];
Xp = [0.5 0;0.5 0.5];
[lam,Phi,b] = exactdmd(X,Xp,2);
A = Xp/X;
assert(norm(A*Phi-Phi*diag(lam),'fro') < 1e-12);
assert(norm(Phi*b-X(:,1)) < 1e-12);

X = [1 0.8 0.88;0 0.6 0.16];
Xp = [0.8 0.88 0.768;0.6 0.16 -1.224];
u = [1 0 -1];
[Ar,Br,U] = dmdc(X,Xp,u,3,2);
assert(norm(U*Ar*U'-[0.8 0.4;-0.4 0.8],'fro') < 1e-12);
assert(norm(U*Br-[0;1]) < 1e-12);

X = [3 0;0 1;0 0];
[U,s,V] = snapshot_svd(X,2);
assert(norm(U*diag(s)*V'-X,'fro') < 1e-12);
disp('Identification and snapshot checks passed.');
end
