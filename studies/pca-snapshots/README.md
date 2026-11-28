# PCA and the method of snapshots

Run `setup_identification`. [principal_axes_sampling.m](principal_axes_sampling.m) rotates and scales a Gaussian cloud, translates it, centers the samples, and computes the SVD of $X_c/\sqrt n$. It uses the $n/(n-1)$ correction to compare variances with MATLAB’s `pca` and compares the estimated axes for 50 and 10,000 samples. Axis direction is sign-ambiguous, so alignment uses absolute dot products.

[compare_snapshot_modes.m](compare_snapshot_modes.m) demonstrates the original Gram-matrix calculation on a small deterministic rank-three matrix. It compares eigenvectors of $X^TX$ lifted by $u_i=Xv_i/\sigma_i$ against direct SVD. The original coursework used face images. This example uses a numerical matrix and reports only metrics computed for that input. Very small singular values are harder to resolve through the Gram matrix because forming it squares the condition number.
