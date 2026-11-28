# SVD approximation and rank selection

Run `setup_identification`, then [truncated_svd_errors.m](truncated_svd_errors.m). A three-state symmetric matrix gives a direct check of the Eckart–Young errors. The discarded spectral norm is $\sigma_{r+1}$ and the Frobenius error is the square root of the sum of squared discarded singular values.

[noisy_rank_selection.m](noisy_rank_selection.m) embeds four singular values in a 400 × 100 matrix and adds white Gaussian noise. Across seeds 1–50 it compares 90% and 99% energy cutoffs with known-noise and median-based hard thresholds. Read `countTable` to see how often each method selects the planted rank. The threshold argument assumes the noise model used in the simulation.
