# Cylinder-wake POD and denoising

Configure the authorized [input matrix](../../data/README.md). Run `setup_identification`, then [cylinder_wake_denoising.m](cylinder_wake_denoising.m). A snapshot is a vorticity field sampled at 89,351 points. The script reshapes each column to 449 × 199 in MATLAB column-major order. There are 151 temporal snapshots.

The clean uncentered spectrum reaches 99% squared singular-value energy at rank 7. The script adds Gaussian noise with standard deviation 0.5 using `rng(1)` and retains singular values above the Gavish–Donoho threshold. Both the supplied noise-level threshold and the median-based estimate select rank 7.

| Rule on noisy snapshots | Retained rank | Relative Frobenius error against clean snapshots |
|---|---:|---:|
| 90% energy | 59 | 28.480% |
| 99% energy | 142 | 43.472% |
| Known noise | 7 | 11.299% |
| Median-based estimate | 7 | 11.299% |
| Full noisy matrix | 151 | 44.731% |

The high energy cutoffs retain many noise-dominated directions. Compare the same selected snapshot in the clean, noisy, and reconstructed fields. The table uses $100\lVert X-\hat X\rVert_F/\lVert X\rVert_F$. The original percentages are rounded from printed fractions. The script allocates several full snapshot arrays, each approximately 108 MB in double precision.
