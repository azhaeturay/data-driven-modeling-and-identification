# Verification record

All thirteen study drivers and the reusable-function tests ran on November 26, 2026, in MATLAB R2026a Update 5 on Apple silicon. The wake run used the course vorticity matrix identified in the [data guide](../data/README.md). Results were compared with the numerical tables in the original coursework.

| Study | Reference quantity | R2026a result |
|---|---|---:|
| Clean cylinder wake | Matrix dimensions and first rank reaching 99% squared singular-value energy | 89,351 × 151 and 7 modes |
| Noisy wake | Relative Frobenius error of the full noisy field | 44.731215% |
| Thresholded wake | Same error after known-noise or median-based hard thresholding | 11.298646% at rank 7 |
| Cantilever under a tip step load | Rank-three POD tip history against the ten-mode history | 0.0175% relative time-history error |
| Two-state DMDc | Conjugate discrete-time poles at 2% measurement noise | 0.7992893 ± 0.4006661i |
| Generating state matrix | True conjugate discrete-time poles | 0.8000000 ± 0.4000000i |
| Three-state DMD | Normalized eigenvector residual for the positive pole, exact and projected modes | 0 and 0.4082483 |
| 100-state DMD, rank 4 | Largest exact-mode residual against fitted and generating operators | 5.1403 × 10⁻¹⁶ and 0.69085 |

The noisy and thresholded reconstructions are compared to the *same* clean wake matrix. The 99% clean-data rank and the noisy hard-threshold rank happen to agree. They come from different criteria. The cantilever basis and the reduced response use the same load. The controlled state replay uses the original input and initial state. None of these three metrics measures performance on a held-out experiment.

## Reproduce the checks

From a fresh MATLAB session in the repository root, run each block in the command window. Seeded studies use the generator sequence associated with ordinary MATLAB sessions. The reference run used the Mersenne Twister. The tolerances below account for the rounding of the original results.

```matlab
setup_identification();
rng(0,'twister')
test_identification
main
assert(max(abs(real(lam60)-0.7993)) < 5e-5)
assert(max(abs(abs(imag(lam60))-0.4007)) < 5e-5)
assert(prod(imag(lam60)) < 0)
```

```matlab
cantilever_pod_galerkin
assert(abs(errPOD(3)-0.0175) < 5e-5)   % percentage points
dmd_mode_residuals
assert(R_exact < 1e-12 && abs(R_projected-0.4082) < 5e-5)
```

With the authorized wake input available, run the following additional check.

```matlab
cylinder_wake_denoising
assert(isequal(size(X),[89351 151]))
assert(r99 == 7 && E(6) < 0.99 && E(7) >= 0.99)
assert(rGD == 7 && rMed == 7)
assert(abs(100*relativeError(5) - 44.731) < 0.0005)
assert(all(abs(100*relativeError(3:4) - 11.299) < 0.0005))
```

The unit checks exercise noise-free state/input matrix recovery, DMD eigenpairs and initial amplitudes, and reconstruction by the method of snapshots. Eigenvector signs, ordering, and roundoff-level residuals may vary by platform. The two-sensor DMD plot includes a time extrapolation beyond its fit interval. It has no independent observed trajectory over the extension.
