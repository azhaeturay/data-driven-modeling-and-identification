# Data-Driven Modeling & System Identification

I used simulation snapshots to reconstruct a noisy cylinder wake, reduce a cantilever beam model, and identify the dynamics of a controlled system. Each study compares the fitted model with a known field, reference response, or generating state matrix.

| Study | Result reproduced in MATLAB R2026a |
|---|---|
| Cylinder-wake denoising | Seven POD modes capture at least 99% of the clean matrix’s squared singular-value energy. Hard thresholding the noisy matrix reduces relative reconstruction error from **44.731% to 11.299%**. |
| Cantilever dynamics | A three-coordinate POD–Galerkin model gives **0.0175%** relative tip-response error against a ten-mode reference under the same applied load. |
| Controlled system identification | At 2% measurement noise, DMDc identifies **0.7993 ± 0.4007i**, compared with the true discrete eigenvalues **0.8000 ± 0.4000i**. |

![Cantilever reference, assumed-mode and POD tip displacement histories at ranks one through three](figures/cantilever_tip_response.png)

## Run a demonstration

Open the repository root in a fresh MATLAB session. The original study drivers clear workspace variables and close figures. The default demo generates its own data, fits a two-state model, and replays the input sequence used for identification.

```matlab
main
test_identification
```

The replay figure is exported to `results/controlled_system_replay.pdf`. To run the structural study or evaluate mode residuals separately, use the following commands.

```matlab
setup_identification();
cantilever_pod_galerkin
dmd_mode_residuals
```

## Studies and mathematical framework

| Study | Implementation |
|---|---|
| [SVD and rank selection](studies/svd-rank-selection/README.md) | Truncated-SVD approximation errors, energy cutoffs, known-noise and median-based singular-value thresholds. |
| [Fluid-flow reconstruction and denoising](studies/fluid-flow/README.md) | Economy SVD of an 89,351 × 151 wake matrix, spatial modes and reconstructions compared with clean snapshots. |
| [PCA and method of snapshots](studies/pca-snapshots/README.md) | Centered covariance axes, sample-size sensitivity, and recovery of spatial modes from a temporal Gram matrix. |
| [Linear reduced-order modeling](studies/linear-rom/README.md) | Projected step response, assumed modes versus POD for a cantilever, and load-location effects on structural response. |
| [Nonlinear reduced-order modeling](studies/nonlinear-rom/README.md) | Project a quadratic vector field onto two coordinates and compare trajectories started on and off the model subspace. |
| [DMD](studies/dmd/README.md) | Exact and projected modes, continuous-time interpretation, reconstruction, extrapolation, and eigenvector residuals. |
| [DMD with control](studies/dmdc/README.md) | Identify state and input matrices from adjacent snapshots. Compare fitted modes with different operators. |
| [Reusable algorithms](algorithms/README.md) | Function interfaces for exact DMD, DMDc and the method of snapshots. |

For $X=U\Sigma V^T$, the cumulative energy metric is $E_r=\sum_{i\le r}\sigma_i^2/\sum_i\sigma_i^2$. The wake analysis uses the uncentered vorticity snapshots. The PCA example explicitly centers each coordinate. Structural models use $x\approx\Phi a$ and Galerkin projection of the governing dynamics. DMD fits $X'\approx AX$ and DMDc fits $X'\approx AX+BU$, with each input column aligned with its state transition.

## What the results measure

In the three-state DMD example, the positive eigenvalue is 0.7071. Against the full fitted operator, the normalized eigenvector residual is zero to the displayed precision for the exact mode and 0.4082 for the projected mode. The distinction matters when a mode is used to interpret the full-state dynamics.

The wake errors compare reconstructions with the original clean field on the same grid and times. The cantilever basis comes from the reference load history used for the error calculation. The DMDc state overlay uses the identification input and initial state. Each answers a different verification question. Generalization to unseen loads, inputs, or operating conditions would require a separate experiment.

![True states, noisy measurements, and the fitted DMDc model replaying the identification input](figures/controlled_state_replay.png)

The dashed curve is the fitted model driven by the same 60 inputs used for identification. The solid line is the noise-free trajectory.

## Requirements and repository guide

All thirteen study drivers and the reusable-function tests ran in MATLAB R2026a Update 5. The default demo, structural studies, SVD, DMD and DMDc use base MATLAB. The PCA script’s built-in `pca` comparison requires Statistics and Machine Learning Toolbox. The wake study additionally requires an authorized copy of [VORTALL.mat](data/README.md). The other examples generate or define their own inputs.

| Location | Contents |
|---|---|
| `studies/` | Application scripts, assumptions, and study-specific run instructions |
| `algorithms/` | Callable MATLAB routines and input/output contracts |
| `verification/` | Numerical checks, metric definitions, and audit status |
| `figures/` | Original cantilever plot and regenerated DMDc replay |
| `data/`, `results/` | Instructions for local input and locally generated exports |

I developed the implementations through graduate coursework in data-driven modeling and control at Santa Clara University. [Verification record](verification/README.md)

## References

- Gavish and Donoho, [The Optimal Hard Threshold for Singular Values Is 4/√3](https://arxiv.org/abs/1305.5870).
- Tu et al., [On Dynamic Mode Decomposition: Theory and Applications](https://doi.org/10.3934/jcd.2014.1.391).
- Proctor, Brunton and Kutz, [Dynamic Mode Decomposition with Control](https://doi.org/10.1137/15M1013857).
