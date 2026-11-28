# Linear reduced-order models

Run `setup_identification`, then run any driver below in base MATLAB.

| Driver | Governing model and comparison |
|---|---|
| [linear_step_response.m](linear_step_response.m) | Three-state LTI step response. Compare one- and two-coordinate Galerkin trajectories with full output and with the orthogonal projection of the full state. |
| [cantilever_pod_galerkin.m](cantilever_pod_galerkin.m) | Form 2,001 displacement snapshots from the ten-mode analytical unit-step tip-load response over 0–20. Compare assumed polynomial modes and snapshot POD bases at ranks 1–3. |
| [structural_load_comparison.m](structural_load_comparison.m) | Undamped three-coordinate structure under separate tip and middle loads. Compare full and reduced state history, tip response and final state. |

For $M\ddot q+C\dot q+Kq=f$, Galerkin projection gives $M_r=\Phi^TM\Phi$, $K_r=\Phi^TK\Phi$ and $f_r=\Phi^Tf$. The cantilever uses stiffness-proportional damping $C=0.002K$. A rank-three beam model has three displacement coordinates and six first-order states.

| Displacement coordinates | Assumed-mode tip error | POD tip error |
|---:|---:|---:|
| 1 | 67.6942% | 15.3002% |
| 2 | 9.4935% | 0.4179% |
| 3 | 0.6159% | 0.0175% |

The metric is $100\lVert y_r-y_{10}\rVert_2/\lVert y_{10}\rVert_2$ over the full tip-displacement history. Both basis extraction and evaluation use the same loading and initial conditions. The “Exact” legend entry in the original figure denotes the finite ten-mode response. [Original tip-response figure](../../figures/cantilever_tip_response.png)
