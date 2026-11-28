# Dynamic mode decomposition with control

Run `setup_identification`, then [controlled_system_identification.m](controlled_system_identification.m). The study first recovers a two-state model from noise-free snapshots, then performs a 60-transition identification with a seeded ±1 control sequence. Measurement noise standard deviation is 2% of each state’s sample standard deviation. Inputs are known exactly.

The regression uses $\Omega=[X^T,U^T]^T$ to separate state evolution and control response. A second SVD of $X'$ supplies the state basis. Lifting $A_r$ and $B_r$ gives a model to replay the same input from $[1,0]^T$. The fitted poles are $0.7993\pm0.4007i$, compared with $0.8000\pm0.4000i$. The state overlay is an in-sample replay. [Same-input replay figure](../../figures/controlled_state_replay.png)

[controlled_mode_residuals.m](controlled_mode_residuals.m) also compares exact and projected modes for a 100-state, two-input example with ten transitions. For state ranks 4, 7 and 10, it evaluates residuals against the fitted full-coordinate state operator and its input-domain restriction $A_{\rm id}U_rU_r^T$. Here both reference operators come from regression. The uncontrolled DMD study separately includes a comparison with the generating operator.
