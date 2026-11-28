# Exact and projected DMD

After `setup_identification`, run [two_sensor_dmd.m](two_sensor_dmd.m) to compute the reduced eigensystem, fit initial amplitudes, and map discrete poles to continuous exponents via $\omega=\log(\lambda)/\Delta t$. The noisy fit uses 0–5 s and is plotted out to 8 s. The extension beyond the fit window has no plotted reference trajectory or reported forecast error.

Run [dmd_mode_residuals.m](dmd_mode_residuals.m) to compare $\Phi_e=X'V_r\Sigma_r^{-1}W$ with $\Phi_p=U_rW$, where $W$ contains eigenvectors of $U_r^TX'V_r\Sigma_r^{-1}$. Each mode is assessed by $\lVert A\phi-\lambda\phi\rVert_2/\lVert\phi\rVert_2$.

In the three-state example, the positive eigenvalue is 0.7071. The submitted residuals against $A=X'X^\dagger$ are 0 (printed) for the exact mode and 0.4082 for the projected mode. In the seeded 100-state example only ten transitions are available. At rank 4 the maximum exact-mode residual is $5.1403\times10^{-16}$ against the fitted rank-restricted operator and 0.69085 against the generating operator. An eigenpair can satisfy the fitted equations to roundoff and still give little evidence about the missing state dynamics.
