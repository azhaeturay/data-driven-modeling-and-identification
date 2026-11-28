# Quadratic Galerkin reduction

Run `setup_identification`, then [quadratic_galerkin.m](quadratic_galerkin.m). The full vector field is $\dot x=Ax+B+H(x\otimes x)$ with constant unit input. The two-coordinate basis spans the plane $x_1=x_2$. Projection yields $A_r=\Phi^TA\Phi$, $B_r=\Phi^TB$, and $H_r=\Phi^TH(\Phi\otimes\Phi)$.

The two initial states are $[0.5,0.5,0]^T$ and $[0.5,0.4,0]^T$. The script compares integrated lifted trajectories with the full trajectory and with its instantaneous orthogonal projection. This separates the error from discarding a spatial direction from the error in the reduced dynamics.
