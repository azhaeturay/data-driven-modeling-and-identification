# Algorithm interfaces

Use `setup_identification` once per MATLAB session. Each snapshot column is one time instant. All three functions operate on real input matrices and may return complex eigenpairs.

| Function | Inputs | Outputs |
|---|---|---|
| [exactdmd](exactdmd.m) | Current and next states `X, Xp` (n × m), retained rank `r` | Discrete poles `lam` (r × 1), exact modes `Phi` (n × r), initial amplitudes `b` (r × 1) |
| [dmdc](dmdc.m) | `X, Xp` (n × m), controls `Ups` (p × m), augmented rank `l`, state rank `r` | Reduced state/input operators `Ahat, Bhat` (r × r, r × p), output basis `Ur` (n × r), exact modes `Phi` (n × r), discrete poles `lam` (r × 1) |
| [snapshot_svd](snapshot_svd.m) | Tall matrix `X` and requested rank `r` | Spatial modes `U_snap` (n × r), descending singular values `sigma_snap` (r × 1), temporal vectors `V_snap` (m × r) |

Choose ranks that fit the supplied snapshots and retain numerically resolved singular directions. The original DMD routines divide by the retained singular values. DMDc needs input excitation sufficient to distinguish the state and control effects for the model being identified. Mode scaling, ordering and signs can vary between eigensolvers.
