# v4.0.3: Polyorder metadata and cell scope revision

The implementation on main is Julia (`julia --project=. entry.jl`). Its
metadata/scope rules are ported from the historical Python v4.0.3 branch.
Private reference libraries remain external; no MAT binaries are distributed.

Explicit calculation.json or config.calculation.kind must be fixed_cell or cell_optimized.
fixed_cell requires Successful absolute field residual convergence; finite nonnegative stress is retained when present but zero stress is not required.
cell_optimized additionally requires finite nonnegative stress_norm <= gtol or tol_stress. Conflicting tolerance aliases are rejected.
Missing calculation scope preserves the legacy strict cell-optimized requirement.
Exact JuPolyorder.Successful() and Polyorder.Successful() states are supported; Acceptable, failed, unknown and missing statuses are not accepted.
Native config.json and summary.json are accepted without changing content. Existing YAML remains supported.
Density quality, composition, morphology, scattering, DIS energy and trace-consistency gates are unchanged.
Classification is not proof of global thermodynamic stability.

Historical Python v4.0.3 validation and publication statistics are archived in
PYTHON_V403_BASELINE.md. They are not a new full-database validation of the
Julia merge. Running this repository writes local reports only; existing
database records and their dated identifiers/hashes are not changed.
