# v4.0.3 Julia integration

The main branch merges the history-cleaned Python scope/metadata patch
`81c1ace80b3260a34298c10d0ddb2ef390ac28c0` into the Julia implementation.
The runtime remains Julia; the Python branch/tag is retained for provenance.
The v4.0.2 morphology, scattering, amplitude, energy and trace policies are
preserved except for the explicitly documented v4.0.3 scope/metadata changes.

Validation performed for this merge:

- 92 Julia assertions: 55 existing tests plus 37 scope/JSON compatibility checks.
- 2,400 metadata combinations matched the Python v4.0.3 convergence result,
  including decision, reason, calculation kind, scope source and stress fields.
- Eight full JSON/HDF5 batch controls (24 assertions) cover fixed-cell, optimized-cell, undeclared
  scope, unsuccessful status, near-uniform DIS and legacy successful states.
- Private reference file sizes and SHA-256 remain checked before loading.

The metadata oracle covers exact successful states, invalid states,
nonfinite/negative/excessive residuals, missing/nonfinite/negative/high/low
stress, missing scope, both explicit scopes, malformed scope, missing cell
tolerances and conflicting aliases. These are implementation regression tests,
not independently adjudicated phase accuracy or a full-database rerun.

```sh
julia --project=. test/runtests.jl
python tools/cell_scope_oracle.py /path/to/pinned-python-v403 test_artifacts/scope.json
julia --project=. tools/check_cell_scope_oracle.jl test_artifacts/scope.json
SAIS_REFERENCE_DIR=/absolute/private/reference/directory julia --project=. tools/smoke_cell_scope.jl
```

The Python oracle is a development-only tool. Core tests need no private
libraries except the optional library integration assertion; the batch smoke
test requires authorized external MAT files. No private MAT file, raw dataset
or generated result is committed. No deployed service or database is updated.
