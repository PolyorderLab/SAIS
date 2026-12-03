# SAIS v4.0.3 — Julia

Pure Julia SCFT phase identification with explicit calculation scope and
native Polyorder metadata compatibility.
The runtime does not call Python, PyCall, PythonCall, or an external classifier.
Repository updates do not deploy a service or modify database labels.

## Version status

`main` now provides **v4.0.3 (Julia)**, integrating the v4.0.3 cell-scope and
metadata changes into the existing Julia pipeline. The `develop/v4.0.2` and
`develop/v4.0.2-beta` branches retain v4.0.2-beta. The `develop/v4.0.3` branch
and `v4.0.3` tag preserve the historical Python source used for comparison;
the runnable implementation on `main` is Julia. The stable
`v4.0.1` / `v4.0.1-bundled` tag names remain available. The 2026-12-03
library-history purge rewrote affected commit/tag IDs, without changing the
recognition rules.

See [version changes](docs/versions.md) and the
[Julia port validation](docs/JULIA_PORT_VALIDATION.md).

## v4.0.3 changes

- Explicit `fixed_cell` calculations require field convergence; stress is
  retained as a diagnostic and does not have to vanish.
- `cell_optimized` calculations additionally require converged cell stress.
  Missing scope keeps the previous strict field-and-stress requirement.
- Read `config.json`/`summary.json` alongside YAML, exact Polyorder/JuPolyorder
  successful states, and `tol_stress`/`gtol` aliases without enlarging tolerances.
- Density, composition, morphology, energy and aligned-trace gates remain active.

Declare the actual calculation kind in `calculation.json` or `config.calculation`:

```json
{"kind":"fixed_cell","source":"recorded solver invocation"}
```

Use `cell_optimized` for a cell-optimization solve. See
[scope and metadata rules](docs/polyorder-cell-scope.md).
The merge validation is recorded in [Julia v4.0.3 integration](docs/JULIA_V403_INTEGRATION.md).

## Install and run

Validated runtime: Julia 1.12.7. Dependencies are pinned in `Manifest.toml`.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
# Set this to an authorized directory containing the two private MAT files.
export SAIS_REFERENCE_DIR=/home/zyc/polymer-db/phase-identifier/v0.3.0-source-native/vendor
julia --project=. entry.jl --batch cases.json --out results-new
julia --project=. test/runtests.jl
julia --project=. tools/verify_source.jl
```

The output directory must be new and outside every input directory.
The reference MAT libraries are **external private files** and are not included
in the current checkout. [Reference configuration](references/README.md) records
their absolute FCC server paths, filenames and SHA-256 checksums. On FCC those
paths are used by default. Elsewhere, obtain the files through an authorized
channel and set `SAIS_REFERENCE_DIR` to their absolute local directory.
On PowerShell use `$env:SAIS_REFERENCE_DIR = 'C:\private\sais-reference'`.
The classifier verifies file sizes and hashes before loading; it never downloads
the libraries automatically. A server path alone does not grant remote access.
Core tests run without private files; the library integration check is skipped
when no library files are available. To verify authorized files explicitly:

```sh
julia --project=. tools/verify_references.jl
```

On 2026-12-03 the two MAT libraries were purged from all maintained branches and
tags, including their reachable history. Existing clones must be replaced with
a fresh clone; do not merge or push old history back. Downloaded copies and
GitHub's retained unreachable/cached objects are outside this Git rewrite.

`cases.json`:

```json
{"cases":[{"id":"sample001","input":"/path/to/scft-result","metadata_dir":"/path/to/scft-result"}]}
```

Each SCFT result directory contains `densities.h5` and `summary.yml` or `summary.json`.
`config.yml` or `config.json` supplies composition, interactions and solver tolerances;
`trace_cell.csv` and `trace_solve.csv` provide optional consistency evidence.
Legacy MAT files with `A` and `phiA`/`phiB`, and HDF5 MAT files with
`component` references and reciprocal basis `M`, are also supported.
Missing or unsupported convergence/energy metadata leaves a case pending;
a recognizable shape alone is not promoted to an accepted result.

Programmatic use:

```julia
using SAIS402Beta
r = identify_case(Dict("id" => "sample001", "input" => "/path/to/scft-result"))
println(r["candidate"], " ", r["status"])
```

The package/module name `SAIS402Beta` is retained for API compatibility;
the package and result version is v4.0.3.

`classify_fields([phiA, phiB], A)` runs structural inference only. Columns
of `A` are the real-space cell vectors, and array axes follow those vectors.
This lower-level function does not establish solver convergence or stability.

## What was ported

| Julia module | Responsibility |
| --- | --- |
| `io.jl` | HDF5/MAT/YAML input; reference libraries; SHA-256; JSON |
| `numerics.jl` | Integer HNF; assignment; periodic components; Euler characteristic; peaks |
| `scattering.jl` | Normalized FFT; reflections/extinctions; monotone peak alignment; ranking |
| `cells.jl` | Verified axis repeats; bounded mixed-basis cells; approximate SC repeat checks |
| `geometry.jl` | 1D LAM; effective 2D routing; planar motifs; sphere motifs; network checks |
| `evidence.jl` | Density amplitude; DIS free-energy baseline; residual/stress and trace gates |
| `pipeline.jl` | Full orchestration; layer stacking; topology descriptors; conservative output |

The morphology/scattering policies are retained from v4.0.2; the explicit
cell-scope/metadata changes above are ported from v4.0.3. Offline audit checks
are not silently introduced as classifier rules. Implementation agreement
does not establish independently adjudicated phase-label accuracy.

Each result contains `candidate`, `status`, `morphology_candidate`,
`reference_key`, the evidence blocks and `release_version: v4.0.3`.
`ruleset_revision` records `v4.0.3-polyorder-cell-scope-20261124`.
`candidate: null` means the release gates did not accept a phase.
`reference_key` retains the original library key; LAM/LAMs and PtS variants
are normalized only for the output phase name.
Inputs are opened read-only and their hashes are checked before/after.
The package writes result JSON only; it has no database write or deployment path.
A phase proposal does not establish global thermodynamic stability.

## Provenance and validation

The Julia morphology baseline is Python v4.0.2 commit
`7439304d867ab0adac761f0cdf68540cf18659b8`; the merged scope/metadata source is
Python v4.0.3 commit `81c1ace80b3260a34298c10d0ddb2ef390ac28c0`.
The original SAIS v3 was written in Julia. v4.0.1/v4.0.2 were Python
reimplementations; this branch maintains the integrated pipeline in Julia.
The historical Python implementation remains available at the pinned Git
commit; it is not a runtime of this branch.
The previous README and its audit statistics are retained in
`docs/PYTHON_V402_BASELINE.md` and `docs/PYTHON_V403_BASELINE.md`; their historical
batch statistics are not newly measured accuracy of this Julia implementation.

`tools/parity_oracle.py` is a development-only fixture generator requiring
an explicitly supplied, separate frozen Python checkout. It is not a runtime
dependency. `tools/check_parity.jl` compares those fixtures using Julia.
Private density fields and generated recognition results are excluded from Git.
See `docs/JULIA_PORT_VALIDATION.md` for the actual completed checks and limits.

## Algorithm diagrams (v3 → v4.0.3)

![Original v3 workflow](docs/figures/sais-v3-workflow.png)

![SAIS components through v4.0.3](docs/figures/sais-v4-components.png)

Black: original v3; blue: v4.0.1; green: v4.0.2; purple: v4.0.3.
The v4.0.3 additions sit inside the input and convergence-check components:
Polyorder JSON/YAML, explicit fixed/optimized cell scope, and compatible cell
tolerances. Missing scope keeps the strict field-and-cell check. Density,
scattering and morphology checks remain in force; a phase name does not prove
global thermodynamic stability. The executable on this branch is Julia.
