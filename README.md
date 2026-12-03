# SAIS v4.0.2-beta — Julia

Pure Julia implementation of the frozen v4.0.2 recognition pipeline.
The runtime does not call Python, PyCall, PythonCall, or an external classifier.
This is a new beta implementation; it does not replace any deployed service.

## Version status

`main` and `develop/v4.0.2` now use **v4.0.2-beta (Julia)** in place of the
previous Python v4.0.2 implementation. The original SAIS language has been
restored while retaining the v4.0.2 recognition rules. The stable
`v4.0.1` / `v4.0.1-bundled` tag names remain available. The 2026-12-03
library-history purge rewrote affected commit/tag IDs, without changing the
recognition rules.

See [v4.0.2 version changes](docs/versions.md#v402--experimental) and the
[Julia port validation](docs/JULIA_PORT_VALIDATION.md).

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

Each SCFT result directory contains `densities.h5` and `summary.yml`.
`config.yml` supplies composition, interactions and solver tolerances;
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

The port preserves the v4.0.2 policies. It does not silently import later
v4.0.3 rules or offline audit checks. Rewriting the language is not an
independent proof that the phase labels are scientifically correct.

Each result contains `candidate`, `status`, `morphology_candidate`,
`reference_key`, the evidence blocks and `release_version: v4.0.2-beta`.
`candidate: null` means the release gates did not accept a phase.
`reference_key` retains the original library key; LAM/LAMs and PtS variants
are normalized only for the output phase name.
Inputs are opened read-only and their hashes are checked before/after.
The package writes result JSON only; it has no database write or deployment path.
A phase proposal does not establish global thermodynamic stability.

## Provenance and validation

Baseline: Python v4.0.2 commit
`7439304d867ab0adac761f0cdf68540cf18659b8` (after the library-history purge).
The original SAIS v3 was written in Julia. v4.0.1/v4.0.2 were Python
reimplementations; this branch implements their v4.0.2 pipeline in Julia.
The historical Python implementation remains available at the pinned Git
commit; it is not a runtime of this branch.
The previous README and its audit statistics are retained in
`docs/PYTHON_V402_BASELINE.md`; those statistics must not be presented as
an independently measured accuracy of this Julia beta.

`tools/parity_oracle.py` is a development-only fixture generator requiring
an explicitly supplied, separate frozen Python checkout. It is not a runtime
dependency. `tools/check_parity.jl` compares those fixtures using Julia.
Private density fields and generated recognition results are excluded from Git.
See `docs/JULIA_PORT_VALIDATION.md` for the actual completed checks and limits.

## Algorithm diagrams (v3 and v4 baseline)

![Original v3 workflow](docs/figures/sais-v3-workflow.png)

![v4 algorithm components](docs/figures/sais-v4-components.png)

These diagrams describe algorithm lineage. The executable on this branch is Julia.
