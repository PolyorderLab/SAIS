# External reference libraries

The current checkout contains configuration only. The two MAT binaries are
stored outside the source tree on FCC; the current checkout does not ship or
automatically download them.

| Dimension | Absolute server path |
| --- | --- |
| 2D | `/home/zyc/polymer-db/phase-identifier/v0.3.0-source-native/vendor/reference2d_20231228.mat` |
| 3D | `/home/zyc/polymer-db/phase-identifier/v0.3.0-source-native/vendor/reference3d_20240111.mat` |

`manifest.json` records the dimension, filename, default path, size and SHA-256.
These paths are filesystem paths on FCC, not public download URLs.

For another machine or an authorized private copy, set `SAIS_REFERENCE_DIR` to
an absolute directory containing the same two filenames. No credentials belong
in this configuration. Size/hash mismatches stop execution.

```sh
export SAIS_REFERENCE_DIR=/absolute/private/directory
julia --project=. tools/verify_references.jl
```

```powershell
$env:SAIS_REFERENCE_DIR = 'C:\private\sais-reference'
julia --project=. tools/verify_references.jl
```

On 2026-12-03 the two MAT files and their Git blob objects were removed from
all maintained branches, tags and reachable history. Replace old clones rather
than merging their history, which could reintroduce the files. The legacy
`v4.0.1-bundled` tag keeps its name, but no longer contains MAT binaries.
Existing downloaded copies cannot be recalled. GitHub's retained unreachable
objects/cached views require separate host-side handling.
