# Julia v4.0.2-beta validation

Date: 2026-11-30. Runtime: Julia 1.12.7, Windows x64.
Oracle: frozen Python v4.0.2 commit
`7439304d867ab0adac761f0cdf68540cf18659b8` (rewritten reference after the
2026-12-03 MAT-history purge; original validation code and rules are unchanged).

## Completed comparison sets

| Set | Coverage | Result |
| --- | --- | --- |
| Julia-native tests | Numerical conventions, LAM routing/repeats, positive and negative motifs, SG/TriCylinder/Torus, energy/convergence/trace gates and HDF5/MAT I/O | 49 assertions |
| Numerical primitives | 20 deterministic random fixtures: integer HNF, assignment, Euler number, periodic components, peak positions/prominences/widths | 140 assertions |
| Reference parsing | All 2 two-dimensional and 25 three-dimensional reference keys; patterns and reciprocal matrices | 54 assertions |
| Particle acceptance oracle | SC/BCC/FCC/DSc/A15, original and translated densities | 10 matching decisions and reasons |
| Synthetic full pipeline | SC/BCC/FCC/DSc/A15, unequal FCC sites, BCC axis supercell, 1/2/3-period LAM, DIS, HEX and extruded HEX | 13/13 matching |
| Extra cell representations | Sheared BCC, mixed-basis FCC, repeated SC | 3/3 matching |
| Registered real results | 24 existing database inputs, copied read-only for local validation | 24/24 matching |

Full-pipeline comparisons check `candidate`, `status`,
`morphology_candidate`, `morphology_status`, `scattering_candidate` and
`reference_key`. Input-file hashes are identical before/after execution.
The real-result comparison also checked density/uniformity/weak-amplitude,
convergence and trace-conflict gates. Free-energy differences, residuals and
stress norms agreed within relative `1e-10` and absolute `1e-12` tolerance.

The real set contains one accepted result each for BCC, FCC, HCP, HEX, C3,
SC, iHPa, A15, DIS, PtS, DSc and LAM, plus 12 pending results covering
reflection conflicts, centering/cubic-power conflicts, particle geometry,
input quality, convergence/energy gates and low-dimensional routing.
Selection used existing result categories to exercise different code paths;
this is a targeted port regression set rather than a random accuracy sample.

## Reproduction

Dependency versions are recorded in `Manifest.toml`; public source hashes are
recorded in `SOURCE_MANIFEST.json`, and external reference-library checksums
are recorded in `references/manifest.json`. Recognition parity runs require
authorized private libraries through `SAIS_REFERENCE_DIR`.

```sh
julia --project=. test/runtests.jl
julia --project=. tools/check_output_safety.jl
julia --project=. tools/verify_source.jl
```

Generate synthetic fixtures with the separate frozen Python checkout's
environment (NumPy, SciPy, scikit-image, SymPy, HDF5 and YAML):

```sh
python tools/parity_oracle.py /path/to/frozen-python-v402 test_artifacts/parity
julia --project=. tools/check_parity.jl test_artifacts/parity
```

The generator now includes the three extra cell representations by default;
the initial 13-case set and 3-case extension were run separately.
Private real inputs and generated result JSON files are not committed.

## Scope

- The executable pipeline is Julia, with no Python bridge or subprocess.
- The port retains v4.0.2 policies; v4.0.3 and later offline audit rules were excluded.
- Oracle agreement is implementation agreement, not independent phase-label accuracy.
- The full 27,544-case database has not been rerun with this Julia beta.
- No production deployment or database-label write was performed.
- Julia 1.10 and Linux execution have not yet been validated for this beta.

Julia's first invocation compiles numerical code. A cold single-case run
does not measure steady-state throughput.
