# Version changes

## v4.0.1 — stable

Frozen classifier source snapshot from production. Includes near-uniform screening,
effective dimensional routing, reflection/extinction and peak alignment, geometry
and topology checks, canonical names, and aligned convergence/free-energy gates.
Historical internal version strings remain unchanged for output compatibility.

## v4.0.2 — experimental

### 2026-12-03 — external private reference libraries

参考相库改为外置：当前版本不再提交两份 MAT 二进制文件，只在
`references/manifest.json` 保留 FCC 上的绝对路径、文件名、大小和校验值。
Julia 读取器支持通过 `SAIS_REFERENCE_DIR` 指定授权的本地相库目录，
读取前校验大小及 SHA-256；缺失时明确报错，不自动下载。
识别规则和既有结果不变。此前提交、旧标签和其他分支中的相库副本
尚未清除；此次调整不改写 Git 历史，也不改动服务器上的相库和原始计算文件。

### 2026-11-30 — v4.0.2-beta: restore Julia implementation

**恢复 Julia 语言实现**：以纯 Julia 重写此前的 Python v4.0.2，
并以 `v4.0.2-beta` 覆盖 `develop/v4.0.2`、合并到 `main`。
原 SAIS v3 使用 Julia；本次恢复其实现语言，保留 v4.0.2 的识别规则，
不是退回 v3 算法。运行不需要 Python、PyCall 或 PythonCall。

At that date the port included a Julia CLI, pinned dependencies, the original reference MAT libraries,
source-hash verification and Julia tests. FFT/reflection matching, supercell
reduction, geometry/topology checks and solver/free-energy evidence gates are
implemented in Julia. Validation: 49 native tests; 24 real and 16 synthetic
full-pipeline cases agreed with the frozen Python oracle on phase and status.
The full 27,544-case database has not yet been rerun with the Julia beta.

The previous Python implementation is preserved in Git at
`4e8d66fdf57d4dfb7cde578bd1badf17ca6e66b8`. Stable v4.0.1 tags, deployed
services, original SCFT files and database labels are unchanged by this release.
[Validation details](JULIA_PORT_VALIDATION.md).

### Existing v4.0.2 recognition improvements

Adds axis and mixed-basis supercell handling with reconstruction checks; bounded
conventional-cell searches; weak-peak, layer variation and sampling diagnostics;
particle-center arrangement, extinction, network topology, and approximate SC
supercell checks. Single-layer comparisons can remain unavailable. Input quality
and unresolved conflicts can still require review; no sample-ID label overrides.

This is a snapshot of existing code, not a new algorithm release or deployment.

### 2026-11-24 development update

Adds the conservative `acceptance402` gate and synthetic regression tests;
contradictory layer, particle, planar or network evidence can withhold a proposed
label before the existing joint solver-evidence gate. README now includes the
source-audited v3 workflow, v4 component changes and dated structural audit
counts. The additional complex-phase/space-group audits remain external
diagnostics, not classifier rules. Stable tags and production deployment are
unchanged.

## Reference-library packaging

The historical `v4.0.1-bundled` tag and earlier development snapshots include the two original
reference MAT libraries, hash verification, and an end-to-end synthetic smoke
check. Classifier source hashes are unchanged. The original `v4.0.1` tag is
preserved as the historical code-only snapshot.

The current Julia checkout instead uses the external-reference configuration above.
