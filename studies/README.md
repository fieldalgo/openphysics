# Studies

Diagnostic and exploratory scripts that people run to understand a result.
Required CI never runs or imports them, and a study is not an acceptance gate:
the tests in `tests/` and the checks in `tools/` are.

| Script | Record |
|---|---|
| `cavity3d_convergence_diagnosis.py` | [Rectangular PEC 111 doublet convergence diagnosis](../docs/packages/galerkin/cavity3d_convergence_diagnosis.md) |
| `transient_heat3d_main_digests.py` | Generator of `tests/galerkin/transient_heat3d_main_digests.json` (bits of main 2b101aa under the forced Haswell and Sandybridge kernels; a regression pin, not an accuracy record) |
| `transient_heat3d_factorizations.py` | [3D transient heat: step-size factorizations](../docs/packages/galerkin/transient_heat3d.md) (peak memory, wall time and factorizations of the cache; the #488 guards reported, not asserted) |

Run a study from the repository root in the pinned environment of the
[development guide](../docs/development.md), for example
`python studies/cavity3d_convergence_diagnosis.py`.
