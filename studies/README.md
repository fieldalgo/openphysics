# Studies

Diagnostic and exploratory scripts that people run to understand a result.
Required CI never runs or imports them, and a study is not an acceptance gate:
the tests in `tests/` and the checks in `tools/` are.

| Script | Record |
|---|---|
| `cavity3d_convergence_diagnosis.py` | [Rectangular PEC 111 doublet convergence diagnosis](../docs/packages/galerkin/cavity3d_convergence_diagnosis.md) |
| `geometry3d_slice6_reference_values.py` | The stored Gmsh + scikit-fem references of geometry stage 5 slice 6, C9 and HS1 ([3D boxes and slab layers](../docs/packages/simcase/geometry_engine3d.md#stored-references-slice-6)); it writes the records in `tests/simcase/reference_values/skfem/` |
| `mesh3d_estimate_transition_calibration.py` | The interface-transition coefficient c_t of the 3D mesh estimate, fitted on its own calibration set ([3D boxes and slab layers](../docs/packages/simcase/geometry_engine3d.md#use)) |

Run a study from the repository root in the pinned environment of the
[development guide](../docs/development.md), for example
`python studies/cavity3d_convergence_diagnosis.py`.
