# Studies

Diagnostic and exploratory scripts that people run to understand a result.
Required CI never runs or imports them, and a study is not an acceptance gate:
the tests in `tests/` and the checks in `tools/` are.

| Script | Record |
|---|---|
| `cavity3d_convergence_diagnosis.py` | [Rectangular PEC 111 doublet convergence diagnosis](../docs/packages/galerkin/cavity3d_convergence_diagnosis.md) |
| `mesh3d_time_bound_study.py` | The 3D meshing time estimate, 2 s + 0.26 ms per estimated tetrahedron, against Studio mesh jobs; its recorded run in `mesh3d_time_bound_results.json` ([meshing time](../docs/packages/simcase/geometry_engine3d.md#meshing-time)) |
| `mesh3d_time_outside.py` | The 3D meshing time estimate on documents outside its study (the thin-gap and slow-patch test documents, the G-2 box sets, a sphere, card 2), measured once; its run in `mesh3d_time_outside_results.jsonl` ([meshing time](../docs/packages/simcase/geometry_engine3d.md#meshing-time)) |
| `mesh3d_estimate_transition_calibration.py` | The interface-transition coefficient c_t of the 3D mesh estimate, fitted on its own calibration set ([3D boxes and slab layers](../docs/packages/simcase/geometry_engine3d.md#use)) |

Run a study from the repository root in the pinned environment of the
[development guide](../docs/development.md), for example
`python studies/cavity3d_convergence_diagnosis.py`.
