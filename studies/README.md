# Studies

Diagnostic and exploratory scripts that people run to understand a result.
Required CI never runs or imports them, and a study is not an acceptance gate:
the tests in `tests/` and the checks in `tools/` are.

| Script | Record |
|---|---|
| `cavity3d_convergence_diagnosis.py` | [Rectangular PEC 111 doublet convergence diagnosis](../docs/packages/galerkin/cavity3d_convergence_diagnosis.md) |
| `mesh3d_estimate_transition_calibration.py` | The interface-transition coefficient c_t of the 3D mesh estimate, fitted on its own calibration set ([3D boxes and slab layers](../docs/packages/simcase/geometry_engine3d.md#use)) |
| `thermal_steady3d_card1_reference_l3.py` | Studio card 1: the scikit-fem P2 reference one level finer than the tests use (R0, 1,085,177 dofs), against the level they use ([thermal.steady3d](../docs/packages/simcase/thermal_steady3d.md)) |
| `thermal_steady3d_card1_box_shells.py` | Studio card 1 with box features that split the Si around the via: tetrahedra, time and the gap to the scikit-fem reference, and what a box left out of `heat_source_density` costs ([3D steady heat, limits](../docs/packages/simcase/thermal_steady3d.md#limits)) |
| `mesh3d_estimate_work_cost.py` | CPU seconds and peak memory of the 3D estimate of a graded document far over its limit, with and without the work bounds; the run behind the stored full count of `tests/simcase/test_mesh3d_estimate_work.py` ([the estimate under a grading](../docs/packages/simcase/geometry_engine3d.md#distance-grading)) |
| `mesh3d_estimate_grading_calibration.py` | The two constants of the 3D mesh estimate under a distance grading, fitted on their own calibration set, and its check set ([3D boxes, slab layers and extrudes](../docs/packages/simcase/geometry_engine3d.md)) |

Run a study from the repository root in the pinned environment of the
[development guide](../docs/development.md), for example
`python studies/cavity3d_convergence_diagnosis.py`.
