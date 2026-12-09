# Studies

Diagnostic and exploratory scripts that people run to understand a result.
Required CI never runs or imports them, and a study is not an acceptance gate:
the tests in `tests/` and the checks in `tools/` are.

| Script | Record |
|---|---|
| `cavity3d_convergence_diagnosis.py` | [Rectangular PEC 111 doublet convergence diagnosis](../docs/packages/galerkin/cavity3d_convergence_diagnosis.md) |
| `cavity3d_mesh_route_size.py` | QE9: time and peak memory of `em.cavity3d`'s two solvers on the mesh route against free edges, one point per process; the run behind the free-edge bounds ([cavities on a 3d component](../docs/packages/simcase/cavity3d.md#3d-component-with-meshelement_size)) |
| `cad_analysis_reference_values.py` | The stored Gmsh + scikit-fem reference of CAD stage 4 case X1, a plate with an off-centre hole and a convective top ([CAD analysis acceptance](../docs/packages/simcase/cad_analysis_acceptance.md#stored-reference-x1)); it writes `tests/simcase/reference_values/skfem/cad_plate_offset_hole.json` |
| `geometry3d_slice6_reference_values.py` | The stored Gmsh + scikit-fem references of geometry stage 5 slice 6, C9 and HS1 ([3D boxes and slab layers](../docs/packages/simcase/geometry_engine3d.md#stored-references-slice-6)); it writes the records in `tests/simcase/reference_values/skfem/` |
| `mesh3d_time_bound_study.py` | The 3D meshing time estimate, 2 s + 0.26 ms per estimated tetrahedron, against Studio mesh jobs; its recorded run in `mesh3d_time_bound_results.json` ([meshing time](../docs/packages/simcase/geometry_engine3d.md#meshing-time)) |
| `mesh3d_time_outside.py` | The 3D meshing time estimate on documents outside its study (the thin-gap and slow-patch test documents, the G-2 box sets, a sphere, card 2), measured once; its run in `mesh3d_time_outside_results.jsonl` ([meshing time](../docs/packages/simcase/geometry_engine3d.md#meshing-time)) |
| `thermal3d_high_contrast.py` | Two solids with a conductivity ratio up to 1e8 in steady 3D heat: the series-resistance error table (`--gateless` for a solver that refuses), and `--locate`, where the digits go with one reference per component ([steady 3D heat](../docs/packages/galerkin/thermal3d.md#api-and-si-units)) |
| `thermal3d_shared_edge_heat_rates.py` | The heat rate per fixed-temperature name of `thermal.steady3d` when two names share an edge: the current split (boundary flux) in both key orders against the rule before result format v2 and a halved split, the saved summary and Studio's values (`--studio`), and the controls ([heat rate per fixed-temperature name](../docs/packages/simcase/thermal_steady3d.md#heat-rate-per-fixed-temperature-name)) |
| `thermoelastic3d_shared_node_support_reactions.py` | The reaction force per support of `mechanics.thermoelastic3d` when two supports hold the same (node, component): the current split (boundary traction) in both key orders against the rule before result format v3 and a halved split, on an exact split face, the symmetric and the documented support patterns, and the controls; `--convergence` runs the two patterns without a closed form at eleven sizes against an independent scikit-fem P2 solution ([reaction force per support](../docs/packages/simcase/mechanics_thermoelastic3d.md#reaction-force-per-support)) |
| `thermal3d_p2_order_limits.py` | The observed order of quadratic 3D heat with boundary values linear along an edge and with a source constant per tetrahedron (its docstring holds the numbers) |
| `mesh3d_estimate_transition_calibration.py` | The interface-transition coefficient c_t of the 3D mesh estimate, fitted on its own calibration set ([3D boxes and slab layers](../docs/packages/simcase/geometry_engine3d.md#use)) |
| `transient_heat3d_factorizations.py` | [3D transient heat: step-size factorizations](../docs/packages/galerkin/transient_heat3d.md) (peak memory, wall time, factorizations and triangular solves of the cache: current beside the previous version from `--parent-tree` and the same code's exact-key path, each row naming the module and its sha256; `--long` adds long near-uniform grids; judges the three-size cycle and the counts, asserts nothing) |
| `transient_heat3d_main_digests.py` | Digests of the 3D transient heat result arrays against the record of main 2b101aa in `transient_heat3d_main_digests.json` (bits on one machine, kernel and NumPy CPU dispatch; not an accuracy record and not a CI gate) |
| `thermal_steady3d_card1_reference_l3.py` | Studio card 1: the scikit-fem P2 reference one level finer than the tests use (R0, 1,085,177 dofs), against the level they use ([thermal.steady3d](../docs/packages/simcase/thermal_steady3d.md)) |
| `thermal_steady3d_card1_box_shells.py` | Studio card 1 with box features that split the Si around the via: tetrahedra, time and the gap to the scikit-fem reference, and what a box left out of `heat_source_density` costs ([3D steady heat, limits](../docs/packages/simcase/thermal_steady3d.md#limits)) |
| `mesh3d_estimate_work_cost.py` | CPU seconds and peak memory of the 3D estimate of a graded document far over its limit, with and without the work bounds; the run behind the stored full count of `tests/simcase/test_mesh3d_estimate_work.py` ([the estimate under a grading](../docs/packages/simcase/geometry_engine3d.md#distance-grading)) |
| `mesh3d_estimate_grading_calibration.py` | The two constants of the 3D mesh estimate under a distance grading, fitted on their own calibration set, and its check set ([3D boxes, slab layers and extrudes](../docs/packages/simcase/geometry_engine3d.md)) |

Run a study from the repository root in the pinned environment of the
[development guide](../docs/development.md), for example
`python studies/cavity3d_convergence_diagnosis.py`.
