# meshloom acceptance record

**English** | [한국어](../../locales/ko/pages/packages/meshloom/acceptance.md)

[Documentation home](../../README.md) · [meshloom overview](overview.md) ·
[3D validation plan](../meshine/validation3d.md)

This page grades meshloom against the [pre-registered 3D validation plan](../meshine/validation3d.md), row by row.
The plan accepts a mesher when every row gated "yes" in its scope is met. Rows gated "report" are reported and rows gated
"benchmark" are timed; neither decides acceptance. Thresholds are the plan's, unchanged.

**Graded code:** openphysics main `42233693` (the meshloom kernel, builder and Python package at that commit; kernel
built with `maturin build --release`, SHA-256 `628c8f6f1ffe…`). The record was first made on main `0250f06ee` and
re-graded on `42233693` after four refinement commits (`bc619c68`, `8cf2816b`, `01314849`, `64825e9e`) on 2026-12-21,
Linux x86-64, Python 3.12.3, one thread unless stated:
- **Meshes:** the canonical SHA-256 of every mesh the measured values come from is the same with both kernels: 28 meshes
  of C1–C9, C11 and graded C2, the plan's sizes included. So the values of V5, V6, V8, V9, V11, V12, V21, V24, V25 and
  V31 carry over unchanged. V14's own mesh, made again, has 1,005,617 tetrahedra, as before.
- **Tests:** the tests named below were run on `42233693` (the slow ones included).
- **Time:** V14 was timed again on `42233693`.

The values quoted for V5, V6, V8, V21, V24 and V25 are the measurements recorded in the overview; their tests checked
the thresholds again. The values for V9, V11, V12, V15 and V31 were measured on `0250f06ee` and hold on `42233693` by
the identical meshes.

The plan's amendment of 2026-12-21 splits meshloom's acceptance by input scope, changing no threshold or row:
- **meshloom version 1** (polyhedral inputs and the inputs of `meshloom.builder`) is graded by every "yes" row except
  V20 and V34–V37.
- **Triangle-surface import** (closed triangle surfaces such as STL files) is graded by V20 and V34–V37 when the C14
  gate runs.

**Version 1 verdict: accepted.** Every version-1 "yes" row is met on the graded code. V30 was graded by the
`meshloom wheels` workflow, run 50873450340 on main `42233693`. Meshloom changes after `42233693` are not graded
here.

**Import verdict: not evaluated.** The C14 gate run is postponed until the CDT path's readiness check passes on a fixed
machine. Closed triangle surfaces stay experimental (see the [overview](overview.md#limits)).

Statuses:
- `met`: the row's threshold holds on every case it names.
- `failed`: the threshold does not hold, with the numbers.
- `not evaluated`: the row was not run on this commit.
- `reported`: a report row, with its numbers.
- `not applicable`: the row grades another mesher.

## meshloom version 1 (polyhedral and builder inputs)

| ID | Gate | Status | Evidence |
|---|---|---|---|
| V1 | yes | `met` | `tests/meshloom` (exact orientation of every output tetrahedron in the mesh tests) |
| V2 | yes | `met` | `tests/meshloom`, `tests/meshine/test_mesh3d.py` (mesh contract) |
| V3 | yes | `met` | `test_facet.py`, `test_recovery_numbering.py`, `test_adversarial.py`, `test_repair.py` |
| V4 | yes | `met` | `test_regions.py`, `test_adversarial.py`, `test_repair.py`, `test_small_angle_mesh.py` |
| V5 | yes | `met` | C1, C4, C5, C11: at most 2.5e-16 (`test_builder.py`) |
| V6 | yes | `met` | slope 1.87, e(0.05) = 1.15e-3 (`test_quality_sphere.py`) |
| V7 | yes | `met` | C2, C3, C9 in guaranteed mode (`test_refine.py`) |
| V8 | yes | `met` | C1, C2, C3 with the die at h/2; graded C2: 97.1 % of edges in the band (`test_quality_sphere.py`, `test_quality_v10.py`, `test_quality_v8.py`) |
| V9 | yes | `met` | C1 at 0.2 / 0.1 / 0.05: smallest angle 25.2 / 21.1 / 19.0°, smallest q 0.501 / 0.440 / 0.434 (`test_quality_sphere.py`) |
| V10 | yes | `met` | 15 of 15 pairs (`test_quality_v10.py`) |
| V11 | report | `reported` | C1–C6 at the plan's sizes: tetrahedra with no boundary or interface vertex have smallest dihedral angles 16.9–37.8° and largest 118.2–148.4°, inside the target (≥ 15°, ≤ 150°) on all 18 meshes |
| V12 | report | `reported` | C1: the claim "matches Gmsh with the Netgen optimizer" holds at h = 0.2 only (at 0.1 smallest q 0.440 and angle 21.1° are below 0.4439 and 23.64°; at 0.05 angle 19.0° is below 20.98°). C2–C6: the plan stores no smallest q for the baseline, so the claim is not made |
| V13 | report | `not evaluated` | needs Gmsh's variants, Netgen and pytetwild side by side |
| V14 | benchmark | `failed` | graded 1M cube, 1,005,617 tetrahedra, 5 fresh processes, one thread: peak RSS 0.81 GiB (≤ 1 GiB holds); median 112.1 s on `42233693` (109.7 s on `0250f06ee`), so the ≤ 60 s bound is not met. Cause: most of the time is in the improvement passes (flips and smoothing). Next action: none planned; the bound stays. The time ratios to Gmsh, part (i), were not measured on this commit |
| V15 | yes | `met` | boundary recovery (CI, `test_v15_counters.py`): C3 8.1 exact-stage calls, 1.8 walk steps, 1.0 insertions per output vertex, 0 Steiner points; C1 stand-in 16.9, 6.9, 1.0, 0, equal to their first values. Delaunay kernel on 10⁶ points (seeds 0, 1, 2, median): 3e-6 exact calls, 6.40 walk steps, 20.3 cavity tetrahedra per vertex, against limits of 6e-6, 12.8 and 40.6 |
| V16 | yes | `met` | `cargo test` (59 passed), `test_predicates.py`, `test_mixed.py` |
| V17 | yes | `met` | `test_delaunay.py` |
| V18 | yes | `met` | `test_refine.py`, `test_adversarial.py` |
| V19 | yes | `met` | `test_fuzz.py` |
| V21 | yes | `met` | C2 L2 2.08, H1 1.05; C1 L2 2.06 (`test_quality_sphere.py`, `test_generate3d.py`) |
| V22 | yes | `met` | `test_generate3d.py` |
| V23 | yes | `met` | `tests/galerkin/test_cavity_modes.py` |
| V24 | yes | `met` | C11 slope 2.20 (`test_quality_v24.py`) |
| V25 | report | `reported` | C1 PEC sphere cavity: TM11 order 1.89, TE11 order 1.78, finest errors 6.73e-4 and 2.82e-4 |
| V26 | yes | `met` | C1–C9 at h = 0.1, C3 included (`MESHLOOM_V26_FULL=1`), 3 fresh processes and 2 runs in one: one SHA-256 per case (`test_determinism.py`) |
| V27 | yes | `met` | `test_determinism.py` |
| V28 | yes | `met` | `test_determinism.py` |
| V29 | report | `not evaluated` | needs every wheel platform |
| V30 | yes | `met` | run 50873450340 (`meshloom-wheels.yml`, main `42233693`), 20 jobs passed: the five meshloom 0.0.2 wheels (manylinux_2_17 x86_64 and aarch64, macosx_11_0 x86_64 and arm64, win_amd64), each on its own runner with Python 3.12 and 3.15, and the sdist built on Linux, macOS and Windows, all installed with `--only-binary=:all:` (sdist: meshloom only) and matching `SHA256SUMS`. Each of the 13 installs passed 1,640 tests (`tests/meshloom`, `tests/meshine`, not slow) with no skip under `tests/meshloom`; the same 5 tests under `tests/meshine` were skipped, the Gmsh round trips of `test_meshine_msh_names.py`, which need `gmshio` and the Gmsh executable. Without the kernel, each install kept the 2D mesher and the extruder working and `generate3d` raised `KernelUnavailable` (`tools/check_meshloom_wheels.py`) |
| V31 | yes | `met` | C2 at 0.12 and 0.06, C3 at 0.8 and 0.4: `write_msh` → `gmshio.read_msh` → `gmshio.to_fem3d` keeps region names, nodes bitwise, (tetrahedron, region) pairs and boundary faces (`test_msh_round_trip.py`) |
| V32 | yes | `met` | `tests/galerkin/test_cavity_modes.py`, `tests/galerkin/test_interop.py` |
| V33 | benchmark | `not applicable` | the layered extruder's row (`meshine.extrude`) |

## Triangle-surface import

| ID | Gate | Status | Evidence |
|---|---|---|---|
| V20 | yes | `not evaluated` | C14 import gate, postponed |
| V34 | yes | `not evaluated` | C14, postponed |
| V35 | yes | `not evaluated` | C14, postponed |
| V36 | yes | `not evaluated` | C14, postponed |
| V37 | yes | `not evaluated` | C14, postponed |

Test totals on the graded code with this page's tests:
- `tests/meshloom` and `tests/meshine`, slow tests and V26 with C3 included: 1655 passed.
- `tests/galerkin/test_cavity_modes.py` and `test_interop.py`, slow tests included: 20 passed.

`tests/meshloom/test_acceptance_record.py` keeps this page and its Korean page in step with the plan. It checks that
each of V1–V37 appears once, with the plan's gate and an allowed status, and the same status in both languages, and that
only V20 and V34–V37 are in the import scope.
