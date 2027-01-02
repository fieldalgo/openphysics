# Natural frequencies of a supported 3D component (`mechanics.modes3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_modes3d.md)

[Documentation home](../../README.md)

New to this? Start with the [guided example](mechanics_modes3d_tutorial.md).

`mechanics.modes3d` finds the lowest undamped natural frequencies and mass-normalized mode shapes
of one supported `3d` component of a version 1 geometry block: K φ = (2πf)² M φ, with
small-strain isotropic elasticity and a consistent mass matrix on linear or ten-node tetrahedra. It is the
second type of the kind `mechanics3d`, beside
[`mechanics.elasticity3d`](mechanics_elasticity3d.md). Geometry, mesh routes, boundary names
and supports are the same. The solve is `galerkin.structural_modes3d.solve_structural_modes_3d`
(shift-invert Lanczos at zero). Studio's
[3D model](studio_3d.md#structure-and-natural-frequencies) builds and runs models of this
kind, and **File › Open** opens a JSON document of it there.

Face names: for a `layers` body, `left` and `right` are the sides at x min and max, `bottom` and `top` the sides at y min and max, and `z0` and `z1` the ends at z min and max ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d)).

```json
{
  "openphysics": "0.3",
  "name": "Via in a layer stack, modes",
  "geometry": {"version": 1, "components": {"stack3d": {
    "dimension": "3d", "length_unit": "um",
    "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 4},
    "background": {"material": null},
    "features": [
      {"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "substrate", "thickness": 2, "material": "silicon"},
        {"name": "oxide", "thickness": 1, "material": "silicon_dioxide"},
        {"name": "top", "thickness": 1, "material": "silicon"}]},
      {"name": "via", "type": "box", "xmin": 4, "xmax": 6, "ymin": 4, "ymax": 6, "zmin": 2, "zmax": 3,
       "material": "copper"}]}}},
  "materials": {
    "silicon": {"youngs_modulus": "170 GPa", "poisson_ratio": 0.28, "mass_density": "2330 kg/m^3"},
    "silicon_dioxide": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.17, "mass_density": "2200 kg/m^3"},
    "copper": {"youngs_modulus": "120 GPa", "poisson_ratio": 0.34, "mass_density": "8960 kg/m^3"}},
  "physics": {"modes": {"type": "mechanics.modes3d", "supports": {"z0": "fixed"}, "mode_count": 6}},
  "mesh": {"element_size": "40 um"}
}
```

```python
from simcase import Document, run
result = run(Document.load("via_modes.json"))
result.frequency                        # (6,) Hz, ascending
result.mass_normalized_displacement     # (6, N, 3), 1/kg^(1/2)
result.summary()["modes"]               # [{"index": 1, "frequency": {"value": ..., "unit": "Hz"}, ...}, ...]
```

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio` | as in `mechanics.elasticity3d` |
| `materials.<m>.mass_density` | ρ > 0, such as `"7850 kg/m^3"` |
| `physics.<name>.supports` | `{boundary: "fixed" \| "roller"}`; this key or `prescribed_displacement` is required |
| `physics.<name>.prescribed_displacement` | `{boundary: {"y": "0 mm", "z": "0 mm"}}`: components held at zero [one by one](#holding-single-components) |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "reason"}`: acknowledges the [warning](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending) |
| `physics.<name>.mode_count` | required: how many of the lowest modes, a whole number from 1 to 100 |
| `physics.<name>.element_order` | 1 (linear tetrahedra, the default) or 2 (ten-node tetrahedra, which do not lock in bending; [element order](#element-order)) |
| `physics.<name>.connections` | [links, springs and point masses](mechanics_connections3d.md) |
| `mesh.element_size` | required |
| `mesh.element_type`, `physics.<name>.element_order` | `"hexahedron"` with 1 or 2: a grid of [hexahedra](mechanics_elasticity3d.md#hexahedra), far better for anything that bends. Not with [connections](mechanics_connections3d.md), which take `element_order` 2 on tetrahedra |

A material without a density is refused: "copper gives no mass density; mechanics.modes3d needs
mass_density for every material" (`E-PROPERTY-MISSING`). A `mode_count` below 1 or above 100 is
`E-DOMAIN` at its path. More modes than the mesh has free displacement components is `E-DOMAIN`
too, before the solve: "physics.s.mode_count: 100 modes asked; the mesh has 24 free displacement
components". The loads `traction`, `gauge_pressure`, `body_force_density`, `force` and
`gravitational_acceleration` are refused by name: "mechanics.modes3d
takes no loads; an eigenfrequency study does not use them and does not model prestress". E, ν and ρ
on the physics entry and every heat key are refused as in `mechanics.elasticity3d`.

## Element order

`element_order: 2` solves on galerkin's ten-node `QuadraticMesh3D` of the mesh. A support then holds every vertex and
edge node of its faces. The shapes are on every ten-node dof, `tetrahedra` is (T, 10), the layout is
`modes3d-p2-node-regions-v1`, and the summary adds `element_order` and `mesh.quadratic_nodes`. Absent or `1`, a document
runs as before, to the bit. **Use it for every part that bends**: the cantilever of FE2 is 0.09 % off on 12 mm elements at
order 2 and 15.5 % on 4 mm elements at order 1. How wide elements may be in a thin plate, and what order 2 costs, is on the
[harmonic page](mechanics_harmonic3d.md#element-order).

The size bound is 76,000 displacement unknowns: a compact cube of 75,141 took 160 s for 12 modes and 3,336 MiB (one BLAS
thread, 4-core 15 GiB Linux container, 2026-12-24).

Studio runs such a document. Its views, probe and record show the mode at the vertices, linear between them.

## Supports and run

The supports, their refusals and the rigid-motion rule are those of
[`mechanics.elasticity3d`](mechanics_elasticity3d.md#supports). A body must be held against all six
rigid motions: there are no free-free modes. An outer face with no support is free, reported once
as `I-DEFAULT-BOUNDARY`.

Before the solve the runner applies the size bound (100,000 displacement unknowns, 76,000 at `element_order: 2`, `E-MESH-COUNT`),
the supports, the rigid-motion rule and the mode count. It then calls the engine with E, ν and ρ by
region and `prescribed_displacement = {(node, component): 0.0}`. A run and this direct call give
byte-identical arrays. `simcase.solve_modes3d(doc, mesh)` solves on an existing mesh or its
read-back; `simcase.modes3d_supports` and `simcase.check_modes3d` mirror the elasticity helpers.
The engine refuses an eigenpair whose relative residual is above 1e-6; that refusal reaches `run`
as `E-CONTRACT` at `physics.<name>` with its own sentence ("… the eigen solve failed: …").

### Holding single components

`prescribed_displacement` holds chosen components of a face, and its only value is 0:

```json
"prescribed_displacement": {"x0": {"y": "0 mm", "z": "0 mm"}, "x1": {"x": "0 mm"}}
```

`mechanics.modes3d`, `mechanics.harmonic3d`, `mechanics.random_vibration3d` and
`mechanics.response_spectrum3d` take it, and so do [`mechanics.prestressed_modes3d`](mechanics_prestressed_modes3d.md) and
[`mechanics.rotating_modes3d`](mechanics_rotating_modes3d.md#supports-by-component). The components are those of the global axes, so the face need not be
plane. `"fixed"` is the same as all three components, and `"roller"` as the normal one: the solutions are equal
bit for bit.

- A value other than 0 is refused (`E-DOMAIN`): these supports do not move by themselves. In the two base-excitation
  types they move with the base.
- A boundary in both `supports` and `prescribed_displacement` is refused (`E-CONTRACT`), also where the two hold
  different components. Write all its components in one entry.
- Boundaries that meet may hold the same component of their shared edge. It is held once, and the order of the
  names does not matter.
- What the supports leave free is refused before the solve and named: with `{"y", "z"}` on both ends of a beam,
  "… in 1 independent way (translation along x); hold one face along x. …". It also says that a face held along its
  normal cannot turn, and to model one half instead where an end should turn (next paragraph). The refusal is at `physics.<name>.supports`, or at
  `physics.<name>.prescribed_displacement` when the document has only that key.

**A simply supported beam.** Hold y and z on an end face, and the face can still turn. Do not add x on that same
face to stop the axial motion: x held over a whole face also stops it from turning, and the end is then clamped. Where
the motion is symmetric about mid-span, model half of the beam and hold x on the mid-span face, as the entry
above does. Modes that are antisymmetric about mid-span are then absent.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| S2 | A simply supported beam and the reduced models of two published beams, in the four types, against the engine with nodes picked by position | bit-identical | identical |
| S4 | First frequency of a simply supported beam (length / height 20), 2, 4 and 8 cells over the height, extrapolated, against Timoshenko's beam | 1 %, the changes fall | +0.27 % |
| S5 | Mid-span displacement of its first mode under a flat spectrum, extrapolated, against (4/π) S_a / ω² | 2 % | −1.63 % |
| S6 | RMS displacement of its first mode under a flat density, against Miles' formula at the mesh's own frequency | 1 % | −0.013 % |
| S7 | Amplitude at its first resonance, extrapolated, against (4/π) a / (α ω) | 3 % | −0.79 % |
| S11 | The document in mm and in m | 1e-9 | passes |

`tests/simcase/test_mechanics_component_supports3d.py` holds them; the thresholds were written before the code. On
the finest of these meshes, 8 cells over the height, the frequency itself is still 3.3 % high: linear tetrahedra are
stiff in bending.

## Results

The result format is `mechanics.modes3d-result-v1`, layout `modes3d-p1-node-regions-v1` (at `element_order: 2`,
`modes3d-p2-node-regions-v1`).
`fields.npz` holds the mesh, `frequency` (modes,), `mass_normalized_displacement` (modes, nodes, 3),
`relative_residual` (modes,) and the held components. The shapes have unit generalized mass, φᵀMφ =
1; their sign has no meaning. `summary.json` has the envelope, field maps, route, regions,
materials, mesh and echoed supports of the 3D mechanics kinds, and:

| Summary key | Meaning |
|---|---|
| `mode_count` | the count asked |
| `modes` | `[{"index": 1, "frequency": {"value": …, "unit": "Hz"}, "relative_residual": …}, …]`, ascending |
| `maximum_relative_residual` | the largest eigen-residual |
| `mass_total` | `{"value": …, "unit": "kg"}`, the sum of ρV |
| `close_pairs` | 1-based index pairs of consecutive modes whose frequencies agree within 1e-4 of the higher |

Export to other formats refuses this layout as unsupported; read `fields.npz`.

## Validation

`tests/simcase/test_mechanics_modes3d.py` holds the checks fixed before implementation
(2026-12-04). Measured on Linux, 2026-12-04:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| FE1 | The document above through `simcase.run`, against `solve_structural_modes_3d` called directly; also on the `mesh3d_from_arrays` read-back | SHA-256 of frequencies, shapes, residuals identical | identical |
| FE2, mode 1 | A cantilever 0.12 × 0.018 × 0.012 m (E 70 GPa, ρ 2700 kg/m³, ν 0), left end fixed, at thickness/3, /6, /9 (extrude route), against Euler–Bernoulli f = β²/(2πL²) √(EI/(ρA)), β = 1.8751 | decreasing; < 2.5 % at the finest; residual < 1e-7; bending in z | 15.5, 3.66, 1.17 %; residuals ≤ 1.1e-9 |
| FE3 | A rod 0.1 × 0.1 × 0.4 m along z (E 200 GPa, ρ 7850 kg/m³, ν 0), z0 fixed, the four sides on rollers, at 50, 25, 12.5 mm, against the exact f_n = (2n − 1)/(4L) √(E/ρ) of this 3D problem, for the first two axial modes (picked by shape) | order ≥ 1.8 per halving; f_h > f at every size; tetrahedra ≥ 4× and z levels ≥ 2× per halving | orders 1.96, 1.99 and 1.95, 1.98; errors 1.5e-3 → 9.97e-5 and 1.4e-2 → 9.0e-4; above f at every size |
| FE4 | The rod at 25 mm with E × 4, ρ × 4, and written in mm | f × 2, f / 2, f within 1e-12, 1e-12, 1e-10 | exact (0) |
| FE5 | `mass_total` on a box and on the card | ρV within 1e-12 | passes |
| FE6 | `close_pairs` on constructed frequencies: within 1e-4 listed, 2e-4 not, a three-way group as consecutive pairs | exact | passes |
| FE7–FE10 | refusals in words before any solve, the size bound, the helpers, the saved files | exact | all |

FE3 is the gated convergence evidence: its reference is the exact solution of the same 3D problem, and
a conforming consistent-mass discretization bounds every frequency from above, so the error is never
zero.

**Independent reference.** On the same mesh, scikit-fem's own stiffness and consistent mass give the
same six frequencies within 5.8e-14 (gate 1e-9), and the same mode subspaces:
[3D structural modes](../../reference-comparisons.md#3d-structural-modes). The engine's own check is
`tests/galerkin/test_crosscheck_skfem_structural_modes3d.py`.

**Studies, recorded only (no gate).** `tests/simcase/test_mechanics_modes3d_study.py`:

- FE2's second mode on both routes, the signed error against Euler–Bernoulli and the change of the
  mode-2 frequency itself from /6 to /9 (the cantilever on the meshloom route is a box feature with x0
  fixed):

  | Route | /3 | /6 | /9 | change /6 → /9 |
  |---|---|---|---|---|
  | extrude | +1.17 % | −0.72 % | −1.13 % | −0.41 % |
  | meshloom | +3.24 % | −0.09 % | −0.81 % | −0.72 % |

  Mode 1 on meshloom: +10.0, +2.49 and +0.83 %.
- The square cantilever's bending pair at 2 mm: 690.94 and 709.54 Hz on the extrude route (2.6 %
  apart), 701.37 and 702.00 Hz on meshloom (9.0e-4).
- FE11, time and memory at the size bound: a 1 m steel cube held on z0, meshed at 31.5 mm to 94,683
  displacement unknowns, each count run in a fresh process (Linux, a four-core Intel Xeon at 2.30 GHz
  with 15 GB, 2026-12-04):

  | Modes | Run | Solve | Peak resident memory |
  |---|---|---|---|
  | 12 | 347 s | 327 s | 3.81 GB |
  | 100 | 319 s | 300 s | 3.82 GB |

  The peak is the factorization's, not the mode count's. Scaled linearly to the 100,000-unknown bound
  it is about 4.0 GB. The registered stop at 4 GB was not reached, but the margin is thin: a compact
  body near the bound needs a machine with more than 4 GB free.
  Since 2026-12-24 a compact solid is factored in a nested-dissection order: a cube of 98,304 unknowns takes 86 s of
  processor time for 12 modes instead of 258 s, and 201 s for 100 modes instead of 439 s, with a peak of 3.6 GB instead of
  3.9 GB (the engine alone, on another machine than the table's).

At `element_order: 2` (registered 2026-12-24 before the code; `tests/simcase/test_mechanics_modes3d_order_2.py`,
`tests/simcase/test_studio_structure3d.py`):

| Check | Case | Threshold | Measured |
|---|---|---|---|
| N1 | order 1 against the key left out, and the document above against the version before | SHA-256 identical | identical |
| N2 | the run against the engine called directly and `solve_modes3d` on the read-back | SHA-256 identical | identical |
| N3 | against `galerkin.prestressed_modes3d` without a prestress: frequencies; mode subspaces | 1e-8; 1e-6 | 2.5e-12; 2.4e-15 |
| N4 | the cantilever of FE2 at 12 and 6 mm against a Timoshenko beam (680.98 Hz) | 0.5 %, not rising | +0.093, +0.009 % |
| N5 | a clamped 100 × 100 × 1 mm plate, ν 0.3, 5 mm elements, one through the thickness, against thin-plate theory | 2 % | +0.72 % |
| N6 | a free ten-node body (on the operators; documents refuse it): rigid motions below 1e-9 of the first elastic eigenvalue; the rod of FE3 at 50 mm, first axial mode | six; 1e-5 | six, at most 2.4e-12; 3.1e-7 |
| N8 | an order 2 document in Studio: the run, the record, the probe at a vertex | identical | identical |

## Limitations

- **Linear tetrahedra are stiff in bending**, so bending frequencies come out high: FE2's first mode is
  15.5, 3.66 and 1.17 % above Euler–Bernoulli at three, six and nine elements through the thickness.
  Use `element_order: 2` for bending.
- **FE2's second mode is recorded, not gated** (post hoc, after measurement). It was registered as
  decreasing and below 1 % at thickness/9. It measured +1.17, −0.72 and −1.13 % against the beam on
  the extrude route: the error crosses zero. The solid lies below the beam (shear and rotary inertia,
  at L/w = 6.7) by about the discretization error at /6, so the beam cannot show convergence there.
  Its frequency still falls 0.41 % from /6 to /9.
- **A repeated frequency is split by the mesh** (post hoc, after measurement). A square cantilever's
  two bending modes are equal in the exact problem. At 2 mm they are 2.6 % apart on the extrude route
  and 9.0e-4 on meshloom, so `close_pairs` flags only exact or near-exact repeats (within 1e-4). A
  shape inside a listed pair is one basis of its plane.
- **Memory near the size bound.** FE11 measured 3.81 GB peak at 94,683 unknowns on a cube (about
  4.0 GB scaled to the bound), whatever the mode count.
- Supported bodies only, no free-free modes. Only the lowest modes. No damping, prestress, modal
  mass or participation factors. Bonded at every interface, small strain, constant isotropic materials.
- The size bound is 100,000 displacement unknowns (76,000 at `element_order: 2`), the count up to which the other 3D mechanics
  types may factor; the eigen solve factorizes the stiffness once, as that bound assumes. The static
  types go on to 1,500,000 unknowns by iteration alone; this type does not.
- The results of `run` are not exported to other formats.
