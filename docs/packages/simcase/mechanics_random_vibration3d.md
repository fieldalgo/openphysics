# RMS response of a 3D component to random base vibration (`mechanics.random_vibration3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_random_vibration3d.md)

[Documentation home](../../README.md)

`mechanics.random_vibration3d` finds the RMS displacement, acceleration and stress of one supported `3d`
component whose supports are shaken by a random acceleration, as on a shaker table, and the response
densities at points you name. The solve superposes the lowest natural modes:
[`galerkin.random_vibration3d.solve_random_vibration_3d`](../galerkin/random_vibration3d.md) holds the method
and its limits. Geometry, mesh routes, boundary names, supports and materials are those of
[`mechanics.modes3d`](mechanics_modes3d.md). Studio does not open this type.

```json
{
  "openphysics": "0.3",
  "name": "Cantilever on a shaker",
  "geometry": {"version": 1, "components": {"beam": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 120, "ymin": 0, "ymax": 18, "zmin": 0, "zmax": 12},
    "background": {"material": "aluminium"}}}},
  "materials": {"aluminium": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.33, "mass_density": "2700 kg/m^3"}},
  "physics": {"shaker": {
    "type": "mechanics.random_vibration3d",
    "supports": {"x0": "fixed"},
    "excitation_direction": [0, 0, 1],
    "frequency": {"unit": "Hz", "values": [20, 80, 350, 2000]},
    "base_acceleration_spectral_density": {"unit": "m^2/s^3", "values": [0.9617, 3.847, 3.847, 0.6732]},
    "modal_damping_ratio": 0.02,
    "mode_count": 6,
    "response_points": {"tip": ["120 mm", "0 mm", "0 mm"]},
    "element_order": 2}},
  "mesh": {"element_size": "4 mm"}
}
```

The box above needs `meshloom`, the 3D mesher that `pip install "openphysics[cad]"` adds. A plain box also runs without it, written as
[one `layers` feature](../../capabilities.md#3d-shapes-that-need-meshloom); the support `x0` is then named `left`.

```sh
python -m simcase example random_vibration_cantilever -o shaker.json
python -m simcase run shaker.json
```

```python
from simcase import Document, run
result = run(Document.load("shaker.json"))
result.rms_displacement                       # (N, 3) m, relative to the base
result.rms_acceleration                       # (N, 3) m/s^2, absolute
result.frequency, result.displacement_spectral_density[:, 0, 2]   # Hz, m^2/Hz at the tip, along z
```

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio`, `.mass_density` | as in `mechanics.modes3d` |
| `physics.<name>.supports` | `{boundary: "fixed" \| "roller"}`; this key or `prescribed_displacement` is required. Every held component moves with the base |
| `physics.<name>.prescribed_displacement` | `{boundary: {"y": "0 mm", "z": "0 mm"}}`: components held at zero [one by one](mechanics_modes3d.md#holding-single-components) |
| `physics.<name>.mode_count` | required: how many of the lowest modes, 1 to 100 |
| `physics.<name>.excitation_direction` | required: three bare numbers, the direction the base moves in; normalized |
| `physics.<name>.frequency` | required: at least two breakpoints of the density, strictly increasing and above 0 |
| `physics.<name>.base_acceleration_spectral_density` | required: the one-sided density at each breakpoint, above 0, in `m^2/s^3`, which is (m/s²)²/Hz |
| `physics.<name>.modal_damping_ratio` | the fraction of critical damping, above 0 and below 1 (2 % is `0.02`): one number, or `{"values": […]}` with one per mode. For an overdamped mode (1 or more) give the Rayleigh coefficients, or call the engine |
| `physics.<name>.mass_proportional_damping_coefficient`, `.stiffness_proportional_damping_coefficient` | Rayleigh damping, such as `"30 1/s"` and `"2e-6 s"`, in place of the ratio |
| `physics.<name>.response_points` | optional: `{name: [x, y, z]}`, the points whose densities are saved |
| `physics.<name>.accept` | `{"W-MODES-INCOMPLETE": "reason"}`: acknowledges the warning below; `W-P1-LOCKING`, of [too few elements in bending](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending), likewise |
| `physics.<name>.element_order` | 1 (linear tetrahedra, the default) or 2 (ten-node tetrahedra, which do not lock in bending; [element order](#element-order)) |
| `mesh.element_size` | required |

A density in g²/Hz is multiplied by 9.80665² = 96.17 to give m²/s³; `g^2/Hz` itself is refused, because `g` is
the gram here. Between breakpoints the density is a straight line on log-log axes, and it is zero outside
them.

Damping is required: give the ratio or at least one positive Rayleigh coefficient, not both.

**Response points are mesh nodes.** The corners of the geometry are always nodes. A point that is not a node,
within 1e-9 of the largest extent of the mesh, is refused before the solve with the position of the nearest
node. It is not moved there.

**Too few modes.** When the highest mode lies below the last breakpoint, the run warns with
`W-MODES-INCOMPLETE`: modes inside the band may be missing. Ask more modes. With `--strict` the unacknowledged
warning gives exit code 3.

Modes above the band still follow the base, as a spring does. The run also warns when they would change the largest RMS
displacement or stress by more than an estimated 4 %, for example when the body is shaken along its axis and its axial mode is not among
the modes. That bar moved and strained almost not at all, without a word, before this check (2026-12-24). The estimate adds
their static response to the modes found, amplified as a mode at the highest frequency found would be; the result
itself stays without it. The absence of the warning does not show convergence near the supports or in a light part of the body, where stress and
acceleration converge slowly. For an acceleration ask modes up to 1.5 times the last breakpoint; for the stress of a light part repeat with more
modes ([measurements](../galerkin/random_vibration3d.md#limitations)).

Loads, a design spectrum and `response_nodes` are refused by name.

## Element order

`element_order: 2` solves on galerkin's ten-node `QuadraticMesh3D` of the mesh. A support then holds every vertex and
edge node of its faces. Nodal arrays are on every ten-node dof, `tetrahedra` is (T, 10), stresses are the volume mean of
each tetrahedron, the layout is `random-vibration3d-p2-node-tet-regions-v1`, and the summary adds `element_order` and `mesh.quadratic_nodes`. A response point may
then be an edge midpoint. Absent
or `1`, a document runs as before, to the bit.

The size bound is 76,000 displacement unknowns: a compact cube of 75,141 peaks at 3,400 MiB, under the 4 GiB line of the
bound (one BLAS thread, 4-core 15 GiB Linux container, 2026-12-24). How wide elements may be against the thickness is on
the [harmonic page](mechanics_harmonic3d.md#element-order).

## Results

The result format is `mechanics.random_vibration3d-result-v1`, layout
`random-vibration3d-p1-node-tet-regions-v1`. `fields.npz` holds the mesh, the held components and the engine's
arrays, unchanged:

- `frequency` (F,), the integration grid, and `base_acceleration_spectral_density` (F,) on it;
- per mode: `modal_frequency` (the engine's `natural_frequency`), `modal_damping_ratio`,
  `participation_factor`, `effective_mass`;
- `rms_displacement` (N, 3), `rms_acceleration` (N, 3), `rms_stress` (T, 3, 3);
- with response points: `response_node_ids` (P,), `displacement_spectral_density` (F, P, 3) and
  `acceleration_spectral_density` (F, P, 3), in the order of the document.

The grid has 8 points across the half-power bandwidth of the least damped mode, galerkin's default, and the
breakpoints, with more points between two breakpoints where the density climbs or falls steeply. A grid of more than two million points is refused at `frequency`. Densities of the element
stresses are not saved; the RMS stress is.

`summary.json` has the envelope, field maps, route, regions, materials, mesh and supports of the 3D mechanics
types, and:

| Summary key | Meaning |
|---|---|
| `base_excitation` | the breakpoints as read and the RMS of the input over the band |
| `modes` | per mode: frequency, damping ratio, participation factor, effective mass and its ratio |
| `total_mass`, `all_mode_effective_mass` | kg: the body, and what every mode together would carry |
| `largest_rms_displacement_by_axis`, `largest_rms_acceleration_by_axis` | per axis: the value, its node and position |
| `largest_rms_stress_by_component` | on xx, yy, zz, yz, xz, xy: the value in Pa, its tetrahedron and centroid |
| `response_points` | per point: node, position, RMS displacement and acceleration |

Displacement is relative to the base and acceleration is absolute. An RMS is one standard deviation, not a
peak. A run and the direct engine call on the same mesh give identical arrays.
`simcase.solve_random_vibration3d(doc, mesh)` solves on an existing mesh or its read-back, and
`simcase.check_random_vibration3d` refuses what `run` refuses before the solve. Export to other formats
refuses this layout; read `fields.npz`.

## Validation

In these checks "the example" is on a 4 mm mesh, as when they were registered.

`tests/simcase/test_mechanics_random_vibration3d.py` holds the checks fixed before implementation (2026-12-23).
Measured on Linux, Python 3.12, one OpenBLAS thread, with the Haswell and SkylakeX kernels; both give the same
verdicts. All are met.

| Check | Case | Threshold | Measured |
|---|---|---|---|
| B1–B3 | The example through `simcase.run`, on an existing mesh, on its read-back and as saved, against `solve_random_vibration_3d` called with SI inputs written in the test | every array identical, with dtype and shape | identical |
| RV1 | One mode, a flat density over [f₁/100, 100 f₁]: RMS tip displacement against Miles' formula and an adaptive quadrature, with the mode of a `mechanics.modes3d` document and a mass matrix written in the test | 1e-3 and 1e-5 | 1.3e-4 and 2.1e-6 |
| RV2 | RMS of the example's input against the closed form of its power laws | 1e-4 | 1.4e-6 |
| U1 | The example in m, Pa, kHz | 1e-9 | identical |
| W2 | The highest mode below and above the end of the band | the warning only below | passes |
| Densities at a point (added before measuring) | Displacement and absolute acceleration densities at the tip against a superposition written in the test, with a ratio per mode and with Rayleigh damping | 1e-9 of the largest value | ≤ 8.1e-15 |

Eight deliberate mistakes each make the test file fail: the direction or the damping ignored, the Rayleigh
coefficients swapped, another node taken, a point moved to the nearest node, a coarser grid, and the warning
given always or never.

At `element_order: 2` (registered 2026-12-23 before the code; `tests/galerkin/test_structural_time_and_base_p2.py`,
`tests/simcase/test_element_order_2_dynamics3d.py`):

| Check | Case | Threshold | Measured |
|---|---|---|---|
| O1, O2 | as for [`mechanics.harmonic3d`](mechanics_harmonic3d.md#validation) | SHA-256 identical | identical |
| R1 | frequencies and RMS displacements against a hand superposition of the ten-node modes | 1e-8 | 1.6e-11 |
| R2 | base excitation: the effective masses of all modes of a small mesh against rᵀM_f M_ff⁻¹ M_fᵀr | 1e-8 | 5.6e-16 |

## Limitations

- One translational base input in one direction. No rotations, correlated axes or several inputs.
- Only the modes asked respond; there is no correction for the rest. Absolute acceleration and stress near the
  supports converge slowly with `mode_count`.
- No von Mises RMS, peak factor or fatigue from a density.
- Linear tetrahedra (`element_order: 1`) are stiff in bending, and the run warns of it ([`W-P1-LOCKING`](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending)); see the [measurements of
  `mechanics.modes3d`](mechanics_modes3d.md#limitations). The example's first frequency is 762.2 Hz on linear
  tetrahedra of 4 mm, 701.2 Hz of 1.6 mm (8 s) and 686.1 Hz on its ten-node tetrahedra of 4 mm (2 s), against 685.4 Hz of
  the Euler–Bernoulli beam. The largest stress is at the edge of the clamped face, where it is singular (2.34, 3.00 and
  2.06 MPa on those meshes): with a Poisson's ratio above 0 it grows without end as the elements shrink, about as size^-0.3
  (ten-node: 2.06, 2.09 and 2.22 MPa on 4, 3 and 2.4 mm). Read a stress away from the clamp: beyond 5 % of the length it is 1.71, 1.76 and 1.79 MPa.
- The size bound is 100,000 displacement unknowns (76,000 at `element_order: 2`), and 50,000,000 values in the per-mode arrays.
- Parts a few micrometres across: the eigenvalue solve converges less well than on larger parts.
- Headless only: Studio does not open this type. No multiphysics coupling.
- Verified on Linux.
