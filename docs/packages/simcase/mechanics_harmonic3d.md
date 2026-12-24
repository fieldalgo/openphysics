# Harmonic response of a supported 3D component (`mechanics.harmonic3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_harmonic3d.md)

[Documentation home](../../README.md)

`mechanics.harmonic3d` finds the steady harmonic response of one supported `3d` component of a version 1
geometry block to loads that vary as exp(−iωt) at one or more frequencies:
[K − ω²M − iω(αM + βK)] u = f on linear or ten-node tetrahedra, with optional Rayleigh damping. It is the fourth type
of the kind `mechanics3d`, beside [`mechanics.elasticity3d`](mechanics_elasticity3d.md),
[`mechanics.modes3d`](mechanics_modes3d.md) and [`mechanics.buckling3d`](mechanics_buckling3d.md).
Geometry, mesh routes, boundary names, supports and loads are those of `mechanics.elasticity3d`; the
materials are those of `mechanics.modes3d`. The solve is
[`galerkin.structural_harmonic3d.solve_structural_harmonic_3d`](../galerkin/structural_harmonic3d.md).
Studio does not open this type.

Face names: for a `layers` body, `left` and `right` are the sides at x min and max, `bottom` and `top` the sides at y min and max, and `z0` and `z1` the ends at z min and max ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d)).

The example [`examples/simcase/harmonic_plate.json`](../../../examples/simcase/harmonic_plate.json) is a
100 × 20 × 5 mm aluminium plate clamped at one end with a 1 kPa pressure amplitude on its top face, at
100, 500 and 1000 Hz (its first natural frequency is 417 Hz), on ten-node tetrahedra:

```json
{
  "openphysics": "0.3",
  "name": "Aluminium cantilever plate, harmonic response",
  "geometry": {"version": 1, "components": {"plate": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 20, "zmin": 0, "zmax": 5},
    "background": {"material": null},
    "features": [{"name": "plate", "type": "layers", "z0": 0,
                  "layers": [{"name": "plate", "thickness": 5, "material": "aluminium"}]}]}}},
  "materials": {"aluminium": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.33, "mass_density": "2700 kg/m^3"}},
  "physics": {"response": {"type": "mechanics.harmonic3d", "supports": {"left": "fixed"},
                           "gauge_pressure": {"z1": "1 kPa"},
                           "frequency": {"unit": "Hz", "values": [100, 500, 1000]},
                           "stiffness_proportional_damping_coefficient": "1e-5 s",
                           "element_order": 2}},
  "mesh": {"element_size": "5 mm"},
  "study": {"type": "single"},
  "results": {"save_fields": true, "plots": false}
}
```

```python
from simcase import Document, run
result = run(Document.load("examples/simcase/harmonic_plate.json"))
result.frequency                         # (3,) Hz, as given
result.displacement                      # (3, N, 3) complex, m, exp(-i omega t)
result.maximum_displacement_amplitude    # (3,) m, the largest |u| over the nodes
result.summary()["frequencies"][1]       # {"index": 2, "frequency": ..., "reaction_force_by_support": ...}
```

The example runs on ten-node tetrahedra (`element_order: 2`). Without that key its linear elements are too stiff in bending, and the run warns ([`W-P1-LOCKING`](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending)).

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus`, `.poisson_ratio`, `.mass_density` | as in `mechanics.modes3d` |
| `physics.<name>.supports` | `{boundary: "fixed" \| "roller"}`; this key or `prescribed_displacement` is required |
| `physics.<name>.prescribed_displacement` | `{boundary: {"y": "0 mm", "z": "0 mm"}}`: components held at zero [one by one](mechanics_modes3d.md#holding-single-components) |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "reason"}`: acknowledges the warning of [too few elements in bending](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending) (`W-P1-LOCKING`) |
| `physics.<name>.traction`, `.gauge_pressure`, `.body_force_density` | the load amplitudes, as in `mechanics.elasticity3d`, all in phase; at least one is required |
| `physics.<name>.frequency` | required: one frequency or a tagged array of 1 to 100, each ≥ 0 Hz and given once |
| `physics.<name>.mass_proportional_damping_coefficient` | α ≥ 0 (1/s); absent means 0 |
| `physics.<name>.stiffness_proportional_damping_coefficient` | β ≥ 0 (s); absent means 0 |
| `physics.<name>.response_points` | optional: `{name: [x, y, z]}`, the points whose response is read out; [response points](#response-points) |
| `physics.<name>.element_order` | 1 (linear tetrahedra, the default) or 2 (ten-node tetrahedra, which do not lock in bending; [element order](#element-order)) |
| `physics.<name>.accept` | `{"W-RESONANCE-SKIPPED": "reason"}`: acknowledges the warning of a [skipped resonance](#finding-a-resonance); `{"W-ROUNDING-UNCERTAIN": "reason"}` that of [rounding beside a resonance](#supports-and-run) |
| `mesh.element_size` | required |

A document with no load is refused before the solve: "a harmonic response needs a load: give a traction,
a gauge_pressure or a body_force_density (each is the amplitude of an in-phase load)" (`E-KEY-MISSING` at
`physics.<name>`). A negative frequency is refused at its entry by the quantity's domain (for example
`E-DOMAIN` at `physics.<name>.frequency.values[1]`); a repeated value, or more than 100, is `E-DOMAIN` at
`physics.<name>.frequency`, and so is a negative damping coefficient at its key. A material without a
density is refused as in `mechanics.modes3d`. `gravitational_acceleration` (a static load), `force`, `absolute_pressure`, `mode_count` (it belongs to `mechanics.modes3d`), `plane`, the
material keys on the entry and every heat key are refused by name.

Boundaries of other shapes than a box carry the feature's name: the face of an extruded polygon `L` over its edge `foot` is
`L.foot` ([names of boundaries](geometry_document.md#25d-inside-a-3d-component)).

## Finding a resonance

**A sweep that steps over a peak says so.** With 3 frequencies or more the run looks for the strongest resonance between them, among the
20 lowest modes, and solves for the response there. When its largest \|u\| is more than 10 % above every one listed, it reports the
resonance, its amplitude and the spacing that shows the peak: as the warning `W-RESONANCE-SKIPPED` from 5 frequencies on, a sweep, and
as the note `I-RESONANCE-SKIPPED` for 3 or 4 chosen ones; both at `physics.<name>.frequency`. The example of this page gets the note: at
417 Hz, between its 100 and 500 Hz, the plate moves 0.645 mm, 17 times the largest amplitude it lists. The results do not
change. The search takes about as long as two frequencies, on a small mesh of linear tetrahedra up to seven (`timing.wall_time.resonance_check`), so with 2 it is not made, and the log
says so. How it was judged: [a resonance between the frequencies](../galerkin/structural_harmonic3d.md#a-resonance-between-the-frequencies).

[`mechanics.modes3d`](mechanics_modes3d.md) gives the natural frequencies; use `element_order: 2` there for a part that
bends. A sweep without damping finds a resonance too: a displacement component of the response changes its sign through infinity there, so
its inverse crosses zero.

A steel L-bracket, 6 × 25 mm in section, 100 mm long and 80 mm high, clamped at the foot and loaded with 15 N at the tip,
gave 217 Hz on 6 mm and 216.6 Hz on 4 mm elements in this way. A frame of two beams along the centre lines, estimated with
its static shape, has 223 Hz. The static deflection, asked as 0 Hz, was 0.173 mm against 0.178 mm of the frame. The same load
applied as a step in `mechanics.transient3d` peaked at 1.97 times the static value after half a period. Linear tetrahedra of
2 mm gave 241 Hz and 0.140 mm.

## Element order

`element_order: 2` solves on galerkin's ten-node `QuadraticMesh3D` of the mesh. A support then holds every vertex and
edge node of its faces. The displacement and the reactions are on every ten-node dof, `tetrahedra` is (T, 10), the
stress is the volume mean of each tetrahedron, the layout is `harmonic3d-p2-node-tet-regions-v1`, and the summary adds
`element_order` and `mesh.quadratic_nodes`. Absent or `1`, a document runs as before, to the bit.

At order 1 the run reports `W-P1-LOCKING` when its linear tetrahedra are too stiff, in bending or on too few elements to a wavelength
([estimate and limits](../galerkin/structural_harmonic3d.md#when-linear-tetrahedra-are-too-stiff)).

The size bound is 76,000 displacement unknowns, as for the other factored types at order 2. Measured with this type
on a compact cube (one frequency, one fresh process per point, one BLAS thread, VmHWM, 4-core 15 GiB Linux container,
2026-12-23): 66,528 free unknowns 3,168 MiB and 87 s a factorization, 72,864 (75,141 in all) 3,833 MiB and 141 s,
79,200 4,352 MiB, above the 4 GiB line the bound is set by.

**Cost.** On the same mesh a run has about 6 times the unknowns, takes 2 to 12 times as long and needs 4 to 9 times the
memory beyond the 98 MiB of a started process. For the same error it is far cheaper (one BLAS thread, one fresh process
per run, 2026-12-24; the errors are against ten-node tetrahedra of 2.5 mm and 14 mm):

| Run | Unknowns | Time | Peak memory | Error |
|---|---|---|---|---|
| `harmonic_plate`, 2.5 mm, order 1 | 5,949 | 0.6 s | 161 MiB | max \|u\| at 100 Hz −46 % |
| the same mesh, order 2 | 37,365 | 7.1 s | 666 MiB | the reference |
| 1.25 mm, order 1 | 38,835 | 11.3 s | 737 MiB | −19 % |
| 10 mm, order 2 | 1,863 | 0.1 s | 125 MiB | −1.7 % |
| `response_spectrum_cantilever`, 25 mm, order 1 | 3,102 | 0.8 s | 131 MiB | 34 % too stiff |
| the same mesh, order 2 | 17,958 | 1.7 s | 239 MiB | 0.1 % |
| 7.3 mm, order 1 | 52,050 | 20.8 s | 687 MiB | 4.8 % |
| 100 mm, order 2 | 891 | 0.1 s | 116 MiB | 1.6 % |

Order 2 still needs elements that are not much wider than the plate is thick. A clamped 100 × 100 × 2 mm plate on one
layer of 20 mm elements is 9 % too high in its first frequency, on 10 mm elements 1.6 % (Poisson's ratio 0.33). Near
Poisson's ratio 0.5 it is worse: a 100 × 100 × 2 mm plate clamped at one edge on 12.5 mm elements is 5.7 % above the
frequency at half that size at 0.45. Halve `mesh.element_size` once and compare.

## Supports and run

The supports, their refusals, the rigid-motion rule and the load checks are those of
[`mechanics.elasticity3d`](mechanics_elasticity3d.md#supports). Before the solve the runner applies the
size bound of the factored 3D mechanics types (100,000 displacement unknowns, `E-MESH-COUNT`) and a bound
on the arrays it returns: F × (3N + 9T) complex values (F frequencies, N nodes, T tetrahedra) at most
40,000,000, about 640 MB; above it the run is refused at `physics.<name>.frequency` with the count. It
then calls the engine with E, ν and ρ by region, `prescribed_displacement = {(node, component): 0.0}`,
the face tractions (a gauge pressure p as −p n), the body force, the frequencies and α, β. A run and this
direct call give byte-identical arrays. `simcase.solve_harmonic3d(doc, mesh)` solves on an existing mesh
or its read-back; `simcase.harmonic3d_supports` and `simcase.check_harmonic3d` mirror the other helpers.

At a natural frequency without damping the system is singular. The engine refuses a singular or
numerically singular factorization, and `run` reports it at `physics.<name>.frequency` (`E-DOMAIN`) with
the engine's sentence and "a natural frequency without damping; move the frequency or give damping". Close
to a natural frequency with little damping the response is large but finite. The engine
[corrects it](../galerkin/structural_harmonic3d.md#beside-a-resonance) for the rounding that moves the resonance. When rounding can
still have moved the result by more than 1e-6 of itself the run warns with `W-ROUNDING-UNCERTAIN` (refused by `--strict`; accept it
with `physics.<name>.accept`), and above 1e-4 of the displacement it is refused at `physics.<name>.frequency`: move the frequency
or give damping.
A skipped resonance beside such a frequency is named in the same warning.

## Results

The result format is `mechanics.harmonic3d-result-v1`, layout `harmonic3d-p1-node-tet-regions-v1`, time
convention exp(−iωt). `fields.npz` holds the mesh, `frequency` (F,), and the complex
`displacement` (F, N, 3), `stress` (F, T, 9; xx, xy, xz, yx, …, zz), `reaction_force` (F, N, 3, the force
each support exerts, including inertia and damping), `relative_residual` (F,) and the held components.
`summary.json` has the envelope, field maps, route, regions, materials, mesh and echoed supports of the 3D
mechanics kinds, the loads as given (SI), both damping coefficients, and per frequency:

| Summary key | Meaning |
|---|---|
| `frequencies[j].frequency` | Hz |
| `frequencies[j].modal_damping_ratio` | with damping: α/(2ω) + βω/2, the share of critical damping that the coefficients give a resonance at this frequency; absent at 0 Hz with α above 0 |
| `frequencies[j].maximum_displacement_amplitude`, `.maximum_displacement_node` | the largest \|u\| = √(Σ\|uᵢ\|²) over the nodes, and that node |
| `frequencies[j].reaction_force_by_support` | per support, `supports` before `prescribed_displacement`; where two hold the same component of a shared edge, the first named has all of that reaction, and the sum over the supports is the total; `{"unit": "N", "re": [x, y, z], "im": [x, y, z], "time_convention": …}` |
| `frequencies[j].relative_residual` | the engine's free-equation residual |
| `maximum_relative_residual` | the largest of them |
| `rounding_correction` | only when the engine [corrected](../galerkin/structural_harmonic3d.md#slender-bodies) a frequency, in a slender body or [beside a resonance](../galerkin/structural_harmonic3d.md#beside-a-resonance): by frequency null, or how far rounding can still have moved the displacement and the strain, relative |

The reaction of a fixed bolt hole is not the force of its bolt: see [the force in the bolts of a bracket](mechanics_connections3d.md#the-force-in-the-bolts-of-a-bracket).

Export to other formats refuses this layout as unsupported; read `fields.npz`.

### Response points

```json
"response_points": {"tip": ["100 mm", "0 mm", "0 mm"]}
```

saves the response of the plate at a corner of its free end. A point must be a node of the mesh, as in
[`mechanics.random_vibration3d`](mechanics_random_vibration3d.md); every corner of the geometry is one. Any other place is
refused before the solve with the position of the nearest node. `summary.json` gives per point the node, its position, its
distance from the point asked (rounding only), and the displacement, complex and as an amplitude, at each frequency.
`response_points.csv` has a row per point and frequency with the amplitude and the phase of each component, in m and degrees;
it is written also with `"save_fields": false`. The time convention is exp(−iωt), so a positive phase lags the load.
`displacement_amplitude_m` is the root of the summed squared component amplitudes, √(Σ|u_i|²). When the components are out of
phase it exceeds the largest |u(t)| over a period: in a review's bar at 840 Hz it was 7.02e-6 m against 6.22e-6 m, 13 % more,
on the safe side.

A name that starts with "=", "@", a tab or a carriage return is refused (`E-NAME-FORMULA`), because a spreadsheet reads such a cell as a formula; the CSV holds every name exactly as written. A name may start with "+" or "-" (`+x`, `-x face`), and a spreadsheet may read that as a formula too: import the name column as text.

A point inside a face is no node until the geometry puts a corner there: the nearest node moves with every mesh size, so
the refusal names another node each time. Make the point a corner of the geometry, for instance where a layer boundary
and a feature boundary cross on the face, since every corner of the geometry is a node.

### Stress at a corner

At a sharp re-entrant corner the stress grows with every refinement, so its largest value says nothing. In the bracket above,
under 15 N at rest, the largest von Mises stress of an element is 7.6, 8.6 and 10.5 MPa on elements of 6, 4 and 3 mm. Read the
stress one wall thickness away from the corner instead, as a straight line through the thickness: there the bending stress at
the surface is 8.79, 8.81 and 8.83 MPa, against 8.80 MPa of a beam. For the stress in the corner itself, model its fillet.

## Validation

`tests/simcase/test_mechanics_harmonic3d.py` holds the checks fixed before implementation (2026-12-15).
The type adds no physics of its own, so the checks are on the connection from the document to the engine;
the engine's physics is checked by its own tests ([harmonic response](../galerkin/structural_harmonic3d.md)).
Measured on Linux, 2026-12-15:

| Check | Case | Threshold | Measured |
|---|---|---|---|
| H1 | The example through `simcase.run`, against the engine called directly with arguments the test builds from the mesh; also `solve_harmonic3d` on the `mesh3d_from_arrays` read-back | SHA-256 of frequencies, displacements, stresses, reactions, residuals identical | identical |
| H2 | 0 Hz without damping against `mechanics.elasticity3d` on the same mesh and loads | max difference ≤ 1e-6 of max \|u\|; imaginary part exactly 0 | 7.8e-11; 0 |
| H2 | the damping keys left out against given as 0 | bit-identical | identical |
| H3 | the loads × 2; the body in m and in mm | ×2 within 1e-12; equal within 1e-10 | passes |
| H4 | refused keys, frequencies (negative, repeated, 101), no frequency, no load, no density, negative damping, the array bound, a rigid motion, a load on a held component | code and path, before any solve, the path written once | all |
| H5 | the engine's singular-system refusal | `E-DOMAIN` at `physics.<name>.frequency` with the engine's sentence | passes |
| H6, H7 | the helpers on the read-back mesh, each refusing the other types; the saved files | exact | all |

**Why H2 is 1e-6, not bit for bit.** At 0 Hz without damping the harmonic system is the static stiffness
system, but `mechanics.elasticity3d` may solve it iteratively, while this type factorizes. The two answers agree to the iterative solve's tolerance, not to the bit; 1e-6 of the largest
displacement was fixed before the run, and the example measured 7.8e-11.

**H5 uses a stand-in.** The test replaces the engine with one that raises its singular-system sentence. A
real natural frequency computed by `mechanics.modes3d` need not make the factorization numerically singular
(it depends on the mesh and on rounding), so no real resonance is asserted.

**Recorded only (no gate).** On the example plate with its damping (β = 1e-5 s), 81 frequencies from 0.98 to
1.02 times the first natural frequency of `mechanics.modes3d` on the same mesh (559.116 Hz) put the largest
displacement amplitude (0.27 mm) at 558.836 Hz, one step (0.28 Hz) below, 5.0e-4 relative: a lightly
damped peak sits slightly below the undamped frequency.

At `element_order: 2` (registered 2026-12-23 before the code; `tests/galerkin/test_structural_harmonic3d_p2.py`,
`tests/simcase/test_element_order_2_dynamics3d.py`):

| Check | Case | Threshold | Measured |
|---|---|---|---|
| O1 | order 1 against the key left out; the examples against the version before | SHA-256 identical | identical |
| O2 | the run against the engine called directly and `solve_harmonic3d` on the read-back | SHA-256 identical | identical |
| O3 | 0 Hz without damping against the static ten-node solve, a fixed and a roller support | 1e-9 | 1.3e-10 |
| O4 | the undamped resonance read from the response against the first ten-node mode: the example's plate; a square plate one element thick clamped at one edge | 0.5 % | 2e-10; 3e-9 |
| O5 | a standing P wave in a confined bar, an exact 3D solution (instead of a manufactured one, which needs a body force that varies in space): L2 order | ≥ 2.7 | 2.93 |
| O6 | damping against the superposition of all modes of a small mesh | 1e-8 | 2.6e-10 |
| E1 | the example against half its element size: first frequency; max \|u\| at 100, 500, 1000 Hz | 5 % | 0.7 % too stiff; −0.7, +1.5, +0.1 % |

Response points (registered 2026-12-24 before the code; `tests/simcase/test_response_points3d.py`):

| Check | Case | Threshold | Measured |
|---|---|---|---|
| P1 | a document with points against the same without: the fields; documents without points against the version before | SHA-256 identical | identical |
| P2 | summary and CSV, read back, against the saved fields at the node, at both element orders | equal | equal |
| P3 | the middle of an element edge: a node at order 2; at order 1 refused before the solve | taken; `E-DOMAIN` | passes |
| P4 | the end of a rod pulled along its axis with α damping, 3 and 9 kHz, against the exact solution: amplitude; phase | 1e-4; 0.01° | 5.4e-8; 1.0e-7° |

## Limitations

- **The body carries no static stress.** Under a preload the resonances move: use
  [`mechanics.prestressed_harmonic3d`](mechanics_prestressed_harmonic3d.md).
- **Linear tetrahedra are stiff in bending**, as in `mechanics.modes3d`: at `element_order: 1` resonances of slender parts come
  out high. On linear tetrahedra the example's first natural frequency is 559 Hz at 2.5 mm (45 % too stiff),
  458.6 Hz at 1.25 mm and 445 Hz at 1 mm (about 1 min), against 415.7 Hz on ten-node tetrahedra of 2.5 mm. Use
  `element_order: 2` where a part bends. The run warns
  ([`W-P1-LOCKING`](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending)).
- In-phase loads only: each load is a real amplitude. A load with its own phase is not taken yet.
- Rayleigh damping only (one α and one β for the body); no per-material or modal damping. Away from the two frequencies the
  coefficients were set at, the damping ratio is another one, and a peak can come out several times too low
  ([how far](../galerkin/structural_harmonic3d.md#what-rayleigh-damping-does-away-from-the-two-frequencies-it-was-set-at)): read `modal_damping_ratio` in the summary.
- Supports hold their components at zero. Small strain, constant isotropic materials, bonded at every
  interface.
- The size bound is 100,000 displacement unknowns (the solve factorizes once per frequency), and the
  returned arrays are bounded as above.
- Headless only: Studio's validate answers it, Studio's mesh and run refuse it, and the results are not exported to other formats.
