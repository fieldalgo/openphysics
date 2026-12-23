# Harmonic response of a supported 3D component (`mechanics.harmonic3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_harmonic3d.md)

[Documentation home](../../README.md)

`mechanics.harmonic3d` finds the steady harmonic response of one supported `3d` component of a version 1
geometry block to loads that vary as exp(−iωt) at one or more frequencies:
[K − ω²M − iω(αM + βK)] u = f on linear tetrahedra, with optional Rayleigh damping. It is the fourth type
of the kind `mechanics3d`, beside [`mechanics.elasticity3d`](mechanics_elasticity3d.md),
[`mechanics.modes3d`](mechanics_modes3d.md) and [`mechanics.buckling3d`](mechanics_buckling3d.md).
Geometry, mesh routes, boundary names, supports and loads are those of `mechanics.elasticity3d`; the
materials are those of `mechanics.modes3d`. The solve is
[`galerkin.structural_harmonic3d.solve_structural_harmonic_3d`](../galerkin/structural_harmonic3d.md).
Studio does not open this type.

The example [`examples/simcase/harmonic_plate.json`](../../../examples/simcase/harmonic_plate.json) is a
100 × 20 × 5 mm aluminium plate clamped at one end with a 1 kPa pressure amplitude on its top face, at
100, 500 and 1000 Hz (its first natural frequency on this mesh is 559 Hz):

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
                           "stiffness_proportional_damping_coefficient": "1e-5 s"}},
  "mesh": {"element_size": "2.5 mm"},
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

**The example's mesh is coarse, so the run warns** ([`W-P1-LOCKING`](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending)), and `simcase run --strict` exits 3. It has 2 elements across the plate, and 6 would pass the size bound of this type.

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
| `mesh.element_size` | required |

A document with no load is refused before the solve: "a harmonic response needs a load: give a traction,
a gauge_pressure or a body_force_density (each is the amplitude of an in-phase load)" (`E-KEY-MISSING` at
`physics.<name>`). A negative frequency is refused at its entry by the quantity's domain (for example
`E-DOMAIN` at `physics.<name>.frequency.values[1]`); a repeated value, or more than 100, is `E-DOMAIN` at
`physics.<name>.frequency`, and so is a negative damping coefficient at its key. A material without a
density is refused as in `mechanics.modes3d`. `gravitational_acceleration` (a static load), `force`, `absolute_pressure`, `mode_count` (it belongs to `mechanics.modes3d`), `plane`, the
material keys on the entry and every heat key are refused by name.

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
to a natural frequency with little damping the response is large but finite; nothing refuses it.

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
| `frequencies[j].maximum_displacement_amplitude`, `.maximum_displacement_node` | the largest \|u\| = √(Σ\|uᵢ\|²) over the nodes, and that node |
| `frequencies[j].reaction_force_by_support` | per support, `supports` before `prescribed_displacement`; where two hold the same component of a shared edge, the first named has all of that reaction, and the sum over the supports is the total; `{"unit": "N", "re": [x, y, z], "im": [x, y, z], "time_convention": …}` |
| `frequencies[j].relative_residual` | the engine's free-equation residual |
| `maximum_relative_residual` | the largest of them |

Export to other formats refuses this layout as unsupported; read `fields.npz`.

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

## Limitations

- **The body carries no static stress.** Under a preload the resonances move: use
  [`mechanics.prestressed_harmonic3d`](mechanics_prestressed_harmonic3d.md).
- **Linear tetrahedra are stiff in bending**, as in `mechanics.modes3d`: resonances of slender parts come
  out high (the example's first natural frequency is 559 Hz on this mesh against about 411 Hz for an
  Euler–Bernoulli cantilever of the same plate). The run warns
  ([`W-P1-LOCKING`](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending)). Refine through the thickness before trusting a resonance.
- In-phase loads only: each load is a real amplitude. A load with its own phase is not taken yet.
- Rayleigh damping only (one α and one β for the body); no per-material or modal damping.
- Supports hold their components at zero. Small strain, constant isotropic materials, bonded at every
  interface.
- The size bound is 100,000 displacement unknowns (the solve factorizes once per frequency), and the
  returned arrays are bounded as above.
- Headless only: Studio's validate answers it, Studio's mesh and run refuse it as they refuse
  `mechanics.modes3d`, and the results are not exported to other formats.
