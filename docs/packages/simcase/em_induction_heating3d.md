# Induction heating of a 3D component (`em.induction_heating3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/em_induction_heating3d.md)

[Documentation home](../../README.md)

`em.induction_heating3d` heats one `3d` component by the eddy currents that stranded solenoid coils induce in it.
On one mesh it solves two problems, one way:

1. the time-harmonic eddy currents of
   [`galerkin.eddy_current3d.solve_eddy_current_3d`](../galerkin/eddy_current_3d.md) at one frequency (lowest-order
   Nédélec tetrahedra);
2. steady heat with the time-averaged induced loss of every tetrahedron as the source,
   [`galerkin.induction_heating3d.solve_steady_induction_heat_3d`](../galerkin/induction_heating_3d.md).

The geometry, mesh routes and boundary names are those of [`thermal.steady3d`](thermal_steady3d.md). Studio's
[3D model](studio_3d.md#electromagnetic-and-acoustic-kinds) builds and runs it too.

```json
{
  "openphysics": "0.3",
  "name": "Copper rod heated inside a long solenoid",
  "geometry": {"version": 1, "components": {"coax": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": -4, "xmax": 4, "ymin": -4, "ymax": 4, "zmin": 0, "zmax": 0.5},
    "background": {"material": null},
    "features": [
      {"id": "shell", "name": "shell", "type": "cylinder", "cx": 0, "cy": 0, "r": 3, "zmin": 0, "zmax": 0.5, "material": "air"},
      {"id": "winding", "name": "winding", "type": "cylinder", "cx": 0, "cy": 0, "r": 2, "zmin": 0, "zmax": 0.5, "material": "air"},
      {"id": "gap", "name": "gap", "type": "cylinder", "cx": 0, "cy": 0, "r": 1.5, "zmin": 0, "zmax": 0.5, "material": "air"},
      {"id": "rod", "name": "rod", "type": "cylinder", "cx": 0, "cy": 0, "r": 1, "zmin": 0, "zmax": 0.5,
       "material": "copper", "element_size": "0.25 mm"}]}}},
  "materials": {"copper": {"electrical_conductivity": "5.8e7 S/m", "thermal_conductivity": "50 W/(m K)"},
                "air": {"thermal_conductivity": "0.5 W/(m K)"}},
  "physics": {"heat": {"type": "em.induction_heating3d", "frequency": "17469.2 Hz",
    "coils": {"solenoid": {"type": "solenoid", "center": ["0 mm", "0 mm"], "inner_radius": "1.5 mm",
                           "outer_radius": "2 mm", "zmin": "0 mm", "zmax": "0.5 mm", "turns": 1, "current": "10 A"}},
    "prescribed_temperature": {"shell.side": "300 K"}}},
  "mesh": {"element_size": "0.5 mm"}
}
```

This is `examples/simcase/induction_rod_in_solenoid.json`: a copper rod of radius 1 mm inside the winding of a
long solenoid (one turn over 0.5 mm at 10 A: 2000 turns per metre, H0 = 2 × 10⁴ A/m). At this frequency the skin
depth is 0.5 mm, half the radius.

```python
from simcase import Document, run
result = run(Document.load("induction_rod_in_solenoid.json"))
result.temperature           # (N,) K
result.loss_density          # (T,) W/m^3, 0 outside the conductors
result.induced_power         # W
result.magnetic_flux_density()   # (T, 3) complex T at the coil currents, exp(-i omega t)
result.coil_resistance_inductance()   # (R, L) per coil pair
```

## Keys

| Key | Meaning |
|---|---|
| `materials.<m>.electrical_conductivity` | S/m, ≥ 0; absent: 0 S/m (a non-conductor). A constant only. |
| `materials.<m>.relative_permeability` | real, > 0; absent: 1 |
| `materials.<m>.thermal_conductivity` | W/(m K), required for every material the mesh uses; a constant only |
| `physics.<name>.frequency` | Hz, > 0, required |
| `physics.<name>.accept` | `{"W-SKIN-DEPTH": "reason"}`: acknowledges the warning of [cells too large for the skin depth](../galerkin/wave_cells.md#skin-depth); `W-CONDUCTOR-LOSS-MESH` in the same way for [cells that make the loss too high](../galerkin/wave_cells.md#thin-sheets). Where the skin depth rule speaks, accepted or not, the loss of that conductor is not judged |
| `physics.<name>.coils` | required, 1 to 8 coils `{name: coil}` ([Coils](#coils)) |
| `physics.<name>.flux_walls` | optional list of boundary names where n × A = 0; every other outer face is natural (n × H = 0) |
| `physics.<name>.prescribed_temperature`, `inward_heat_flux`, `convection` | as [`thermal.steady3d`](thermal_steady3d.md); at least one prescribed temperature or positive convection |
| `mesh.element_size` | required; a feature's `element_size` refines its region (the conductor's should resolve the skin depth: [`W-SKIN-DEPTH`](em_magnetic3d.md#is-a-conductors-mesh-fine-enough-for-its-skin-depth) says when it does not) |

Refused by name: `heat_source_density` (the source is the induced loss), `element_order` (linear tetrahedra only),
`initial_temperature` and `iteration` (one way at a constant conductivity), conductivity, permeability and thermal
conductivity on the physics entry, `outward_heat_flux` (`E-KEY-UNKNOWN`). Refused by value, before meshing: a
`frequency` ≤ 0; no coil or more than 8; a negative conductivity; a permeability ≤ 0 or complex; a
temperature-dependent conductivity; no material with a conductivity above 0 (`E-CONTRACT` at `materials`); no
prescribed temperature and no positive convection (`E-KEY-MISSING`); the coil values below.

`simcase.solve_induction_heating3d(document, mesh)` solves on a mesh of `build_thermal3d_mesh` (or that mesh read back
by `mesh3d_from_arrays`) and gives `run`'s result bit for bit, with no mesh time.

## Coils

```json
"coils": {"<name>": {"type": "solenoid", "center": [x, y], "inner_radius": b, "outer_radius": c,
                     "zmin": z0, "zmax": z1, "turns": N, "current": I}}
```

A solenoid is a winding of `turns` turns spread uniformly over the annulus b ≤ r ≤ c around the z-parallel axis through
(x, y), between z0 and z1. `current` is the real current amplitude (A, peak); every coil is in phase. Its current
density per ampere is `galerkin.magnetostatics3d.curl_current_density` of the field

```text
T = z_hat (N / (z1 - z0)) tau(r) chi(z),   tau = 1 for r < b, (c - r)/(c - b) for b <= r <= c, 0 for r > c,
                                            chi = 1 for z0 <= z <= z1, 0 otherwise
```

whose curl is an azimuthal current of N I / (z1 − z0) / (c − b) A/m² inside the annulus. The interpolation of T on
the mesh edges makes the current density divergence free on the mesh. Each coil is one port of the eddy-current solve
(a stranded coil of zero DC resistance), and the loss is that of the field at the given currents. The winding's own
resistance loss is not a heat source.

The winding must lie in non-conducting material, and its ends must lie on mesh faces. Refused (`E-CONTRACT` at the
coil or its key), after meshing and before any solve:

- `inner_radius` ≥ `outer_radius` or below 0, `zmax` ≤ `zmin`, `turns` < 1, `current` ≤ 0, a `center` that is not two
  lengths (before meshing, `E-DOMAIN` or `E-CONTRACT`);
- a mesh edge inside the coil's outer radius that crosses `zmin` or `zmax`: the interpolated current would be wrong
  there. Give the coil region its own z range in the geometry (as a feature boundary), or let the coil span the whole
  height;
- a winding whose current density is not zero (to 10⁻⁹ of its largest value) in a conducting tetrahedron, naming the
  regions;
- a winding that carries no current on the mesh.

A winding the mesh does not resolve warns (`W-COIL-RESOLUTION` at the coil), after meshing: the coil's magnetic
moment on the mesh, ½ ∫ (x − x_c) × J dV, is compared with the exact moment πN(c³ − b³)/(3(c − b)), and a ratio off 1
by more than 2 % gives the ratio, the winding's width and the mean size of the cells that carry it. The run goes on;
forces, fields and impedances scale with that moment. On a 5 mm mesh a 6–14 mm winding gives 0.994, a 2–3 mm one
0.588 and a 0.5–1 mm one 3.32. Every kind that takes these coils (`em.magnetostatics3d`, `em.eddy_current3d`,
`em.transient_eddy3d`, `em.moving_conductor3d`) checks the same way.

## Results

`em.induction_heating3d-result-v1`, layout `induction3d-p1-node-tet-regions-v1`, saved as `summary.json`,
`fields.npz`, `model.json` and `log.txt` (as `joule.steady3d` saves its result).

| Array | Shape | Unit | |
|---|---|---|---|
| `node_coordinates`, `tetrahedra`, `tetrahedron_regions` | (N, 3), (T, 4), (T,) | m | the mesh |
| `electrical_conductivity` | (T,) | S/m | per tetrahedron |
| `heat_source_density` | (T,) | W/m³ | the time-averaged induced loss (the heat source), galerkin's `induction_loss_density_3d` |
| `magnetic_flux_density` | (T, 3) complex | T | the phasor at the coil currents, exp(−iωt) |
| `temperature` | (N,) | K | |
| `heat_flux` | (T, 3) | W/m² | |
| `generated_heat_rate`, `reaction_heat_rate`, `outward_convective_heat_rate` | (N,) | W | nodal |
| `thermal_prescribed_node_ids`, `prescribed_temperature` | (P,) | —, K | |

The summary adds the frequency, per region its induced power, per coil its turns, current, resistance R = Re Z and
inductance L of the solve's impedance Z = R + jωL (the matrices too), and `balance`: `induced_power`,
`generated_heat_rate`, `outward_heat_rate` (each equal to the induced power to 10⁻¹⁰, the engine's check), the heat
rate of each fixed-temperature name and the temperature range.

The example: 2,080 tetrahedra, 0.5 s (one thread); induced power 16.25 mW (1.6 % above the closed form at this
coarse mesh), up to 311.30 K.

## Validation

Criteria were registered before the implementation (2026-12-20). Tests:
`tests/simcase/test_em_induction_heating3d.py` (27 tests, about 12 s at one thread); the closed form is
`tests/simcase/induction3d_reference.py`.

**Case X, a rod in a long solenoid.** The example's geometry with the winding over the whole height: the field is
z-directed and the same at every height, the natural conditions on the z faces and beyond the winding are exact, and
the problem is the infinite one. The closed form, written with SciPy Bessel functions and quadrature and nothing from
galerkin, is H_z(r) = H0 J0(kr)/J0(ka), J_φ = −dH_z/dr, p = |J_φ|²/(2σ), with k = (1 − j)/δ; the loss inside radius s by
the Lommel integral (checked against quadrature to 10⁻¹⁰); and the radial steady temperature with k = 50 W/(m K) in the
rod and 0.5 outside, 300 K at r = 3 mm. Two frequencies, δ/a = 1 and 0.5; three meshes, `element_size` 0.5, 0.354 and
0.25 mm, the rod's δ/2, δ/2.83 and δ/4.

| | Check | Criterion (finest mesh) | δ/a = 1: L0, L1, L2 (order) | δ/a = 0.5: L0, L1, L2 (order) |
|---|---|---|---|---|
| X1 | induced power against the closed-form loss | ≤ 1e-2, decreasing, least-squares order ≥ 1 | 2.66e-2, 1.11e-2, 6.09e-3 (2.13) | 1.57e-2, 1.01e-2, 5.42e-3 (1.54) |
| X2 | temperature rise at the node nearest the axis at mid-height | ≤ 1e-2, decreasing | 3.12e-2, 1.41e-2, 7.87e-3 | 7.34e-3, 5.53e-3, 1.95e-3 |
| X2 | largest nodal temperature error / the centre rise | ≤ 2e-2, decreasing | 3.18e-2, 1.44e-2, 8.09e-3 | 1.90e-2, 1.28e-2, 7.26e-3 |
| X3 | element loss density against p at the centroid radius, relative L2 over the rod | ≤ 1e-1, decreasing | 3.41e-2, 1.87e-2, 1.05e-2 | 4.55e-2, 3.18e-2, 1.81e-2 |
| X4 | generated and outward heat rate against the induced power | ≤ 1e-10 | ≤ 6e-14 | ≤ 1e-15 |

The meshes have 935 to 12,232 tetrahedra; the finest took 3.2 s.

| | Check | Criterion | Measured |
|---|---|---|---|
| I1 | the example against `solve_eddy_current_3d` and `solve_steady_induction_heat_3d` called by the test with its own winding field, conductivity, permeability and 300 K nodes; also through `solve_induction_heating3d` on the read-back mesh | SHA-256 of temperature, loss density, flux density, impedance and induced power equal | equal |
| I2 | the same document in m | ≤ 1e-10 | 0 (identical) |
| I3 | the geometry cut at z = 0.25 mm: two coils over the halves (one turn each at 5 A) against one coil over the height (one turn at 10 A) | ≤ 1e-9 (loss density, temperature, flux density) | 1.7e-14 |
| — | refusals by name and value (before meshing unless noted), each with one error diagnostic | code and path | met |
| — | `simcase explain` lists the frequency, each coil value and the thermal keys with SI values; `simcase fix` writes `"10A"` as `"10 A"` and the fixed document runs bit-identical | | met |

The same tests pass with the Haswell and SkylakeX OpenBLAS kernels (one thread); the X errors agree to three digits.

## Limitations

- One way at a constant conductivity: the engine's σ(T) iteration is not offered on documents. Nothing melts: check the maximum temperature against the
  melting points; the log and `summary.json` say so.
- Stranded solenoids about z-parallel axes only, all in phase; no solid conductors driven between terminals, no
  applied wall fields, no complex or phase-shifted currents.
- The winding resistance and hysteresis losses are not heat sources. Steady heat only.
- The element loss density converges at first order on lowest-order Nédélec tetrahedra (see the
  [engine page](../galerkin/induction_heating_3d.md#validation)); the total loss and the temperature converge faster.
  Curved faces are sampled, so the measured orders include the facet error of the cylinders.
- **No stored values of an independent tool for this layer.** The engine page records scikit-fem stored values for the
  engine; this page checks the document layer against a closed form and against direct engine calls.
