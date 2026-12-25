# 3D magnetostatics and eddy currents (`em.magnetostatics3d`, `em.eddy_current3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/em_magnetic3d.md)

[Documentation home](../../README.md)

Two document types solve the magnetic field of one `3d` component on lowest-order Nédélec tetrahedra:

- `em.magnetostatics3d`: the field of DC port currents,
  [`galerkin.magnetostatics3d.solve_magnetostatics_3d`](../galerkin/magnetostatics_3d.md), and for linear documents
  the inductance matrix (`inductance_matrix_3d`). Materials are linear (μr), nonlinear (a B-H curve) or linear
  permanent magnets.
- `em.eddy_current3d`: the time-harmonic field at one frequency,
  [`galerkin.eddy_current3d.solve_eddy_current_3d`](../galerkin/eddy_current_3d.md), with the induced current
  density, the loss and the port impedance.

The ports are stranded solenoid coils (as in [`em.induction_heating3d`](em_induction_heating3d.md)) and solid
conductors driven between two terminal boundaries. The geometry, mesh routes and boundary names are those of
[`thermal.steady3d`](thermal_steady3d.md). Studio's 3D view sets, runs and shows both types ([Studio 3D](studio_3d.md#magnetic-and-piezoelectric-kinds)).

```json
{
  "openphysics": "0.3",
  "name": "Saturating iron rod inside a long solenoid",
  "geometry": {"version": 1, "components": {"coax": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": -4, "xmax": 4, "ymin": -4, "ymax": 4, "zmin": 0, "zmax": 0.5},
    "background": {"material": null},
    "features": [
      {"id": "shell", "name": "shell", "type": "cylinder", "cx": 0, "cy": 0, "r": 3, "zmin": 0, "zmax": 0.5, "material": "air"},
      {"id": "winding", "name": "winding", "type": "cylinder", "cx": 0, "cy": 0, "r": 2, "zmin": 0, "zmax": 0.5, "material": "air"},
      {"id": "gap", "name": "gap", "type": "cylinder", "cx": 0, "cy": 0, "r": 1.5, "zmin": 0, "zmax": 0.5, "material": "air"},
      {"id": "rod", "name": "rod", "type": "cylinder", "cx": 0, "cy": 0, "r": 1, "zmin": 0, "zmax": 0.5, "material": "iron"}]}}},
  "materials": {
    "iron": {"bh_model": {"type": "frohlich", "initial_relative_permeability": 1000, "saturation_flux_density": "1.5 T"}},
    "air": {}},
  "physics": {"field": {"type": "em.magnetostatics3d",
    "coils": {"solenoid": {"type": "solenoid", "center": ["0 mm", "0 mm"], "inner_radius": "1.5 mm",
                           "outer_radius": "2 mm", "zmin": "0 mm", "zmax": "0.5 mm", "turns": 1, "current": "10 A"}}}},
  "mesh": {"element_size": "0.5 mm"}
}
```

This is `examples/simcase/magnetostatics_iron_rod_in_solenoid.json`: an iron rod of radius 1 mm inside a long
solenoid (one turn over 0.5 mm at 10 A: H0 = 2 × 10⁴ A/m), saturated at about 1.44 T.
`examples/simcase/eddy_current_coaxial_line.json` is the eddy-current example: the same cylinders as a coaxial line,
10 A through a copper inner conductor (`conductors`, terminals `rod.bottom` → `rod.top`) returning through the outer
wall, at the frequency where the skin depth is half the radius.

```python
from simcase import Document, run
static = run(Document.load("magnetostatics_iron_rod_in_solenoid.json"))
static.magnetic_flux_density     # (T, 3) T at the port currents
static.magnetic_field()          # (T, 3) A/m from each material's law
static.magnetic_energy           # J (static.magnetic_coenergy too for a nonlinear document)
static.flux_linkage              # (ports,) Wb
static.inductance                # (ports, ports) H, linear documents; None for a nonlinear one
line = run(Document.load("eddy_current_coaxial_line.json"))
line.current_density             # (T, 3) complex A/m^2, sigma E, exp(-i omega t)
line.magnetic_flux_density       # (T, 3) complex T, exp(-i omega t)
line.loss_density, line.induced_power, line.region_power
line.impedance()                 # (ports, ports) complex ohm, R - i omega L
line.resistance_inductance()     # (R, L)
```

In the time domain: [3D transient eddy currents (`em.transient_eddy3d`)](em_transient_eddy3d.md). Conductors in
steady motion: [3D steady moving conductors (`em.moving_conductor3d`)](em_moving_conductor3d.md).

## Keys

| Key | Type | Meaning |
|---|---|---|
| `physics.<name>.coils` | both | stranded solenoids `{name: coil}`, as [`em.induction_heating3d`](em_induction_heating3d.md#coils) |
| `physics.<name>.conductors` | both | solid conductors `{name: {"region": r, "terminals": [inflow, outflow], "current": I}}` ([Conductors](#conductors)) |
| `physics.<name>.flux_walls` | both | boundary names where n × A = 0; every other outer face is natural (n × H = 0) |
| `physics.<name>.frequency` | eddy | Hz, > 0, required |
| `physics.<name>.accept` | eddy | `{"W-SKIN-DEPTH": "reason"}`: acknowledges the warning of [cells too large for the skin depth](../galerkin/wave_cells.md#skin-depth); `W-CONDUCTOR-LOSS-MESH` in the same way for [cells that make the loss too high](../galerkin/wave_cells.md#thin-sheets). Where the skin depth rule speaks, accepted or not, the loss of that conductor is not judged |
| `physics.<name>.solver` | magnetostatics | `"direct"` (also when absent) or `"hx-pcg"` ([Large models](#large-models)) |
| `materials.<m>.relative_permeability` | both | real, > 0; absent: 1. In a magnet, the recoil permeability |
| `materials.<m>.electrical_conductivity` | eddy | S/m, ≥ 0; absent: 0 S/m. A constant only |
| `materials.<m>.bh_model` | magnetostatics | a nonlinear B-H curve ([B-H curves](#b-h-curves)) |
| `materials.<m>.remanent_flux_density` | magnetostatics | [x, y, z] in T: a linear permanent magnet B = μ0 μrec H + B_r |
| `mesh.element_size` | both | required; a feature's `element_size` refines its region (a conductor's should resolve the skin depth: [`W-SKIN-DEPTH`](#is-a-conductors-mesh-fine-enough-for-its-skin-depth) says when it does not) |

A document gives at least one port (one coil or conductor; a magnetostatic document with a magnet may have none) and
at most 8 in all. The port order of every matrix is the conductors, then the coils, each in document order. Every port
is driven at its real current amplitude (A, peak for eddy currents), all in phase.

Refused by name: `frequency` in a magnetostatic document; `bh_model` and `remanent_flux_density` in any document that
is not `em.magnetostatics3d` (also in other physics types); `element_order` (linear tetrahedra only); `prescribed_temperature` (no heat:
induction heating is `em.induction_heating3d`); conductivity, permeability, `bh_model` and remanence on the physics
entry. Refused by value, before meshing: no port, or more than 8; a coil value out of range (as the induction kind); a
conductor whose region is not a region of the component, whose terminals are not two distinct boundary names, or
whose current is not positive; conductors without `flux_walls`; a `frequency` ≤ 0; a negative conductivity; a
permeability ≤ 0 or complex; a `bh_model` together with `relative_permeability` or `remanent_flux_density`, of an
unknown type, with missing or misplaced keys, μi ≤ 1, B_s ≤ 0 or a table galerkin's `BHCurve` refuses (the message
names its rule); a nonlinear document with more than one port; a remanence that is not three components. After meshing,
before any solve: a terminal whose faces are not all flux-wall faces; a coil whose ends cut mesh edges, that carries no
current or that passes through a conducting tetrahedron (eddy currents).

`simcase.solve_magnetic3d(document, mesh)` solves on a mesh of `build_thermal3d_mesh` (or that mesh read back by
`mesh3d_from_arrays`) and gives `run`'s result bit for bit, with no mesh time.

## Conductors

A conductor is a region carrying the current I from its first terminal boundary to its second. Both terminals must
lie on flux walls (each terminal's faces are part of the faces the `flux_walls` names select): the current enters and
leaves through perfect conductors, which close its loop. In `em.magnetostatics3d` its current density is the DC
conduction current of `galerkin.magnetostatics3d.conduction_current_density` (uniform conductivity in the region); in
`em.eddy_current3d` it is a galerkin `Conductor` driven between the same faces, whose current redistributes by the
skin and proximity effects. In `em.eddy_current3d` (and in
[`em.transient_eddy3d`](em_transient_eddy3d.md)) give each piece of metal one entry.
Name the region by its feature id, and the terminals by boundary names such as `rod.bottom` and `rod.top` (a feature's own
faces on the domain's z planes).

These are refused in the two eddy-current types, because their resistances were wrong:

- **Two entries that drive one piece of metal.** Between the same terminals they have no impedance matrix; between others
  the current of one passes through the other (a cross-shaped conductor had its resistance 37 % high). Faces at one
  potential can be one terminal, through a selection such as `{"boundary": {"any": ["bar.e1", "bar.e3"]}}`. Separate
  currents at three or more terminals of one piece are not available.
- **Two conductors that touch at a terminal**, though they are two regions: each of two copper bars side by side had a
  fifth of its resistance. Leave a gap that does not conduct, or make them one region. Conductors joined only away from
  their terminals are accepted: they are coupled, with the second terminals of all at one 0 V.
- **Undriven metal of another region in contact with a conductor that meets a flux wall**: the wall holds it at 0 V and
  it draws current. A bar with such an arm was 28 % low. Metal that ends short of the flux walls may touch a conductor and
  takes a part of its current.

## Large models

The direct solve factors the matrix, and its memory grows faster than the mesh. `"solver": "hx-pcg"` on the physics
entry solves by [conjugate gradients](../galerkin/magnetostatics_3d.md#iterative-solve-hx-pcg) instead. One run each of a
solenoid in a 10 mm cube, on one thread:

| `mesh.element_size` | solver | whole run | peak memory |
|---|---|---|---|
| 0.45 mm | direct | 70 s | 2.2 GiB |
| 0.45 mm | `hx-pcg` | 36 s | 0.6 GiB |
| 0.30 mm | direct | ended by the system for lack of memory (over 13 GiB) | |
| 0.30 mm | `hx-pcg` | 127 s | 1.6 GiB |

- It is used only when the document asks for it. A size is never a reason to change the solver by itself.
- It takes linear documents without magnets and needs PyAMG (`pip install "galerkin[amg]"`). A `bh_model`, a
  `remanent_flux_density` or a missing PyAMG is refused before meshing.
- The summary's `solver` gives the path taken, the iterations and the last relative correction with the limit it is
  held to, which grows with the ratio of the permeabilities up to 1e-10, and an estimate of the relative error of the flux
  density (`estimated_error`). An iteration that is
  not accepted falls back to the direct solve, and the printed lines and the summary (`"path": "direct-fallback"`)
  say so.

**Before a direct solve** its peak memory is estimated from the edges of the mesh and the flatness of its bounding box,
and compared with the memory available: the machine's (on macOS its free and inactive pages), or what a container's limit leaves. More than 1.5 times that
is refused, naming `solver` where the document can use it, because the system would end the process without an error.
Between 0.6 and 1.5 times the solve runs, after a note on the standard error stream. An `hx-pcg` document whose direct
solve would be refused does not fall back; it is refused if its iteration is not accepted. Where the available
memory cannot be read nothing is refused or noted. The memory of an `hx-pcg` solve itself is not checked: it
is smaller, 1.6 GiB at 500,194 unknowns, but one that does not fit is ended by the system without a note.

The estimate, against 0.7 to 1.5 times the measured peak on documents it was not fitted to: registered, not met. A
first formula gave 2.17 times the peak on a flat slab. One with the flatness of the body gave 0.64 to 1.25 times on
eight documents, two of them below 0.7: the fill of the factor jumps between close sizes of one shape, which the
number of edges does not show. So a solve can run out of memory after a note, or rarely without one. The note's limit
of 0.6 was chosen after these results and has not been checked on new documents.
## Is a conductor's mesh fine enough for its skin depth?

A run of `em.eddy_current3d`, [`em.induction_heating3d`](em_induction_heating3d.md) or, at the highest frequency of its sine
drives, [`em.transient_eddy3d`](em_transient_eddy3d.md) warns with `W-SKIN-DEPTH` (at `mesh.element_size`; `--strict` ends with
3, and `physics.<name>.accept` acknowledges it) when

```text
q = mean of h^2 / delta^2 over the conducting tetrahedra, weighted by their loss > 0.65
```

with h² the mean square of a tetrahedron's edges and δ = √(2/(ωμσ)). Coarse elements deep in a conductor, where no current
flows, do not count. The loss was off by 0.045 q to 0.06 q on 180 rods up to q = 3, and by up to 0.25 of either sign beyond. The
message names the region with the largest part and a size for its elements.

| Judged on 160 new random rods, a wire between walls or a rod in a coil, 0.3 to 12 skin depths in radius | Threshold | Measured |
|---|---|---|
| loss or resistance off by more than 0.05 without the warning | none on rods whose facets cut at most 1 % of the area | 0 of 22; of all 71, 0 |
| anything within 0.02 with it | ≤ 5 % | **not met**: 3 of 24, two of them right by chance with 0.2 to 0.3 elements per skin depth |
| 90 of the 92 warned rods solved again at the size to try (2 took over 170 s) | no warning, loss off by ≤ 0.05 | **not met**: 1 still warns; the largest error is 0.047 |

Two rods had an inductance 0.051 and 0.053 low without the warning. On 40 sine-driven transients with 12 to 60 steps a period 1 of
15 errors above 0.05 was silent (0.061, 17 steps a period), and 1 of 16 solved again stayed 0.083 off with 13 steps: the time step is
not judged.

**Elements that are long against the conductor.** q does not see them: where the skin depth is about the size of the body or larger, the
loss of a sphere was up to 0.40 low and that of a block up to 0.24 high in silence. So `em.eddy_current3d` and
`em.induction_heating3d` also estimate the error of the loss from the field they have found, and warn with the same code above 0.05:

```text
( |Re j omega int nu e_B . e_B dV| + |int sigma e_E . e_E dV| ) / Re(I^T Z I)
```

I^T Z I is a quadratic functional of the field, so its error is that functional of the field's error e, taken as the difference between the field
of a tetrahedron and its averages at the nodes over the same material. The volume that the facets
of a curved body cut off is not in it, as a ball can turn with its field without any error of the field: `W-CURVED-VOLUME` reports that, above 1.2 % for a
sphere and 1 % for a cylinder. The size to try is never below a quarter of the present one; where it would need more tetrahedra than a mesh may have, the message says
so and points to [`em.eddy_current_axisymmetric`](em_axisymmetric.md) or to a part cut at the planes of symmetry, as this kind has no second-order elements.

| Judged on 139 new documents with both warnings: plates and tubes against closed forms, square bars, spheres in a coil and blocks under a coil against fine solves | Threshold | Measured |
|---|---|---|
| loss off by more than 0.05 without a warning | none | 0 of 57 (8 spheres by `W-CURVED-VOLUME` alone) |
| within 0.02 with one | ≤ 10 % | 1 of 44 |
| 87 warned documents solved again at the smaller size told, at most twice: off by more than 0.05 without a warning | none | **not met**: 1 of 69, a block 0.067 and 0.159 off against the finest solve and its extrapolation |
| warned documents that do not end within two | ≤ 15 % | **not met**: 18 of 87, 13 of them spheres, most of them iron |

The limit 0.05 was chosen on 168 documents of an independent review, where q alone was silent for 51 of 83 wrong ones, 33 of them spheres and 18
blocks. An iron sphere can need 20,000 to 30,000 tetrahedra and more, and its fine solves still differ by 0.1: compare two meshes there. Tubes that carry
a current themselves were not judged.

[`em.transient_eddy3d`](em_transient_eddy3d.md) is judged by q alone: **no warning there does not mean that the mesh is fine enough.** The warning speaks of
loss and resistance: of 14 square bars whose inductance was off by more than 0.05, 6 were silent. A `bh_model` counts with relative permeability 1, and drives other than sines are not judged.

## B-H curves

```json
"bh_model": {"type": "frohlich", "initial_relative_permeability": 1000, "saturation_flux_density": "1.5 T"}
"bh_model": {"type": "table", "magnetic_flux_density": {"unit": "T", "values": [0, 0.2, ...]},
             "magnetic_field": {"unit": "A/m", "values": [0, 87.3, ...]}}
```

- `frohlich`: galerkin's `FrohlichBH`, B = μ0 H + H / (a + b H) with a = 1/(μ0 (μi − 1)) and b = 1/B_s: initial slope
  μ0 μi, the iron's polarisation saturating at B_s, the slope tending to μ0.
- `table`: galerkin's `BHCurve`, H(B) the shape-preserving PCHIP interpolant of the table, which starts at (0, 0), has
  at least 3 strictly increasing points and a last segment no flatter than μ0; beyond the last point the slope is μ0.

A region with a **constant** `relative_permeability` of 100 or more that is above 2 T in 1 % or more of its volume gets `W-SATURATION` in `em.magnetostatics3d`: give it a
`bh_model` ([what the limit rests on](em_magnetostatics2d.md#iron-past-saturation)). Several coils or conductors, or a permanent magnet, rule a `bh_model` out: take the constant that the
material's own curve has at the field strength H of that region, B(H)/(μ0 H), and run again until H stays. Read it at H, not at the flux density, where the runs jump between two answers. On 20 random
planar and axisymmetric cores a closed one settled in one step, bars and gapped cores sometimes not in 12; the flux linkage then was 0.98 to 1.28 times that of the curve (post hoc). `em.eddy_current3d` does not check this.

A nonlinear document is solved by galerkin's Newton iteration (an Armijo line search on the energy) for one
excitation, so it takes exactly one port. Its result has no inductance matrix: the summary gives the energy, the
coenergy, the flux linkage of the port and the Newton record (`newton`: iterations, relative residual and correction).
`magnetic_field()` evaluates each curve's H(|B|) in the direction of B; `relative_permeability` in the saved fields is
then the secant |B| / (μ0 |H|). A Newton iteration that stops (it does not reach its tolerance within the engine's
50 iterates, its line search finds no decrease, or its residual is not finite) is refused with `E-SOLVE-STOPPED` at
`physics.<entry>`, in the engine's words (the iterate it stopped at), with one next step: a smaller coil or conductor
current first, raised over several runs. No result is returned. The engine's other refusals stay `E-CONTRACT`.

## Results

`em.magnetostatics3d-result-v1` and `em.eddy_current3d-result-v1`, layout `magnetic3d-p1-tet-regions-v1`, saved as
`summary.json`, `fields.npz`, `model.json` and `log.txt` (as `joule.steady3d` saves its result). Fields are at the
tetrahedra (constant on each).

| Array | Type | Shape | Unit | |
|---|---|---|---|---|
| `node_coordinates`, `tetrahedra`, `tetrahedron_regions` | both | (N, 3), (T, 4), (T,) | m | the mesh |
| `relative_permeability` | both | (T,) | 1 | the secant one in B-H media, μrec in magnets |
| `current_density` | magnetostatics | (T, 3) | A/m² | the source: the port currents' density |
| `magnetic_flux_density`, `magnetic_field` | magnetostatics | (T, 3) | T, A/m | |
| `electrical_conductivity` | eddy | (T,) | S/m | |
| `current_density` | eddy | (T, 3) complex | A/m² | σE at the port currents, exp(−iωt) (stranded coil current not included) |
| `magnetic_flux_density` | eddy | (T, 3) complex | T | exp(−iωt) |
| `joule_power_density` | eddy | (T,) | W/m³ | the time-averaged loss ½σ\|E\|², galerkin's `induction_loss_density_3d` |

The magnetostatic summary adds the magnetic energy (and coenergy), every port's flux linkage, and for a linear
document with ports the inductance matrix in its linkage form b_i · a_j / (I_i I_j) and its energy form. The
eddy-current summary adds the frequency, the impedance matrix (re and im, exp(−iωt): R − iωL), the resistance and
inductance matrices R = Re Z and L from the solve's Z = R + jωL, the induced power in all and per region, and per port
its R and L.

## Validation

Criteria were registered before the implementation (2026-12-20). Tests: `tests/simcase/test_em_magnetic3d.py`; the
references are written in the test with NumPy and SciPy only, and EC1's loss uses the closed form of
`tests/simcase/induction3d_reference.py`. The geometry is the example's: nested z-aligned cylinders of height h =
0.5 mm (rod a = 1 mm, gap to b = 1.5 mm, winding to c = 2 mm, shell to R = 3 mm), the solenoid over the whole height
(n = 2000 turns/m, I = 10 A unless noted), so the field is the infinite solenoid's; three meshes, `element_size` 0.5,
0.354 and 0.25 mm (L0, L1, L2). τ(r) is the winding ramp and ∫τ² stands for 2π∫_b^c τ² r dr.

| | Check | Criterion | L0, L1, L2 (order) |
|---|---|---|---|
| MS1 | air core: L against μ0 n² h [πb² + ∫τ²] | ≤ 1e-2 at L2, decreasing, order ≥ 1.0 | 3.52e-2, 1.54e-2, 8.76e-3 (2.01) |
| MS1 | B_z for r < b against μ0 n I, volume relative L2 | ≤ 2e-2 at L2 | 7.5e-4 |
| MS2 | iron rod μr = 100: L against μ0 n² h [μr πa² + π(b² − a²) + ∫τ²] | ≤ 1e-2 at L2, decreasing | 2.02e-2, 9.06e-3, 5.08e-3 |
| MS2 | B_z in the rod against μ0 μr n I | ≤ 2e-2 at L2 | 4.8e-3 |
| MS3 | Frohlich rod (μi 1000, B_s 1.5 T) at H0 = 2e4 A/m: B_z against B(H0) = 1.4406 T | ≤ 2e-2 at L2, decreasing | 8.97e-3, 6.88e-3, 3.96e-3 |
| MS3 | energy against ∫_0^B(H0) H dB · πa²h (quadrature) + the air parts | ≤ 2e-2 at L2 | 2.36e-2, 1.07e-2, 5.85e-3 |
| MS3b | H0 = 0.01 A/m against the linear rod μr = μi | ≤ 1e-4 | 8.4e-6 (energy 1.1e-5 below the linear one) |
| MS3c | 12-point table of the same law (B = 0, 0.2 … 2.0, 2.4 T): B_z against PCHIP(B) = H0, B = 1.4353 T | ≤ 2e-2 at L2, decreasing | 8.88e-3, 6.88e-3, 3.92e-3 |
| MS3d | H0 = 2e5 A/m: B_z against B(H0) = 1.7424 T | ≤ 2e-2 at L2 | 3.0e-3 |
| MS3d | flux linkage against n h [B(H0) πa² + μ0 n I (π(b² − a²) + ∫τ²)] | ≤ 2e-2 at L2 | 6.1e-3 |
| MS6 | magnet rod (B_r 1.2 T along z, μrec 1.05), no port: B_z against B_r | ≤ 2e-2 at L2 | 2.7e-3 |
| MS6 | the same in the solenoid at 10 A: against B_r + μ0 μrec n I | ≤ 2e-2 at L2 | 2.7e-3 |
| MS4 | coaxial line at DC (rod terminals, walls z0, z1, shell): L against μ0 h/(2π) [ln(R/a) + 1/4] | ≤ 1e-2 at L2, decreasing, order ≥ 1.0 | 7.21e-3, 3.68e-3, 2.20e-3 (1.71) |
| MS5 | energy against ½ Σ L_ij I_i I_j; linkage against energy form of L (MS1, MS2, MS4 at L2) | ≤ 1e-10 | ≤ 5.4e-13 |

Newton (MS3 to MS3d, L2): 7, 2, 7 and 5 iterates, final relative residuals 1.1e-16, 1.6e-16, 1.5e-16 and 1.5e-16.
MS3 at L0 converges (8 iterates) only with galerkin's round-off rule of the line search, added after this case
stalled there ([3D magnetostatics](../galerkin/magnetostatics_3d.md)); before it, the engine refused that mesh.

| | Check | Criterion | δ/a = 1: L0, L1, L2 | δ/a = 0.5: L0, L1, L2 |
|---|---|---|---|---|
| EC1 | rod in the solenoid (σ 5.8e7 S/m; rod element δ/2, δ/2.83, δ/4): total loss against the Lommel closed form | ≤ 1e-2 at L2, decreasing | 2.66e-2, 1.11e-2, 6.08e-3 | 1.57e-2, 1.01e-2, 5.42e-3 |
| EC1 | coil R against Re of Z = jωμ0 n² h [π(b² − a²) + ∫τ² + πa² 2J1(ka)/(ka J0(ka))] | ≤ 2e-2 at L2, decreasing | 2.66e-2, 1.11e-2, 6.08e-3 | 1.57e-2, 1.01e-2, 5.42e-3 |
| EC1 | coil L against Im Z / ω | ≤ 1e-2 at L2, decreasing | 3.38e-2, 1.45e-2, 8.30e-3 | 4.05e-2, 1.55e-2, 9.95e-3 |

| | Check | Criterion | Measured |
|---|---|---|---|
| EC2 | the induction example as an `em.eddy_current3d` document against `em.induction_heating3d` | loss density and induced power bit-identical | identical |
| EC3 | coaxial line at a/δ = 2 (σ in the rod): R and L against Z/h = k J0(ka)/(2πaσ J1(ka)) + jωμ0/(2π) ln(R/a) | ≤ 2e-2 at L2, decreasing | R 1.67e-2, 1.08e-2, 6.06e-3; L 8.23e-3, 4.24e-3, 2.69e-3 |
| I1 | each example against the galerkin calls made by the test with its own winding field, curve, walls and terminals; also on the read-back mesh | SHA-256 of B, A (or E) and the energies (or impedance) equal | equal |
| I2 | the same documents in m | ≤ 1e-10 | met |
| I3 | the induction tests after the solenoid helpers moved to `simcase.coils3d` | unchanged | the induction example SHA-equal; its tests pass |
| — | refusals by name and value, each with one error diagnostic | code and path | met |
| — | `simcase explain` lists the coil, conductor and B-H values with SI values; `simcase fix` writes `"10A"` and `"1.5T"` as `"10 A"` and `"1.5 T"` and the fixed document runs bit-identical | | met |

The same tests pass with the Haswell and SkylakeX OpenBLAS kernels (one thread).

## Limitations

- Linear permanent magnets only; magnets are not combined with B-H curves (the engine refuses it). No nonlinear eddy
  currents, no hysteresis.
- A nonlinear document takes one port and has no inductance matrix (an incremental or secant inductance is not
  computed).
- Stranded solenoids about z-parallel axes and solid conductors between flux-wall terminals only; every port is driven
  at a real current amplitude, in phase. No voltage drive, no applied wall fields, no magnetic force or torque.
- Lowest-order Nédélec tetrahedra only; the field converges at first order per element, the energy and the port
  values faster. Curved faces are sampled, so the measured orders include the facet error of the cylinders.
- **No stored values of an independent tool for this layer.** The engine pages record their own comparisons; this
  page checks the document layer against closed forms and against direct engine calls.
