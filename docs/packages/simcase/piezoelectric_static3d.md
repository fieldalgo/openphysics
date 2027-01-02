# Static piezoelectricity of a supported 3D component (`piezoelectric.static3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/piezoelectric_static3d.md)

[Documentation home](../../README.md)

`piezoelectric.static3d` solves linear static piezoelectricity on one supported `3d` component of a version 1
geometry block, on linear or ten-node tetrahedra. It is the type of the kind `piezoelectric3d`. Geometry, mesh routes,
boundary names, supports (`"fixed"`, `"roller"`) and the mechanical loads are those of
[`mechanics.elasticity3d`](mechanics_elasticity3d.md). The solve is
[`galerkin.piezoelectric3d.solve_piezoelectric_3d`](../galerkin/piezoelectric3d.md). Studio does not open this
type.

The example [`examples/simcase/piezoelectric_bimorph.json`](../../../examples/simcase/piezoelectric_bimorph.json)
is a 20 × 4 × 1 mm series PZT-4 bimorph: two 0.5 mm layers poled in opposite directions (the upper layer's `e`
is negated), clamped at `x = 0`, with 0 V on the bottom face and 100 V on the top face.
It runs on 1 mm ten-node tetrahedra in 1 s and moves by 6.87 µm at most. Until 2027-01-02 it had 0.5 mm linear ones, which gave 4.54 µm.

## Keys

`materials.<m>` gives the full e-form constants **in the mesh axes**:

| Key | Form | Meaning |
|---|---|---|
| `elasticity_tensor` | tagged array of 36 values, a pressure unit | `c^E`, Voigt `(xx, yy, zz, yz, xz, xy)`, row-major, engineering shear |
| `piezoelectric_stress_coefficient` | tagged array of 18 values, C/m² | `e` (3 × 6), row-major |
| `relative_permittivity` | a number, or a tagged array of 9 values (no unit) | `eps^S / eps0` (3 × 3), row-major |

`c^E` and `eps^S` must be symmetric and positive definite. A crystal or a ceramic poled along another axis is
given by its rotated tensors. Only the piezoelectric types (this one,
[`piezoelectric.modes3d`](piezoelectric_modes3d.md) and [`piezoelectric.harmonic3d`](piezoelectric_harmonic3d.md))
read `relative_permittivity` as an array; other types refuse it (`E-VALUE-FORM`).

`physics.<n>`:

| Key | Meaning |
|---|---|
| `type` | `"piezoelectric.static3d"` |
| `supports` | `{boundary: "fixed" \| "roller"}`, required; the supports must hold the body against every rigid motion |
| `element_order` | 1 (linear tetrahedra, the default) or 2 (ten-node tetrahedra, which do not lock in bending; [element order](#element-order)) |
| `electric_potential` | `{boundary: voltage}`, at least one: an electrode at a prescribed potential |
| `floating_electrodes` | `[boundary, ...]`: open-circuit electrodes, one shared unknown potential each, zero total charge |
| `traction`, `gauge_pressure`, `body_force_density` | the mechanical loads of `mechanics.elasticity3d` |
| `surface_charge_density` | `{boundary: C/m²}` on boundaries that are not electrodes; a face may also carry a mechanical load, but only one charge |

An electrode is one boundary, named after it. Two electrodes may not share mesh nodes (adjacent boundaries).
Other exterior faces are traction free with zero normal `D`. Refused by name: `prescribed_displacement`,
`prescribed_electric_potential`, `frequency`, `mode_count`, the isotropic `youngs_modulus`,
`poisson_ratio` and `mass_density` on the entry, the heat keys and `plane`. `study` is `{"type": "single"}`
and `results.plots` is `false`.

## Element order

`element_order: 2` solves displacement and potential on every ten-node dof. A support and an electrode then hold every vertex and
edge node of their faces. `node_coordinates`, `displacement`, `electric_potential` and `reaction_force` are on every ten-node dof,
`tetrahedra` is (T, 10), `stress`, `electric_field` and `electric_flux_density` are the volume means of each tetrahedron, the layout
is `piezoelectric3d-p2-node-tet-regions-v1`, and the summary adds `element_order` and `mesh.quadratic_nodes`. The size bound is
76,000 displacement unknowns. Absent or `1`, a document runs as before, to the bit.

**Use it for anything that bends.** The bimorph of the example, tip deflection (µm):

| `element_size` | order 1 | order 2 |
|---|---|---|
| 1.5 mm | | 6.77 |
| 1 mm | | 6.81 |
| 0.7 mm | | 6.82 |
| 0.5 mm | 4.50 | 6.84 |

At order 2 the last three rows fall in line to about 6.87 µm at size 0, so 1 mm is about 1 % off and 0.5 mm 0.5 %.

## Results

Result format `piezoelectric.static3d-result-v1`, layout `piezoelectric3d-p1-node-tet-regions-v1`.
`fields.npz` holds `node_coordinates`, `tetrahedra`, `tetrahedron_regions`, `displacement` (N, 3) m,
`electric_potential` (N,) V, `stress` (T, 9) Pa, `electric_field` (T, 3) V/m, `electric_flux_density`
(T, 3) C/m², `reaction_force` (N, 3) N and the prescribed degrees of freedom. `summary.json` gives each
electrode's charge (`electrode_charge`, C) and potential (`electrode_potential`, V, the solved one for a
floating electrode), the largest displacement and its node, and each support's reaction. Python:
`simcase.solve_piezoelectric3d(document, mesh)` solves on an existing mesh (bit for bit `simcase.run`'s result),
`piezoelectric3d_supports` and `check_piezoelectric3d` check a document on a mesh without solving.

## Validation

Checks registered before implementation (2026-12-15), in `tests/simcase/test_piezoelectric3d.py`:

| Row | Check | Result |
|---|---|---|
| D1 | the example through `run` against the engine called directly with arguments the test builds (SHA-256 of displacement, potential, stress, flux density, charges), also on the mesh read-back | identical |
| D2 | the body in metres vs millimetres `<= 1e-10`; other unit spellings (`"0.1 kV"`, tensors in MPa) bit for bit; voltage and traction × 2 double the fields `<= 1e-12` | met |
| D3 | refusals with their code and path before any solve: keys by name, tensors with the wrong number of values, non-symmetric or indefinite tensors, a missing tensor, a permittivity array for another type, no supports, no voltage electrode, an unknown boundary, a boundary both at a voltage and floating, surface charge on an electrode, plots, a rigid motion | met |
| D4 | a laterally rolled 1 × 1 × 0.5 mm plate through the document path against `refsol.thickness_mode` (exact in P1) | `<= 1e-10`, met |
| D5 | saved arrays and summary units | met |
| E2 (2026-12-24) | order 2: the document against the engine called directly `<= 1e-10`; the thickness mode of D4 `<= 1e-10`; the reactions of the only support sum to zero `<= 1e-8` of their size; a mesh above the bound refused before the solve; the 0.5 mm bimorph, the finest within the bound, within 1 % of the value extrapolated from four meshes | met |
| E2d | a bimorph as wide as it is thick, 20 thicknesses long, within 3 % of the beam formula below | **registered, not met**: 0.90; 0.996 where the formula's even field holds |

**Report only** (not a judgement): the example's tip deflection against the 1D series-bimorph beam formula
`|delta| = (3/2) |d31| V L² / t²` (Smits, Dalke and Cooney, *Sensors and Actuators A* 28 (1991) 41–61), with
`d31 = (e s^E)_31`: 7.43 µm. Linear tetrahedra give 4.50 µm at `element_size` 0.5 mm (ratio 0.61) and 5.92 µm at 0.25 mm (0.80), being too stiff in
bending; ten-node ones 6.84 µm (0.92). The rest is not the mesh: the formula takes the field as even through each layer, while the
bending strain makes it vary there and stiffens the layer. With the permittivity raised 1000 times, which keeps the field even, a bar as
wide as it is thick gives 0.996 of the formula at order 2, and 0.90 with the real one (E2d above). By hand, with the flux density even
through each layer instead of the field, the curvature is 1/(1 + k²/(4(1 − k²))) of the formula. In a wide plate k is the planar coupling factor,
`k_p² = 2 d31² / ((s11 + s12) ε33^T)`, 0.33 here, which gives 0.89; in a very narrow bar it is `k_31² = d31² / (s11 ε33^T)`, 0.11, which gives 0.97.
A bar as wide as it is thick is already near the plate, because the two layers hold each other sideways.

## Limits

- Static and linear only. Resonance and antiresonance are
  [`piezoelectric.modes3d`](piezoelectric_modes3d.md); the harmonic response, with or without losses, is
  [`piezoelectric.harmonic3d`](piezoelectric_harmonic3d.md).
- **Linear tetrahedra are too stiff in bending**: use [`element_order: 2`](#element-order). In 100 random strips against the engine's
  second-order element, voltage-driven bimorphs with 2, 4, 6 and 8 elements through the thickness bent 0.56 to 0.62, 0.82, 0.90 to 0.91 and
  0.94 to 0.95 of the true amount, layers bonded to metal 0.45 to 0.66, 0.76 to 0.86, 0.86 to 0.93 and 0.93 to 0.95. The run reports `W-P1-LOCKING` at
  `mesh.element_size` below 0.96 of [the estimate](../galerkin/stress_recovery.md), taken on c^E times the strain because a voltage leaves
  little stress, or below 0.86 [without the even strain of each layer](../galerkin/stress_recovery.md#an-even-strain-that-hides-the-rest),
  which finds a layer on a soft plate, a patch, and a strip that should only stretch but **turns sideways**. The second counts only where more than
  0.05 % of the energy is in question. Against ten-node tetrahedra on the same mesh, 299 of 303 new strips, patches and blocks with a node more
  than 10 % of the largest displacement off were reported. Of 109 right within 2 %, 17 were as well, sandwiches that only stretch: solve those
  once with `element_order: 2`. The limits were chosen on other samples of the same kinds.
- The coupled system is factored, so the mesh is bounded at 100,000 displacement unknowns
  (`E-MESH-COUNT`).
- An electrode is one boundary; an electrode inside the body (between layers) is not available.

[Published problems as documents](published_problems.md) compares this page's documents with published values.
