# Failure of composite laminates

**English** | [한국어](../../locales/ko/pages/packages/galerkin/laminate_failure.md)

`galerkin.laminate_failure` takes the section forces of a laminate, from
[laminated plates](laminated_plate.md), [laminated shells](shell.md#laminated-shells) or your own
numbers, and answers three questions: what stress each ply carries, how far each ply is from
failure, and in what order the plies fail as the load grows. The ply strengths are always your
input; OpenPhysics ships no strength values.

```python
import numpy as np
from galerkin.laminate_failure import PlyStrength, laminate_ply_stresses, ply_failure, progressive_failure
from galerkin.laminated_plate import OrthotropicPly

ply = dict(thickness=0.125e-3, youngs_modulus=(181e9, 10.3e9), poisson_ratio=0.28,
           shear_modulus=(7.17e9, 7.17e9, 3e9), linear_expansion_coefficient=(2e-8, 2.25e-5))
layers = [OrthotropicPly(**ply, rotation=np.deg2rad(a)) for a in (0, 90, 90, 0)]
strength = PlyStrength(longitudinal_tensile_strength=1500e6, longitudinal_compressive_strength=1500e6,
                       transverse_tensile_strength=40e6, transverse_compressive_strength=246e6,
                       in_plane_shear_strength=68e6)
load = dict(membrane_force_per_width=[5e4, 0.0, 0.0], temperature_change=-100.0)

stresses = laminate_ply_stresses(layers, **load)            # stresses.stress: (plies, 3 heights, 3) Pa
failure = ply_failure(stresses, strength, criterion="tsai_wu")
failure.mechanical_reserve_factor.min()                     # the forces times this reach the criterion
path = progressive_failure(layers, strength, criterion="maximum_stress", matrix_stiffness_retention=0.3,
                           fiber_stiffness_retention=1e-6, **load)
path.first_ply_load_factor, path.ultimate_load_factor
```

For a solver result, `recover_ply_stresses(result, layers)` replaces `laminate_ply_stresses`: one
section per triangle, at its centroid. A shell also needs its `material_axis`.

## Ply stresses

The forces N and moments M per width fix the strain ε⁰ and curvature κ of the middle surface
through the section's A, B and D ([Section](laminated_plate.md#section)). At height z the stress is
Q̄ (ε⁰ − z κ − α ΔT(z)), turned into the ply's axes: `[s11, s22, s12]`, 1 along the fibres. It is given
at the bottom, middle and top of every ply. `mechanical_stress` (from N and M) and
`thermal_stress` (from the temperature at N = M = 0) are kept apart; `stress` is their sum.

`temperature_change` is measured from the stress-free temperature, usually the cure
temperature, so it is **negative** after cooling. Every ply then needs its `linear_expansion_coefficient`;
give 0 for one that does not expand.

`recover_ply_stresses` needs the plies, the temperatures and a shell's axis again. It checks them:
if they do not reproduce the result's forces from its strain and curvature to 1e-8, it refuses.
A temperature that was a callable in the solver is given as its values at the centroids.

## Criteria

Strengths are positive numbers: X along the fibres, Y across them, S in plane shear, each of X
and Y in tension (t) and compression (c).

| `criterion` | Limit reached when | Extra strength input |
|---|---|---|
| `"maximum_stress"` | any of s11/X, s22/Y, \|s12\|/S is 1 | — |
| `"tsai_hill"` | (s11/X)² − s11 s22/X² + (s22/Y)² + (s12/S)² = 1, X and Y by the signs of s11 and s22 | — |
| `"tsai_wu"` | F₁ s11 + F₂ s22 + F₁₁ s11² + F₂₂ s22² + s12²/S² + 2 F₁₂ s11 s22 = 1, F₁₂ = `tsai_wu_interaction` √(F₁₁ F₂₂) | `tsai_wu_interaction` (default −0.5) |
| `"hashin"` | fibre tension (s11/Xt)² + (s12/S)²; fibre compression (s11/Xc)²; matrix tension (s22/Yt)² + (s12/S)²; matrix compression (s22/2S_T)² + [(Yc/2S_T)² − 1] s22/Yc + (s12/S)² | `transverse_shear_strength` S_T |
| `"puck"` | Puck's inter-fibre fracture in plane stress, modes A, B and C, with maximum stress along the fibres | `shear_inclination_tension`, `shear_inclination_compression` |

A criterion refuses when its extra input is missing; it assumes nothing. A strength below 1e-4 of the ply's
modulus raises a warning, because it was probably typed in MPa instead of Pa; so does one above the modulus.

- `failure_index` is the criterion's value at the given loads. It is **not** a margin: it grows with
  the load for maximum stress and Puck, with its square for Tsai–Hill, and in a mixed way for
  Tsai–Wu and Hashin's matrix compression, whose value can even be slightly negative.
- `mechanical_reserve_factor` is the margin. The forces and moments times this factor reach the
  criterion, **with the thermal stresses held fixed**. It is `inf` when no multiple does and 0 when the
  thermal stresses alone have failed. `scaled_load` repeats this in the result.
- `mode` names what fails. Tsai–Hill and Tsai–Wu do not name a mode themselves: theirs is a label,
  the largest of |s11|/X, |s22|/Y and |s12|/S. Where Hashin's fibre tension is reached mainly by its shear term, the
  mode is a matrix mode, as in the discount path below.
- `fracture_angle` is Puck's mode C angle; `notes` lists what the criterion leaves out.

Three things need care:

- **Puck without fibre-stress weakening.** High stress along the fibres weakens the matrix between
  them. This is left out, so the inter-fibre reserve is **unconservative** where |s11| is close to X.
- **Restrained thermal expansion.** Where supports hold a heated or cooled plate, its forces N and M contain the
  reactions to the temperature. `recover_ply_stresses` sees only their sum, so the reserve factor multiplies those
  reactions too. That can be **unsafe**: for the clamped [0/90]s plate of Validation (32 × 32) under 0.1 MPa and +60 K it
  gives 5.12, while the pressure can grow by 4.69 only. The next section gives the right factor.
- **Hashin's fibre tension** holds the whole shear term as soon as s11 is tensile. |s12| is then capped at
  S even beside transverse compression, and the index jumps at s11 = 0. The reserve factor stops at
  that jump.

### Reserve factor with restrained thermal expansion

Solve the loads and the temperature apart, and hold the stresses of the second:

```python
from galerkin.laminate_failure import PlyStresses, recover_ply_stresses

by_loads = recover_ply_stresses(solve_laminated_plate(mesh, layers=layers, gauge_pressure=1e5, **supports), layers)
by_heat = recover_ply_stresses(solve_laminated_plate(mesh, layers=layers, temperature_change=60.0, **supports), layers,
                               temperature_change=60.0)
stresses = PlyStresses(by_loads.stress + by_heat.stress, by_loads.stress, by_heat.stress, by_loads.position, layers)
ply_failure(stresses, strength, criterion="maximum_stress").mechanical_reserve_factor
```

The first step of `solve_progressive_shell` gives the same factor. Without supports that restrain expansion, one
solve is enough.

## Ply discount

`progressive_failure` raises the forces and moments in proportion, with the temperature fixed.

1. Find the lowest load at which a ply reaches the criterion. Plies whose loads agree within 1e-9 fail
   together, so a symmetric laminate stays symmetric.
2. Reduce their stiffness. A matrix failure multiplies E₂, ν₁₂ and the shear moduli by
   `matrix_stiffness_retention`; a fibre failure multiplies all moduli by `fiber_stiffness_retention` and ends
   the ply. With `discount="ply"` any failure ends the ply.
3. Solve again, thermal stresses included. A ply that would have failed at a lower load fails at the
   present one, in a step of its own.

A ply with a failed matrix is still checked for its fibres; with Tsai–Hill and Tsai–Wu by |s11| = X alone, because
their one formula cannot tell the fibres from the matrix. With Hashin's criterion two rules decide which
family fails, because its fibre tension also holds the shear stress. Where the shear term is larger than the
fibre term, the matrix fails, not the fibres. Once the matrix has failed, the fibres break at |s11| = X.
Without these rules a ply in pure shear would lose its fibres, or not, by the rounding of a zero s11.

Both retentions are required, because no
value fits every material; the refusal lists common choices with their sources. `steps` holds each
load factor and what failed. `end` says why the path stopped:

- `"all_plies"`: every ply has ended.
- `"collapse"`: the unfailed stiffness alone can no longer carry the load. The section is formed with
  every failed part at 1e-6 of its stiffness, whatever the retention, and is more than 1000 times
  softer than the intact one under this load.
- `"no_failure"`: nothing left can fail.

Reading the load factors:

- After `"collapse"`, `"no_failure"` or `"step_limit"`, `ultimate_load_factor` is the last load factor of a path that
  stopped. It is **not** a last-ply-failure load: some plies have not failed. Only `"all_plies"` gives one.
- The collapse test does not use your retentions. Its 1e-6 and 1000 are fixed, so a path can stop although
  `matrix_stiffness_retention` still leaves the section stiff.
- `first_ply_load_factor` = 0 means that the temperature alone, such as cooling from cure, fails a ply before
  any load is applied. It does not mean that the laminate has no strength: later steps show what the rest of the laminate carries.

## A whole shell

`solve_progressive_shell` applies the same rules to every triangle and ply of a laminated shell or
flat plate, and solves the shell again after each step, so load moves from failed regions to intact ones.

```python
from galerkin.laminate_failure import solve_progressive_shell
from galerkin.mesh import rectangle_mesh
from galerkin.shell import planar_shell_mesh

sheet = planar_shell_mesh(rectangle_mesh(0.1, 0.1, 6, 6))
sides = ("left", "right", "bottom", "top")
result = solve_progressive_shell(sheet, layers=layers, strengths=strength, criterion="maximum_stress",
                                 material_axis=(1.0, 0.0, 0.0), gauge_pressure=1e3,
                                 held={side: "clamped" for side in sides}, matrix_stiffness_retention=0.3,
                                 fiber_stiffness_retention=1e-3, load_factor_window=0.02)
result.first_ply_load_factor, result.ultimate_load_factor, result.end
result.matrix_failed, result.fiber_failed        # (triangles, plies)
```

- Pressure, traction, forces and prescribed values take the load factor; temperatures do not. Give either
  loads or prescribed values that are nonzero on their boundary, not both.
- `load_factor_window` lets plies within that fraction above the present load fail in the same step. It saves
  solves and puts a failure at most that much early. At 0, only ties fail together.
- The path ends in `"collapse"` when the unfailed stiffness alone is more than 1000 times softer than the
  intact shell. `"step_limit"` means that `step_limit` came first and the ultimate load was **not** reached.

**The ultimate load depends on the mesh.** Ply discount has no length scale, so nothing guarantees that the
load settles where failure gathers in a narrow band. For the clamped plate in Validation it falls at every
refinement, by 34 %, 21 % and 9 %, and a coarse mesh overestimates it by a factor of two. Refine until it
settles; if it does not, use it only to compare designs on the same mesh.

### The shear stiffness of damaged layers

Without a `shear_correction_factor` an intact stack has the shear stiffness of its [equilibrium](laminated_plate.md#shear-stiffness-from-the-equilibrium-of-the-plies), which also gives how the shear
strain is spread over the plies. When plies fail, `solve_progressive_shell` and [`solve_crack_band_shell`](laminate_crack_band.md) keep that spread and lower each ply's G: a ply takes from the plate the part of
the shear energy that it held. Cracked skins of a sandwich hardly matter, and a core that is lost takes nearly all. One material through the thickness keeps 5/6 of the sum of the plies' G t. A number k scales
that sum, as before.

**Why not the equilibrium of the damaged plies:** it carries the whole shear force through every ply in turn, so one ply that has lost its stiffness would leave the plate none, although its
neighbours still carry the shear past the cracks. With that rule the ultimate load of one ply-discount
path on 4 × 4 cells fell by 14.9 % when failures within 2 % of the load were taken together, where the test allows 2 % (on 6 × 6 cells it rose by 0.7 %). With the rule above it moves by 0.02 % at most.

**The limit:** how much shear a cracked ply passes on is not known to this model, and the rule can be wrong both ways. It is not compared with a test.

- **Too stiff, the unsafe side:** the shear strain gathers in a ply that softens, and the rule holds its spread, so a badly broken ply takes too little, inside or outside. In [0/90/90/0] carbon whose two inner plies have no shear stiffness left it still gives 21 % and 3 % of the intact
  stiffness in the two directions, where the equilibrium of what is left gives none.
  With the two outer plies gone instead it gives 79 % and 97 %, where the two inner plies as a plate of their own have 44 % and 74 %.
- **Too soft:** a ply with a few cracks passes on more shear than its lowered G says.

## What ply discount cannot predict

- **Thin constrained plies.** A 90° ply held between others cracks later than the same ply alone. For the
  [0/90]s glass laminate below, tests give 159 MPa and the calculation 79 MPa.
- **Gradual softening.** Cracks multiply over a range of load; here a ply drops at once.
  [Damage with fracture energies](laminate_crack_band.md) softens a ply gradually.
- **Delamination, free edges and splitting.** There is no interlaminar stress in this module.
- **Nonlinear shear.** It governs ±45 and ±55 laminates; do not trust their ultimate load or strain.
- **The path after the ultimate load**, and any dynamic effect.
- **A structure's ultimate load independent of the mesh**, as above. `progressive_failure` for one section has no
  mesh; it also has no neighbours to take the load.
  [Damage with fracture energies](laminate_crack_band.md) depends far less on the mesh.

## Validation

The criteria were fixed before results; "registered, not met" marks a criterion measured and
reported, not asserted. Tests: `tests/galerkin/test_laminate_failure*.py`. Graphite/epoxy is E1 = 181,
E2 = 10.3, G12 = 7.17 GPa, ν12 = 0.28, X = 1500, Yt = 40, Yc = 246, S = 68 MPa.

| Case | Reference | Result |
|---|---|---|
| Ply stresses of [0/30/−45] graphite/epoxy, 5 mm plies, Nx = Ny = 1000 N/m | 27 values printed for the example of A. K. Kaw, *Mechanics of Composite Materials* (2006), in B. Marvalová's notes (TU Liberec, ch. 4) | all within one unit of the fourth digit |
| 200 random laminates of 1 to 12 plies with coupling, forces, moments and temperatures | a separate calculation in 40 digits | within 1e-10 of the largest ply stress; the stresses return N and M to 1e-11 |
| Tsai–Wu load of the plies of [0/90/0] | Kaw's values, 1.339e7 and 7.277e6 N/m | within one unit of the fourth digit |
| First-ply loads of five laminates by maximum stress, Tsai–Hill and Tsai–Wu | J. R. Martinez and P. L. Bishay, *Composites Part C* 4 (2021) 100102, Table 5 | 15 loads within 0.51 units of the fourth digit; the printed ply is always among those that fail first |
| Last-ply load of [0/90/0], full discount | 15 MN/m, A. Choudhury et al., *IJAME* 24(3) (2019) 509 | 15.0000 MN/m |
| Two-step path of [0/90]s | hand calculation in exact fractions | within 1e-10 |
| Reserve factor times load, load scaled by 1e-6 to 1e6, all criteria | constant | within 1e-12 |
| Laminate and load turned together, 24 angles, general load and pure shear | unchanged | stresses and reserve factors within 1e-11; same path. For Hashin in pure shear this holds since the two rules above; before them the ultimate load varied by 8 % |
| A sheet in pure shear turned by 0°, 30° and 45°, `solve_progressive_shell` | unchanged | within 1e-9 for Hashin, Puck and maximum stress |
| Reserve factor beside a held thermal stress, 20 000 random states | the index is 1 there and nowhere below | within 1e-10 for four criteria; **registered, not met for Hashin: 7 of 14 173 states**, because the index passes 1 in the jump at s11 = 0 and never equals it |
| Puck's modes, 5000 random states | a search over the fracture plane's angle | within 1e-8; angle within 1e-3° |
| Hashin's 1973 envelope of E-glass/LY556 under s22 < 0 and shear | C. G. Dávila and P. P. Camanho, NASA/TM-2003-212663, Fig. 11, read from the vector drawing | within 0.50 MPa (bound 1.0) |
| Hashin's 1980 envelope, same figure | as above | **registered, not met: 2.86 MPa (bound 1.0)**, because the figure draws the matrix mode alone while the whole criterion at s11 = 0 caps the shear stress at S. Post hoc: the matrix mode alone is within 0.58 MPa |
| Seven World-Wide Failure Exercise tests on E-glass/LY556, s22 < 0 with shear (this tests the criteria, not the code) | as above, Puck's inclinations 0.30 and 0.25 | mean error of the load: Puck 8.7 %, Hashin 1980 14.2 %, Hashin 1973 and Tsai–Hill 18.2 %; Puck's largest is 24 %, on the safe side |
| First failure of [0/90]s E-glass/MY750 in tension | 80 MPa, J. Deng et al., *Compos. Struct.* 241 (2020) 112125, Table 5, without in-situ strengths | 79.1 MPa |
| Constant strain and curvature on a distorted mesh, plate, shell and tilted shell | the section calculation | within 1e-9 |
| Ply stresses at the centroids of a simply supported cross-ply plate under pressure, n = 16 to 32 | exact Navier field, `refsol.laminated_plate` | **registered, not met: order 1.10 and 2.2 % at n = 32 (bounds 1.7 and 1 %)**; the plate element's own moments converge at first order and the recovery adds 1e-16 |
| First-ply load of the same plate | as above | within 0.21 % at n = 32 (bound 1 %) |
| `solve_progressive_shell` on a uniform patch of [0/30/−45] under growing strain, distorted mesh, flat and tilted, with and without cooling | the section route with N and M recomputed at every step | every load factor within 1e-9; the same failures in every triangle |
| Clamped [0/90]s plate, 1 m wide, 20 mm thick, under pressure, n = 6, to its end | equilibrium at every step; no failure passed over, no ply failing twice | reactions balance the load to 1e-9; met |
| Its first step, with cooling | `solve_laminated_shell`, `recover_ply_stresses` and `ply_failure` | within 1e-11 |
| `load_factor_window` 0.02 against 0, n = 4 | ultimate load within 2 % | met |
| The same plate, n = 4, 8, 16, 32 (reported, no bound) | — | first-ply pressure 0.580, 0.431, 0.376, 0.347 MPa; ultimate 2.355, 1.562, 1.240, 1.125 MPa, still falling 9 % at the last refinement: convergence is not shown |

The properties and tests of the World-Wide Failure Exercise are quoted from the two papers above; its original
papers were not consulted. Eighteen deliberate errors in the code, such as a reversed curvature sign
or a dropped thermal strain, were each caught by the tests meant for them.

## Limits

- Stresses are at triangle centroids; the largest value at an edge or a corner needs a fine mesh there.
- `solve_progressive_shell` factorizes twice per step; the n = 32 plate took 350 s on one thread.
- Transverse shear stresses through the thickness are not recovered.
- One point of a ply that fails fails the whole ply, which is conservative in bending.
- Unidirectional plies; an isotropic ply is accepted, with the strengths you give it.
- NumPy numbers only.
