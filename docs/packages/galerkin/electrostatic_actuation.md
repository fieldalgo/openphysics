# Electrostatic actuation and pull-in (2D)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/electrostatic_actuation.md)

New here? Start with the guided example: [First electrostatic actuator: a beam that snaps down](electrostatic_actuation_tutorial.md).

[Documentation home](../../README.md)

`galerkin.electrostatic_actuation` couples an elastic electrode with the electric field in the gap below it, per metre
of depth. It gives the deflection at a voltage, the voltage–displacement curve, and the pull-in voltage above which
the electrode has no equilibrium and snaps to the ground.

```python
import numpy as np
from galerkin.electrostatic_actuation import electrostatic_actuation_path_2d, solve_electrostatic_actuation_2d
from galerkin.mesh import Mesh, rectangle_mesh

length, beam, gap = 100e-6, 2e-6, 1e-6                        # a beam 2 um thick, held at both ends, 1 um above ground
grid = rectangle_mesh(length, gap + beam, 24, 6)              # 2 elements across the gap, 4 through the beam
solid = grid.nodes[grid.triangles].mean(axis=1)[:, 1] > gap
ends = np.concatenate([grid.boundary_edges["left"], grid.boundary_edges["right"]])
clamps, ground = ends[grid.nodes[ends].mean(axis=1)[:, 1] > gap], grid.boundary_edges["bottom"]
mesh = Mesh(grid.nodes, grid.triangles, {"clamps": np.unique(clamps), "ground": np.unique(ground)},
            {"clamps": clamps, "ground": ground}, solid.astype(int), ["gap", "solid"])

model = dict(youngs_modulus=169e9, poisson_ratio=0.06, ground=mesh.boundary["ground"],
             prescribed_displacement={"clamps": (0, 0)})
curve = electrostatic_actuation_path_2d(mesh, **model)
curve.pull_in_electric_potential                      # the voltage maximum, V, or None: 135.7 here (about 2 s)
curve.stability_limit_electric_potential              # where stability is first lost: the usable limit
curve.travel, curve.electric_potential, curve.stable  # the curve, also past pull-in
state = solve_electrostatic_actuation_2d(mesh, electric_potential=[5.0, 10.0], **model)
state.displacement                                    # (2, N + E, 2) m
```

## Method

- **Solid:** plane-strain St. Venant–Kirchhoff on P2 triangles in the reference configuration. The solid is a conductor
  at the voltage V.
- **Gap:** P2 potential on the deformed gap, pulled back to the reference mesh: W* = ½∫ε J|F^(−T)∇φ|². A Laplace
  extension moves the interior of the gap with the surface (element stiffness 1/area).
- **Coupling:** both follow from one potential, U − W*, with the extension held by a multiplier. Newton's method uses the
  exact tangent. The force on the solid is the exact derivative of the discrete co-energy, not the sum of
  [one layer of nodal forces](electrostatic_force.md#corners-and-the-one-layer-sum).
- **Curve:** pseudo-arc-length steps from V = 0. Pull-in is the first maximum of V, located by root finding on the
  slope along the arc. A requested voltage is found on the curve before that maximum, never by a jump.
- **Stability:** a state is stable when two things hold, and the usable limit is where the first of them fails:
  - no surface motion that the mesh resolves (wavelengths of at least twice the longest edge
    of the elements there: those at the surface on both of its sides and their neighbours) has a negative
    eigenvalue of the solid's tangent stiffness, with field and gap condensed (`resolved_unstable_modes`). They are
    counted, not searched for: the solid's interior by a symmetric factorization, its surface by all eigenvalues of
    the dense condensed stiffness. A motion of the whole body with kinks at corners, such as a plate tilting on its post, counts when at
    least 90 % of its squared surface motion is of such wavelengths;
  - no shorter wave has lost its stiffness at any point of the surface (`short_wave_stiffness`). Such a wave sees only the
    local strain and field, a half-space without a length, so this needs no mesh size.

  `stability_limit_reason` names the first to fail, or `pull_in`. The state is located to 1e-6 of the gap. All motions of
  the mesh, single elements included, are still counted (`unstable_modes`, `mesh_stability_limit_electric_potential`): that
  limit is a mesh diagnostic, see [the ripple limit](#the-ripple-limit).
- **Force:** `reaction_force_per_depth` is the force of the supports on the solid, so the total electric force is minus it.
  It comes from the equilibrium of the discrete equations, not from a sum of nodal forces at the surface. For the
  column it equals ½εV²w/(g − d)² to 1e-9.

**What is refused.** No unconverged or unstable state is returned as an answer:

| Error | When |
|---|---|
| `PullInError` | the requested voltage is above pull-in, or above the lower voltage where stability is lost; `path` holds the curve |
| `ActuationConvergenceError` | the curve cannot be continued (an element folds, Newton's method fails at the smallest step, or no end is reached in 2000 states); `path` holds the converged part |
| `ValueError` | invalid input: a part of the solid free to move rigidly (also one that meets the rest only at a point), a ground that touches the solid, … |

## Inputs

| Argument | Meaning |
|---|---|
| `mesh` | a `Mesh` with exactly two regions, `solid_region` ("solid") and `gap_region` ("gap") |
| `youngs_modulus`, `poisson_ratio` | constants, E > 0, ν in (−1, 0.5) |
| `relative_permittivity` | of the gap, a constant (1) |
| `ground` | node ids of the grounded electrode on the exterior boundary of the gap |
| `prescribed_displacement` | `{tag of the solid: (0 or None, 0 or None)}`: 0 holds a component, None frees it |
| `sliding_boundary` | tags of straight gap walls along which the gap's mesh slides, as on the side of a unit cell |
| `mesh_stiffness`, `arc_step` | the gap extension, "area" or "uniform"; the largest arc step in units of the gap (0.05) |
| `electric_potential` | (solve) a voltage or an increasing sequence |
| `maximum_travel`, `electric_potential` | (path) where the curve ends: surface displacement over gap (0.6; a maximum found just past it is kept as the last state), a voltage (None) |

Elastic stresses are singular at a clamped edge. Refine the mesh into those corners: on the beams below, a uniform mesh
with two elements through the thickness leaves 0.1 to 0.6 % in the pull-in voltage.

## Validation

The criteria were registered before the code. Measured on Linux, Python 3.12, NumPy 2.5.4, SciPy 1.18.1.

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| B1, elastic column over a gap, scalar equation, g/H = 0.01, 0.1, 1, to 0.8 of the gap | V, charge and pull-in voltage ≤ 1e-9; pull-in displacement ≤ 1e-6 | ≤ 2.6e-13; ≤ 9.1e-8. Pull-in at 0.3344, 0.3443, 0.4241 of the gap (1/3 as g/H → 0) | met |
| B2, clamped–clamped beam, g/h = 1/3, h/L = 1/20, 1/40, 1/80, against the beam equation with stretching | order ≥ 1.7 in h/L; ≤ 0.3 % at 1/80 | ν = 0: −1.28, −0.30, −0.068 % (order 2.09, 2.14); ν = 0.3: −1.41, −0.29, −0.039 % (2.30, 2.89) | met |
| B3, cantilever with its tip field, against the beam equation without fringe | falls; ≤ 2 % at h/L = 1/80 | −1.08, −0.51, −0.25 % | met |
| B4, residual against differences of the potential; symmetry of the condensed tangent | ≤ 1e-6; ≤ 1e-10 | within 1e-6 of the force terms; 5.0e-11 | met |
| B5, maximum of V against the zero of the stiffness eigenvalue; two arc steps | V to 1e-6; to 1e-8 | 2e-16; 1e-15 | met |
| B6, staggered scikit-fem solve on moved meshes, h/L = 1/20, at 0.5 and 0.9 of pull-in | midpoint ≤ 0.1 % on the finest mesh, falling | 0.85, 0.089, 0.014 %; 1.33, 0.12, 0.004 % | met |
| B7, pull-in voltage of the B2 beam on three meshes | changes fall, last ≤ 1e-4 | 3.5e-4, 6.0e-5 | met (meshes chosen after seeing results, post hoc) |
| B8, 0.999 and 1.001 of pull-in; folding gap; failing step | a stable state; typed errors | as registered | met |
| B9, lengths 1e-9 to 1e3 m, E = 1 and 1e12 Pa | same nondimensional curve to 1e-9 | below 1e-9 | met |
| B11, a structure too stiff to pull in below the requested voltage | no pull-in reported | None | met |
| B12, gap extension "area" against "uniform" | change of the pull-in voltage ≤ B7's last change | 6e-12 (finest), 3e-11 (coarsest) | met |

- **B2.** The difference is physical: the beam equation has no shear. Its estimate, −4.8 (h/L)² for ν = 0 and −6.9 (h/L)²
  for ν = 0.3, matches the ν = 0 values to about 10 %. For ν = 0.3 a second, opposite term of first order in h/L appears;
  the likely cause, not verified, is that the clamp also blocks the beam's Poisson contraction.
- **Meshes chosen after seeing results (post hoc).** The registration fixed neither the meshes nor ν. B7 uses levels 2, 3 and 4
  of the graded mesh family; on levels 1, 2 and 3 the last change is 3.5e-4, above the 1e-4. B2 uses level 3, because
  on uniform meshes the clamp-corner error hides the slenderness effect; ν = 0 was added next to 0.3.
- **B3.** The cantilever's difference is of first order: the real fringe field at the tip, which the beam equation lacks.
- **Not a gate.** No published static 2D pull-in value could be confirmed at its source when the criteria were set, so none is used here.
  A comparison with another program's solution came later: [a microresonator pulled by an electrode](verification_collection.md#a-microresonator-pulled-by-an-electrode).

Fault injections: a reversed force, an unmoved gap, ν left out and linear strain in place of Green–Lagrange fail the column
check. Leaving the interior-mesh part out of the force on the solid is caught by B4 only: it changes the cantilever's
pull-in voltage by 0.07 to 0.09 %, too little for B3.

The stability flag was corrected after an independent review. It had looked at the three eigenvalues nearest zero; with many
ripples the negative ones lie farther away, and unstable states were called stable. The count now agrees with dense
eigenvalues at every state of six columns in the tests (g/H from 0.1 to 1) and of a seventh, 16 cells wide, run once by hand.
The values in the table did not change.

### Motions of the body

Corrected on 2026-12-23, criteria registered before the change. **The limit had been far too high, on the unsafe side, for structures that tilt.** A tilt has
kinks at the corners, so the smooth surface motions hold it only up to a remainder that is stiffer than the tilt itself, and it was taken for an error of
the mesh. The case is a plate 12 × 2 on a post 9 long, 1 above the ground (E = 160 GPa, ν = 0.22, whole model). Columns, beams and layers were not affected.

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| G1, limit against that of all motions of the same mesh; posts 2, 1 and 3 wide | 1e-6 | below 1e-6 (before: 1.9 times too high for the post 2 wide) | met |
| G1, change of the limit when the elements are halved | ≤ 2 % | post 2 wide 0.5 %, 3 wide 0.8 %, 1 wide 4.9 % (1.7 % on the next mesh; 2.4 % with `arc_step` 0.004) | **registered, not met** |
| G2, post 2 wide, against a slice in the 3D engine, which counts all motions | ≤ 2 % | −0.8, −0.4, −0.2 % on three meshes | met |
| G3, half of the plate | gives the voltage maximum, and says that tilting is not judged | as registered | met |
| G4, all earlier rows of this page | each inside its own gate | as registered | met |
| G5, fault: the added count left out | caught by G1 | caught | met |
| H1, eight more models on two meshes each (below): no motion with an unresolved share up to 0.5 loses its stiffness at a lower voltage | none | none | met |
| H2, their limit on the coarse mesh against that with the elements halved | at most 5 % higher | at most 2.7 %, but 5.2 % for a plate between two thin beams (5.0 % in the 3D engine too) | **registered, not met** |
| H3, comb finger between two walls against a rigid bar on a cantilever | 10 % | −5.6 % (0.355 against 0.376 GV; its voltage maximum is 14.4 GV) | met |
| H3, two plates over one ground against the weaker one alone | 1 % | +6.5 and +8.4 % | **registered, not met** |
| J1, after a review: one air cell 2 to 60 long beside the plate, 63 nodes | counted or warned | counted, limit that of all motions (before: called stable at 1.8 times it) | met |
| J2, no warning on the engine's earlier models, with the first bound, 0.9 | none | one, an uneven layer (0.70 to 0.81) | **registered, not met** |
| J2, J6, J7 with the bound 0.5, chosen after that result: the earlier models, seven new tilts, twelve new layers | tilts counted or warned, no other warning | as registered | met |
| L1, after a second review: 35 nodes, one cell along each overhang, 5.8 GV asked for (the tilt is at 2.99) | warned | warned. A first rule, to warn only where the curve has no limit at all, did not | met |
| L2, 100 random plates on posts on very coarse meshes: the limit is right within 5 %, counted or warned | all | all; 32 warn. The first rule left 4 of 100 others silent and wrong | met |
| L3, 60 random layers that ripple, g/H 0.5 to 2, also with the curve ended early | no warning | none | met |
| L4, 60 random layers with g/H 0.1 to 0.5 | no warning on meshes with 3 or more cells in the gap | one, on a distorted mesh (g/H 0.34); finer distorted meshes warn there too | **registered, not met** |

The models of H1: a plate on a post off its middle, on two and on three posts, at the end of a cantilever and between two thin beams; the comb finger; the two
plates and the weaker one alone. As slices in the 3D engine, those it does not refuse as too soft agree within 2 % (the comb finger was not run there). That engine also gives the two plates 8.9 % more
than the weaker one alone (1.055 and 0.969 GV; here 1.051 and 0.969): alone, with more air on one side, it leans from the start. So that miss is one of the
comparison, not of the limit. Twisting has no counterpart in plane strain.

**A mesh too coarse to judge.** Where a motion is first lost, an unresolved share up to 0.1 counts it. Above that an `UnjudgedMotionWarning` names the voltage, also in
`unjudged_motion_electric_potential`: states above it are called stable, and the limit may be too high. `stability_limit_electric_potential` is not lowered. Refine
the overhangs and the air beside them first, with at least two cells along each overhang.

There is no warning where the motion is one of single elements, an error of the mesh. That is so when the share is 0.5 or more and the solid itself ripples, or gives way to
another counted motion, before the voltage maximum; or when the maximum is within 5 %. A curve that ended earlier is followed on to a travel of 0.9 to see this; that costs up to the time of a whole curve, and
only when a motion of the mesh has been lost.

A true tilt can have a share above 0.5 too: in 14 models of an independent review with a single cell along each overhang it was 0.51 to 0.98. Such plates
ended at the voltage maximum in every model tried since, and so they are warned of. A tilt can still be missed if the same solid also ripples; compare the limit on a finer mesh.

In L4 the limit was right and the warning false: at g/H below 0.4 a layer does not ripple before the maximum, but the distorted cells had given way at 0.78 of it.
Keep the cells undistorted: refining alone does not remove this warning. With nodes moved by up to a quarter of a cell 6 of 9 meshes at g/H 0.34 warned, the finest too; none of 12 regular ones did.

**The limit depends on `arc_step` where a structure tilts**, on the safe side. The search can step over to the tilted branch and then gives a lower state that is
stable all the same. With a post 1 wide and air 2 and 4 wide at the sides, the default step gives 0.786 GV and steps of 0.03 and less 0.985 GV: 20 % low, the most seen
so far (18 % in a review). Smaller steps are not always better: the comb finger goes from 0.355 to 0.323 GV at 0.004. The highest limit
found with several steps is the nearest one. This is also the larger part of the 4.9 % of G1.

For a structure that leans slightly from the start, `stability_limit_reason` can read `resolved_motions` where the voltage has a maximum: the curve may step
over the narrow gap to its other branch. The limit is the last stable state all the same.

The unresolved share was 0.0002 to 0.008 for the tilts and above 0.93 for motions of single elements; the bound, 0.1, was taken from the frequencies and not tuned.

### The ripple limit

For g = H, every wavelength below about 0.8 g loses its stability at the same voltage. The critical motion on a mesh is then as
short as its elements, which no mesh resolves, and the limit over all motions of the mesh does not converge: 0.848 to 0.874
of the voltage maximum on unstructured meshes with 4 to 9 cells, 0.839 after splitting every triangle of one in four, 0.822 on a
strongly distorted mesh, against 0.87145 from the equations per wavelength. Hence the two-part limit above. Registered
before the code; the reference is a differential equation per wavelength, without a mesh.

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| R1, short waves at a point against the equation, g/H = 0.7, 1, 1.5, 2, also turned by 30° | 1e-6 | 4e-14 | met |
| R2, g = H on 15 unstructured meshes with 4 to 15 cells | 0.87145 ± 0.005 | within 1e-5 on each | met |
| R3, three of them with every triangle split in four | 0.87145 ± 0.002 | within 1e-5 | met |
| R4, g/H = 0.5, 0.7, 1.5, 2 g wide, 8 cells, against the equation for that width | ± 0.002, 0.005, 0.005 | below 1e-5, 3e-5, below 1e-5 | met |
| R6, curve, voltage maximum and pull-in limit before and after this change, 8 models | 1e-9 | identical | met |
| R7, gaps of 1e-9, 1e-3 and 1e3 m | 1e-9 | limit 2e-15, limit of all mesh motions 3e-11 | met |
| R12, after an independent review: a solid eight times finer or coarser than the gap, 1 to 4 layers in the solid, a mesh on which the search had failed | none; post hoc | g = H: 0.6 % low at worst (0.866), most meshes exact; g/H = 0.55 to 0.65: at most 0.44 % high | recorded |
| R8, added time of a run, clamped beam and g = H layer | ≤ 10 % | beams 3 to 11 %, layer 8 to 20 %, by run | **registered, not met** |
| R9, seven faults | each caught | each caught, one only after a harder mesh was put into the test | met |

R12: resolution was first judged by the edges on the surface alone; with a coarse gap behind a fine surface that gave 0.836. Now two
rings of elements on both sides count, place by place, so parts of different size are each judged by their own mesh. **Too high**
remains possible where long ripples decide and the mesh is coarse. *For a uniform layer without corners* the equation per
wavelength bounds it: without any resolved ripple the limit is at most 0.5 % too high (g/H about 0.6). With corners there is no such
bound, see [Limits](#limits).

R8: a rippling layer takes longer because the limit over all motions of the mesh is located as well. No change is planned: seeing
both limits is worth the time.

## Natural frequencies

`solve_electrostatic_actuation_modes_2d` gives the frequencies of small undamped vibration about the stable static state at
each voltage, with the voltage held by the source:

```python
from galerkin.electrostatic_actuation import solve_electrostatic_actuation_modes_2d

modes = solve_electrostatic_actuation_modes_2d(mesh, mass_density=2330.0, electric_potential=[5.0, 10.0], mode_count=3, **model)
modes.frequency             # (2, 3) Hz
modes.unbiased_frequency    # (3,) Hz at zero voltage
modes.mode_shapes           # (2, 3, N + E, 2), unit generalized mass per metre of depth, (m/kg)^(1/2)
modes.unresolved_fraction   # (2, 3): near one, the mode is an error of the mesh
```

It solves K_c φ = (2πf)² M φ. K_c is the tangent stiffness of the static state with the quasi-static field condensed, so it holds
the elastic, the geometric and the electrostatic part, the last being the derivative of the electric force with the
displacement. M is the consistent mass. The frequency reaches zero where stability is lost, at pull-in.

- **The frequency need not fall as the voltage grows.** The force softens the solid and stretching stiffens it. A clamped beam
  over a gap twice its thickness has (f/f₀)² = 0.973, 0.917, 0.922, 0.930, 0.528 at 0.25, 0.5, 0.75, 0.9, 0.99 of pull-in.
- **Fixed voltage only.** At a fixed charge (open circuit) the voltage follows the gap and the shift is another one: a parallel
  plate then feels a force that does not depend on the gap, so its frequency does not shift at all.
  `electrical_condition="fixed_charge"` is refused.
- **Motions of single elements.** Soft layers that ripple before pull-in reach, on a mesh, a voltage where single elements
  give way first ([the ripple limit](#the-ripple-limit)). Just below it such motions are among the lowest modes: a
  RuntimeWarning names the first one with `unresolved_fraction` above 0.1. Between it and the usable limit the call raises a
  ValueError, because the lowest modes would be errors of the mesh.
- **Slender solids.** The bending stiffness of a long thin beam is a tiny difference of large numbers. The solves are refined in
  twice the working precision, but the stiffness itself is rounded: with 60 elements along a cantilever that moved its lowest
  frequency by 6e-9, 1e-6, 2e-5 and 6e-4 at lengths of 50, 200, 400 and 700 thicknesses. Near 700 under voltage, and near 1000
  without, the solve can fail; the error then names slenderness.
- **Time.** Three modes at one voltage take 0.06, 0.28 and 0.73 s on beams of 119, 372 and 799 nodes. That is three to four times a
  plain solve, the price of the refinement for slender solids. Following the curve to the voltage usually takes longer.
- No damping, forced response, large vibration or dynamic pull-in: a voltage applied at once pulls the solid in below the static
  pull-in voltage.

Registered before the code. *Known* marks thresholds that were chosen knowing the result of a probe.

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| F1, elastic column with spread mass, g/H = 0.01 and 0.1, against A k cot(kH) = 2p/d, 0 to 0.999 of pull-in | (2πf)² ≤ 5e-6 with 8 cells; order ≥ 3.5 *(known)* | 2.1e-6; order 4.0 | met |
| F2, static stiffness of the column's face, g/H = 1e-4, against 1 − 2x/(1 − x), the plate on a spring | ≤ 1e-3 *(known)* | 5.1e-5 | met |
| F3, clamped beam, g/h = 1/3, h/L = 1/20, 1/40, 1/80, (f/f₀)² against the beam equation, 0.25 to 0.999 of pull-in | ≤ 0.1 % *(known)* | 0.020, 0.011, 0.005 % | met |
| F3b, the same with g/h = 2, h/L = 1/80, to 0.9 of pull-in: the frequency rises again | ≤ 1 % | 0.25 %; it rises | met |
| F4a, no voltage, three modes of a beam and a cantilever against scikit-fem on the same mesh | 1e-9 | 1.5e-10 | met |
| F4b, no voltage, against `solve_structural_modes_3d` on a slice of linear tetrahedra | falls; ≤ 2 % | 10.5, 2.9, 0.76 % | met |
| F5, (f/f₀)² of the first mode at the pull-in state | ≤ 1e-5 *(known)* | 1.5e-8 beam, 3.3e-6 cantilever | met |
| F6, voltage where f⁴, extended from 0.999 and 0.9999 of pull-in, is zero, against pull-in | 1e-5 | 6.3e-6 | met |
| F7, residual of the eigenpairs; orthonormal shapes | 1e-6; 1e-9 | in displacements ≤ 8e-7 (1e-10 on the same states since the solves are refined in doubled precision), in forces up to 0.35; shapes below 1e-9 | met in displacements, a measure chosen after seeing results (post hoc); not in forces |
| F8, lengths 1e-9 to 1e3 m, other moduli and densities | 1e-9 | below 1e-9 | met |
| F9, five faults | each caught | each caught | met |
| F10, tangent against differences of the force on the solid with the field solved again, 0.9 of pull-in; its symmetry | 1e-6; 1e-10 | 6e-11; below 1e-10 | met |
| F12, single-element motions flagged just below the mesh's limit of an uneven layer, not on beams | above 0.1; below 0.1 | 0.83; 4e-4 | met |
| Time of the new fast tests | ≤ 10 s | 11 to 15 s | **registered, not met** |
| F13, two identical separate beams | no copy of a double frequency missed | none | met |

- **F1 and F2.** The plate on a spring has its mass at one point, a column has it spread out: at half of pull-in the first gives
  (f/f₀)² = 0.916 and the second 0.932. So the column's own equation is the reference for frequencies.
- **F3.** The frequencies themselves differ from the beam equation by up to 1.6 %, by the same amount at every voltage: shear, the
  clamp and the mesh.
- **Time.** The tests that hold each fault in the fast part were kept; no change is planned.
- **F7.** The registration did not say in what the residual is measured. In forces it reached 0.35 for a cantilever near pull-in: it
  drowns in the rounding of the stiff motions. The eigenvalues were checked against solves with
  residuals in extended precision.
- **F4a.** Both solvers get the same doubles as coordinates; the rounding of the coordinates alone moves a frequency by 1e-9.

Published frequencies of biased beams were looked at and not used: Batra, Porfiri and Spinello (J. Sound Vib. 309, 2008, 600–612)
treat a beam half as wide as thick, whose fringe field is three-dimensional.

Tests: `tests/galerkin/test_electrostatic_actuation.py` and `test_electrostatic_actuation_modes.py`, fast and slow parts.

## Limits

- **A model cut at planes of symmetry does not see the structure tilt.** With a `sliding_boundary`, or a side of the solid held in one direction only, `stable` means stable within that symmetry, and the
  result says so (`symmetry_note`). Half of the plate on a post above gives 5.19 GV, the whole 2.66 GV. Check the voltage on the whole structure.
- **Large compression.** The solid is geometrically nonlinear, but its material law is linear (St. Venant–Kirchhoff). It is
  wrong at large strain and softens unphysically under strong compression.
- **Soft, thick layers ripple first.** When the gap is about as deep as the solid is thick, the surface loses its
  stability to ripples before V reaches its maximum: at 0.8715 of it for g = H, 0.98 for g/H = 0.7, 0.9991 for 0.5 and within
  1e-4 of it for g/H ≤ 0.4. The path then warns, `stability_limit_electric_potential` is the usable limit and voltages above it are
  refused; `pull_in_electric_potential` is still the maximum of V, which is **not safe** there. For the beams above the two are
  the same state.
- **What the ripple limit does not cover.** It was checked against an independent reference in uniform states only, not in bent ones.
  Points within two surface edges of a corner of more than 30° are left out, because the field or the stress is singular there
  (`surface_edges_near_corners` of `surface_edge_count`). Where a mesh coarsens quickly, waves too
  long for the pointwise part and too short for the local elements are judged by neither part. The model has no surface tension,
  which would select a wavelength in reality.
- **Soft solids with corners do not converge.** The field at a sharp corner grows without bound as the mesh is refined, and a soft
  material gives way there. A square of 10 µm, 1 MPa, held on top 10 µm above the ground, gave 1440, 1055, 1013 and 919 V with
  elements of 5, 2.5, 1.7 and 1.25 µm. Compare two meshes when the surface has corners, and do not use a limit on which they
  disagree; round the corner if its radius is known. Stiff solids are not affected: what counts is εV²/(2g²E), 0.05 here and
  5e-7 for a silicon beam of 100 × 2 µm over 1 µm.
- Between the mesh's own limit and the usable one, the discrete equations are already unstable to motions of single elements. The
  curve follows the smooth equilibrium there.
- Two maxima of V within one arc step would be missed; reduce `arc_step` if in doubt.
- The curve follows the equilibrium that starts at V = 0. It does not switch to a bifurcating branch.
- No contact after pull-in, dynamics beyond [small vibration](#natural-frequencies), squeeze-film damping or deformable dielectric; residual stress and 3D are in
  [`electrostatic_actuation3d`](electrostatic_actuation3d.md).
- One conducting solid and one grounded electrode; the whole surface of the solid on the gap carries the voltage.
