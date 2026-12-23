# Cohesive-zone delamination of 3D elastic bodies

**English** | [한국어](../../locales/ko/pages/packages/galerkin/cohesive_zone3d.md)

`galerkin.cohesive_zone3d.solve_cohesive_zone_3d` follows the quasi-static separation of two
bodies of ten-node tetrahedra along a matching interface surface, under small strain. The
delamination front may take any shape in the surface. The interface law, the control of the load
and the numerical method are those of the [2D module](cohesive_zone2d.md); this page states what
differs.

```python
import numpy as np
from galerkin.cohesive_zone3d import CohesiveLaw3D, solve_cohesive_zone_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

# two arms, 12 x 2 x 1.5 mm each, that meet at z = 0 with nodes of their own: a box and its mirror image
arm = box_mesh(12e-3, 2e-3, 1.5e-3, 12, 1, 1)
n, swap = len(arm.nodes), [1, 0, 2]
faces = {f"upper_{tag}": f for tag, f in arm.tagged_faces.items()}             # x0 ... z1 of each arm
faces |= {f"lower_{tag}": f[:, swap] + n for tag, f in arm.tagged_faces.items()}
two_body_mesh = Mesh3D(np.vstack([arm.nodes, arm.nodes * [1, 1, -1]]),
                       np.vstack([arm.tets, arm.tets[:, swap + [3]] + n]), tagged_faces=faces)
mesh = QuadraticMesh3D.from_mesh(two_body_mesh)
middle = two_body_mesh.nodes[faces["lower_z0"]].mean(axis=1)
precrack = (middle[:, 0] < 6e-3).astype(float)               # open over the first 6 mm
steps = np.array([0.03, 0.1, 0.15, 0.2, 0.25, 0.3]) * 1e-3    # m, the opening at the end
law = CohesiveLaw3D(cohesive_stiffness=1e16, cohesive_normal_strength=30e6,
                    cohesive_shear_strength=42.4e6, mode_i_fracture_energy=300.0,
                    mode_ii_fracture_energy=600.0, mixed_mode_exponent=2.0)
clamped = {(tag, c): 0.0 for tag in ("upper_x1", "lower_x1") for c in range(3)}
opening = {("upper_x0", 2): 1.0, ("lower_x0", 2): -1.0}
result = solve_cohesive_zone_3d(mesh, youngs_modulus=70e9, poisson_ratio=0.3,
                                cohesive_interface=("lower_z0", "upper_z0"), cohesive_law=law,
                                prescribed_displacement=clamped,
                                load_pattern=opening, control_pattern=opening,
                                control_displacement=steps, initial_damage=precrack)
result.force                # (S,) N, the load factor P
result.delaminated_area     # (S,) m^2, interface area with damage 1
result.dissipated_energy    # (S,) J
```

## Inputs

- `mesh`: a `QuadraticMesh3D`, that is straight-sided ten-node tetrahedra. Linear tetrahedra are refused: they
  are too stiff in the bending that drives most delaminations.
- `cohesive_interface`: `(lower, upper)`, two exterior face tags whose triangles coincide one to one, with separate
  node numbers on each side. The normal points out of the lower body into the upper one.
- `split_mesh_at_interface(mesh, lower_regions=, upper_regions=)` makes such a mesh from a `Mesh3D` with named regions whose layers share
  faces, and returns it with the two tags: every node of a shared face gets a copy for the upper regions; regions of one group stay joined.
- `cohesive_law`: a `CohesiveLaw3D`, with the fields of the 2D law.
- `prescribed_displacement`: homogeneous supports, {(node or face tag, component): 0.0}, components 0, 1, 2.
- `load_pattern` f and `control_pattern` c: {(node or face tag, component): weight}, dimensionless. A tag's weight is
  spread like a uniform traction and its nodal weights sum to the given one. The applied forces are P f, P in N.
- `control_displacement`: the values (m) of c · u, one per load step; they may rise, fall and rise again.
- `initial_damage`: None, or one value in [0, 1] per row of `mesh.tagged_faces[lower]`; 1 makes a pre-crack.
- `relative_tolerance` (default 1e-8) and `iteration_limit` (default 30) of Newton's method.

## Interface elements

A pair of six-node triangles is one element. Its separation is `[sliding 1, sliding 2, opening]` along two unit
tangents and the normal, given in `interface_axes`. The law takes the length of the sliding vector for the sliding of the 2D
law, so it does not depend on the choice of tangents; modes II and III have the same strength and toughness.

The traction acts at the three edge midpoints, each with a third of the area. The corner shape functions of a six-node
triangle integrate to zero, so this is its nodal (Newton–Cotes) rule, the counterpart of the end-point rule in 2D. The corner nodes
of the interface carry no interface traction of their own; the bodies hold them.

## Solution

- Each load step solves equilibrium with c · u prescribed, by Newton's method with the consistent tangent (sparse LU of the
  body and interface stiffness), then in halved substeps, then with the damage held fixed, then under dissipation control.
- A dissipation-controlled substep counts only if its damage releases at least a tenth of the energy asked for and it does not
  pass the step's target, so the solution cannot unload to near the origin or come back from a more damaged state. If no
  such substep is found the step ends in `CohesiveConvergenceError`, which names it; its `partial` is the result of
  the steps before it.
- Dissipation control needs a point that softens. When the halved steps stop just below the next onset, its first iteration
  therefore lets the points nearest to their damage surface soften. When every softening point has separated, the response is elastic again and
  displacement control takes over until the next onset. Before 2026-12-23 both cases were left to a singular system of equations whose solution was rounding
  error: on coarse meshes whether the step converged, and to which state, depended on the processor and on the step size.
- On a mesh with fewer than two elements across the softening zone a dissipation-controlled substep can still pass over an elastic stretch between two
  onsets and end in another equilibrium. A DCB 19 mm long with 2 mm arms, elements of 2.5 mm and G_c = 300 N/m gives 36.7 N at an
  opening of 0.3 mm in 1, 2, 3, 4, 6 and 10 load steps; the state on the path carries 53.9 N. The warning about the number of elements appears: do not use such a result.
- A state in which a part of the body is held by nothing is no solution: its position is undetermined, and any position balances with forces
  of rounding errors. The supports, the points that can still carry at least 1e-6 of their strength and the faces in contact are what holds a part. Contact holds along the normal only: a
  part that is cracked off completely and pressed on the other one needs supports against sliding. Newton can
  reach such a state from far below the separation, by turning the part away; the step is then halved, as after a divergence. When the
  separation itself is reached, the step ends in `CohesiveConvergenceError` with `separated` true. Support both parts to go on past it.
- Dissipation control needs a point that softens. When the halved steps stop just below the next onset, its first iteration
  therefore lets the points nearest to their damage surface soften. When every softening point has separated, the response is elastic again and
  displacement control takes over until the next onset. Before 2026-12-23 both cases were left to a singular system of equations whose solution was rounding
  error: on coarse meshes whether the step converged, and to which state, depended on the processor and on the step size.
- An increment that may have passed over a snap-back or an elastic stretch, into another equilibrium, is halved. A snap-back releases energy that no
  point dissipates, so where sound points begin to soften, the work less the stored and the dissipated energy must stay within 2 % of the
  dissipated energy. This holds for the dissipation-controlled substeps too; those are also halved when all the softening points separate while others grow, and, unless they are
  small, when the control displacement advances while sound points begin to soften. Dissipation control ends as soon as the damage grows with the control displacement again. An increment of
  the control displacement is halved as well when a sound point separates in it (except in the smallest increment), and, with fewer than 4 elements across the softening zone, when
  (a) it ends on the returning part of a snap-back, where the damage would grow with a falling displacement, or (b) sound points begin to soften and
  the increment repeated in two halves does not balance within 2 % or leads to a load that differs by more than 1e-3. With 4 elements or more, the
  balance is asked for only where points also separate. The repeated halves are not in the counts of iterations and substeps. These bounds were
  set after wrong cases were seen. The rules overlap: five of them can each be switched off without any test of the module failing, so the tests do not show
  that each one is needed. When a softening point has less than 1e-4 of an integration point's fracture energy left and no smaller substep
  converges, it is let go at the same displacement. A DCB 19 mm long with 2 mm arms, elements of 2.5 mm and G_c = 300 N/m gave 36.7 N at an
  opening of 0.3 mm before; it gives 53.9 N in 1, 3 and 8 load steps. The same holds for eight more such
  models with random sizes and toughness: each has the same load and number of separated points for the three step counts. The loads of such coarse meshes follow the path of the coarse model; they still saw, and the
  warning about the number of elements stays. Three recorded load steps had passed over a snap-back, two on mesh C and one on mesh A, and were corrected on 2026-12-23: 98.54 N became 100.07 N in the
  DCB at 1.1 mm (1.6 %), and 114.05 N became 122.01 N with one arm loaded at 1.55 mm (7.0 %). The second point is very sensitive: it lies on a drop of the load from 123.2 N at
  1.548 mm to 113.9 N at 1.554 mm. On mesh A with ν = 0, 77.00 N became 78.19 N at 1.65 mm (1.5 %); D4 below ends at 1.6 mm and is not affected.
  The solver without these rules gives the corrected loads in steps of 0.01, 0.001 and 0.005 mm. The largest
  error of mesh C against fracture mechanics is 7.6 % with them, not 6.7 %.
- The residual may also be accepted at four rounding units of the summed force magnitudes: after a complete separation the remaining
  force can be too small for a relative tolerance.
- `on_step(done, count)`, when given, is called after each converged step, to show progress or to cancel. It changes no result. What it raises ends
  the solve and reaches the caller; nothing of the solve is kept, and the inputs are as they were.
- The dissipated energy of a substep is the mean of the integrals of (K λ²/2) dd at the mode mixity where the point's damage last grew
  and at the end of the substep.
- A `RuntimeWarning` names the load step that moves external work minus strain and dissipated energy by more than 10 % of the
  energy dissipated up to that step and by more than 5 % of the largest external work up to it: the step is too large for the work
  integral, or the solution left the loading path. None of the registered runs below gets this warning; no step of them moves it by
  3 % of the work.
- A second `RuntimeWarning` names the load step with the fewest elements across the softening zone, where the traction falls from its peak
  to zero, if they are fewer than 2. The number is 1 over the area mean, in the zone, of the share of that fall an element
  spans; before the crack grows it is larger. It is taken after every substep, the fewest of a step is `softening_zone_element_count`, and it is 0
  if points separate while no element holds part of the fall, that is when the zone is shorter than an element. At the load steps it was 4.5 to 4.7 on mesh B of the DCB below, 2.4 to 2.6 on A and 1.2 to 1.6 on C, whose force
  saws. The bound was set after those runs, between A and C; mesh C would get the warning. A mesh between them, run afterwards with elements of
  4/3 mm, has 1.8 to 2.1 and gets it too: its load is within 2.5 % of fracture mechanics (A 1.02 %, C 7.6 %) and is the same in steps of 0.05 and
  0.2 mm to 1.2e-11.
- The work balance does not show a move to another equilibrium branch: it can hold on both. Where the path matters, for example
  after a snap-back or a drop of the force, compare the force and the damage with a run in smaller steps.

## Results

`CohesiveZone3DResult`, S steps and E interface elements. Element e is row e of `mesh.tagged_faces[lower]`; its points
are the midpoints of the edges 01, 12 and 20 of that row.

| Field | Shape | Unit | Meaning |
|---|---|---|---|
| `control_displacement` | (S,) | m | c · u |
| `force` | (S,) | N | the load factor P |
| `load_point_displacement` | (S,) | m | f · u, the work conjugate of P |
| `damage`, `mean_damage` | (S, E, 3), (S, E) | 1 | damage at the points, and its mean per element |
| `delaminated_area`, `process_zone_area` | (S,) | m² | area with damage 1 (the initial damage included), and with 0 < damage < 1 |
| `dissipated_energy`, `external_work`, `strain_energy` | (S,) | J | energies since the start of the load path; bodies plus elastic interface |
| `softening_zone_element_count` | (S,) | 1 | fewest interface elements across the softening zone in the step, a real number; inf while nothing softens |
| `iteration_count`, `substep_count`, `dissipation_control_substep_count` | (S,) | 1 | Newton iterations and substeps of the step |
| `displacement` | (N, 3) | m | last step |
| `interface_separation`, `interface_traction` | (E, 3, 3) | m, Pa | last step, [sliding 1, sliding 2, opening] at the points |
| `interface_axes` | (E, 3, 3) | 1 | rows: the two unit tangents and the unit normal |

## Validation

Registered before the implementation, with the references and the tolerances. E = 70 GPa, ν = 0.3, K = 1e16 Pa/m,
N = 30 MPa, S = N√2, G_Ic = 300 N/m, G_IIc = 600 N/m, η = 2. Measured on Linux with one BLAS thread by
`tests/galerkin/test_cohesive_zone3d.py`.

| Criterion | Registered | Result |
|---|---|---|
| M1 area under the curve = G_Ic + (G_IIc − G_Ic)B^η, peak = Kδ₀, for five mixities | 1e-9, 1e-12 | met |
| M2 tangent against central differences, 2000 random states less those at a kink | ≤ 1e-6 K | met |
| M3 turned tangent axes; one sliding component against `CohesiveLaw2D` | 1e-12 | met |
| M4 damage never falls, unloading is secant | 1e-12 | met |
| M5 a mixed-mode DCB turned about the interface normal and cyclically: force, dissipated energy | 1e-7 | 6.1e-13, 1.6e-12 |
| P1 uniform traction on an oblique interface: separation = traction/K at every point | 1e-8 | met |
| P2 a pair of elements separated in opening, in sliding along three tangents, and at B = 0.5: dissipated energy = G_c(B) × area | 1e-6 | 4.6e-13 |
| P3 the same in one load step past the final separation | 1e-6 | 4.6e-13 |
| I on a 14 mm DCB: damage unchanged through unloading to zero and reloading | 1e-12 | 2.2e-16 |
| the same: unloading line through the origin | 1e-6 | 2.4e-12 |
| the same: force left at zero displacement, of the peak (set knowing the 2D value, 1.05e-4) | 5e-4 | 8.6e-5 |
| the same: force after the cycle and in one step from zero | 1e-6 | 1.7e-12 |
| U the same path for specimens of 1e-9, 1e-6, 1 and 1e3 m, and for forces times 1e-9 and 1e3: force, damage, dissipated energy | 1e-6 | 8.0e-12 |

The registered P2 and P3 bodies had to be changed after the first run (post hoc; the tolerances stayed): a free block turned while it
separated, and a fully separated one floated. The block is now guided along the separation and hangs from a layer of 1 Pa.

### Double cantilever beam and end-notched flexure

Arms H = 2 mm thick, 20 mm wide, half the width modelled by symmetry. DCB: 45 mm long, pre-crack 20 mm, one end clamped, the other
opened in 0.05 mm steps to 1.65 mm. ENF: span 100 mm, pre-crack 30 mm, loaded on a 1 mm strip at mid-span and controlled by
the sliding at the crack mouth. The cohesive zone is about (E G_Ic/N²)^{1/4} H^{3/4} = 3.7 mm long in the DCB and (E G_IIc H/S²)^{1/2} =
6.8 mm in the ENF.

| Mesh | Element length along the crack | Elements over the half width, over an arm | Per cohesive zone, DCB and ENF |
|---|---|---|---|
| C (reported only for the DCB) | 2 mm | 3, 1 | 1.9, 3.4 |
| A | 1 mm | 5, 1 | 3.7, 6.8 |
| B (DCB) | 0.5 mm | 10, 2 | 7.5 |

References, computed before the implementation:

- 3D linear elastic fracture mechanics in scikit-fem 12.0.2, with no galerkin code: quadratic tetrahedra, energy release rate along the
  front from a domain integral, and the front moved until it is uniform. Its critical loads change by at most 0.13 % and its front
  bow by 4 % between front elements of 0.4 and 0.2 mm; it agrees with half the compliance derivative within 0.45 %.
- Beam theory: P(δ) = b[2(G_Ic E I)^{3/2}/(3 E I δ)]^{1/2} for the DCB.
- For ν = 0 the solution does not vary over the width, so the 2D engine in plane stress (30 elements per zone) is a check
  of the discretisation. It has the same law and is not counted as independent.

| Criterion | Registered | Result | Verdict |
|---|---|---|---|
| D1 DCB first-step compliance against fracture mechanics, meshes A, B | ≤ 2 %, 1 % if undamaged | the first step already damages 10 and 32 elements ahead of the crack | registered, not decidable |
| D2 DCB peak load over the critical load, mesh B | [0.90, 1.02] | 0.917 | met |
| D3 DCB propagation load against fracture mechanics, mesh B | ≤ 2 % | 0.37 % | met |
| D3 the same, mesh A (set after a prototype had shown about 0.2 % at one step) | ≤ 4 % | 1.02 % | met |
| D4 ν = 0 against beam theory, meshes A, B | ≤ 4 %, 2 % | 3.18 %, 0.45 % | met |
| D4 ν = 0 against the 2D engine, meshes A, B | ≤ 4 %, 2 % | 2.83 %, 0.78 % | met |
| D5 bow of the front between mid-width and 0.8 of the half width, mesh B, ν = 0.3, at three crack lengths, over the reference's 0.53–0.58 mm | [0.7, 1.3] | 1.35 at each | registered, not met |
| D5 the same for ν = 0, mesh A, where the front is straight | ≤ 0.05 mm | 0.005 mm | met |
| D6 the error of D3 falls with the mesh | B ≤ A | 7.65, 1.02, 0.37 % on C, A, B | met |
| D7 steps of 0.025 mm against 0.05 mm: load, delaminated area | ≤ 0.5 %, one row | below 0.001 %, equal | met |
| N1 ENF first-step compliance, meshes A, C | ≤ 1.5 %, 3 % if undamaged | the first step already damages 20 and 6 elements | registered, not decidable |
| N2 ENF peak load over the critical load, mesh A | [0.88, 1.03] | 0.907 | met |
| N3 ENF load at a given sliding against fracture mechanics, meshes A, C | ≤ 3 %, 6 % | 0.47 %, 1.05 % | met |
| E1 external work − strain energy − dissipated energy, DCB mesh A | ≤ 0.5 % of the dissipated energy | 0.43 % | met |
| E1 the same, ENF mesh A | ≤ 0.5 % | 0.53 % | registered, not met |
| E2 scikit-fem's own stiffness with springs of the reported damage: load, DCB mesh A and ENF mesh C | 1e-6 | 1.1e-10, 9.0e-10 | met |
| E3 only the upper arm loaded, mesh A, steps 0.05, 0.025, 0.0125 mm: work balance falls each time (set after the 2D results) | ≤ 0.5 % at the last | 0.95, 0.47, 0.30 % | met |
| E4 the same at 0.05 mm with a law that does not depend on the mode mixity | ≤ 0.5 % | 0.61 % | registered, not met |
| P4 overlap at the interface's corner nodes ahead of the damage, mesh A, of the final separation | ≤ 5 % | 4.0 % | met |
| I loaded to 1.15 mm, unloaded to 0, reloaded and on to 1.35 mm, mesh A: damage, line through the origin, force left at 0, force at the end | as for the 14 mm DCB | exact, 1.5e-11, 1.7e-4 of the peak, 1.0e-11 | met |
| T1 steps of 0.2 mm, mesh A: load at the common points | ≤ 1 % | below 0.001 % | met |
| C every registered run finishes | — | all | met |

What the numbers say:

- With 3.7 quadratic elements per cohesive zone the propagation load is within 1 % of fracture mechanics, and with 7.5 within 0.4 %. With
  1.9 it saws by up to 8 % and the solution snaps back at each row of elements, which is also many times slower. Use at least 4, and look at the
  convergence.
- On coarser meshes the force could also depend on the load steps. In a 14 mm DCB with N = 90 MPa and G_Ic = 150 N/m, about 1.4 elements of 1 mm
  per cohesive zone, the last force was 12.9 N in 6 steps and 28.6 N in 24 and in 72 before the increments were checked: the solution had moved to
  another equilibrium. The checks do not replace a finer mesh. A step can also stop: with G_IIc = 300 N/m such a DCB ends in a
  `CohesiveConvergenceError` at an opening of about 0.27 mm, where Newton's method does not converge with two points softening together. A path taken
  in a single load step can stop too: in a short DCB that separates as soon as it softens, even 1/1024 of the step may not balance within 2 %. An
  independent review saw this in 2 of 191 random 2D models. Divide the path into two or more load steps; both then finish.
- D5 as registered compares the mean over a strip of the interface with the reference at a point, which overstates the bow near the free edge.
  Compared strip by strip (post hoc) the front follows the reference within 0.03 mm over the whole half width, and the ratio is 1.07 to
  1.09 on mesh B.
- The peak load lies 8–9 % below the critical load because the cohesive zone forms before the crack grows.
- E1 and E4 fail by a little, and most of it comes from the large steps before the crack grows (to 0.6 mm in the DCB, to 100 µm in the
  ENF): 0.36 of the 0.43 % in the DCB, 0.33 of the 0.53 % in the ENF, 0.54 of the 0.61 % in E4. These steps already damage the interface, and
  the first one loses all it dissipates, because the trapezoidal work from the origin equals the strain energy. Small steps up to 0.3 mm with
  the others unchanged (run after the verdict) bring the DCB to 0.17 % and E4 to 0.31 %. Halving only the later steps leaves this share.
  Begin with a step that stays elastic and take small steps until the crack grows when you need the work.
- E3 falls with the step because its mixity changes along the path. With the dissipated energy taken at the end mixity alone it would read 3.7,
  1.9 and 1.0 %.
- The compliance of the undamaged beam, measured afterwards at a first step of 0.02 mm, is 2.6 % below the reference on mesh A, beyond what D1 asked
  for: one element through an arm is too stiff for the initial slope. In the ENF at 1 µm it is 0.8 % below.

### Size and time

Linux, one BLAS thread each, several runs at once on four cores, so the times are upper bounds. The dissipation-controlled substeps are in brackets.

| Run | Unknowns | Load steps | Newton iterations, factorizations | Time | Memory |
|---|---|---|---|---|---|
| DCB, mesh C | 4,410 | 24 (43) | 263, 3,750 | 223 s | 0.1 GB |
| DCB, mesh A | 11,286 | 24 (0) | 128, 306 | 179 s | 0.2 GB |
| DCB, mesh A, steps of 0.2 mm | 11,286 | 8 (0) | 62, 62 | 45 s | 0.2 GB |
| DCB, mesh A, ν = 0 | 11,286 | 24 (79) | 287, 4,233 | 22 min | 0.2 GB |
| ENF, mesh A | 15,642 | 24 (0) | 315, 645 | 10 min | 0.3 GB |
| DCB, mesh B | 63,630 | 24 (0) | 148, 148 | 27 min | 1.1 GB |

Large load steps cost nothing in accuracy of the load here (T1) and save time. Snap-backs cost the most: each tries many substeps that do not converge.

T2 (registered: reusing a factorization must leave load and damage within 1e-8) was measured and not adopted. GMRES preconditioned by an
earlier factorization needed 54 factorizations instead of 148 on mesh B and 17 min instead of 27, but 1.8 GB instead of 1.1, and changed the
damage by up to 2.6e-8 (registered, not met); on mesh A it saved no time.

## Limits

- Straight-sided ten-node tetrahedra, isotropic linear elastic regions, small displacements and rotations.
- One pair of tags per call, matching triangle to triangle.
- Resolve the cohesive zone with at least four elements along the direction of growth, and check the convergence. On coarser meshes the force
  saws and a step can stop; the warning starts only below about two by its own count, which was 0.6 to 0.75 of the formula's in the DCB runs.
- That count is too low where elements are long across the width and the front runs obliquely to them, because it then measures part of
  their length: a warning there can come from a mesh that is fine enough in the direction of growth.
- `external_work` is a trapezoidal sum over the substeps: begin with a step without damage, take small steps where the force changes, and a step at the earlier maximum
  when reloading.
- A direct solver factors the whole model in every Newton iteration, so time and memory grow fast with the model.
- No friction on closed faces, no rate effects, fatigue, thermal or moisture loads, and no nonzero prescribed displacements.
- NumPy values only (no JAX or PyTorch derivatives).
