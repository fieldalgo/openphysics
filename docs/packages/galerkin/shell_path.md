# Shells with large deflection, through buckling

**English** | [한국어](../../locales/ko/pages/packages/galerkin/shell_path.md)

`galerkin.shell_path` follows a laminated or isotropic shell as its load grows, with large displacements and
rotations: past limit points, and along the buckled shape of a panel that still carries load. It is elastic. It uses the
elements, plies and supports of the [linear shells](shell.md).

```python
import numpy as np
from galerkin.laminated_plate import IsotropicPly
from galerkin.mesh import parametric_shell_mesh
from galerkin.plate_shell_buckling import solve_laminated_shell_buckling
from galerkin.shell_path import imperfect_mesh, solve_laminated_shell_path

# a square plate, simply supported, pushed together by one edge
plate = parametric_shell_mesh(lambda p: np.stack([p[:, 0], p[:, 1], 0 * p[:, 0]], 1),
                              u_range=(0, 0.2), v_range=(0, 0.2), nx=8, ny=8)
common = dict(layers=[IsotropicPly(thickness=2e-3, youngs_modulus=70e9, poisson_ratio=0.3)], material_axis=(1.0, 0, 0),
              held={"left": ("ux", "uz", "rx"), "right": ("uz", "rx"), "bottom": ("uz", "ry"), "top": ("uz", "ry")},
              held_vertices={0: ("uy",)})
mode = solve_laminated_shell_buckling(plate, membrane_force_per_width=np.diag([-1e4, 0, 0]), **common)

bent = imperfect_mesh(plate, displacement=mode.buckling_displacement[0], imperfection_amplitude=2e-6)
path = solve_laminated_shell_path(bent, prescribed={"right": {"ux": -2e-4}}, **common)
path.load_factor                         # (S,) of the prescribed 0.2 mm
path.support_force["left"][:, 0]         # (S,) N: it goes on rising after buckling, 0.4 times as fast
path.negative_eigenvalue_count           # (S,) 0: every state is stable
```

## Read the stability first

An equilibrium that is calculated is not always one that a real shell can stay in. Every state therefore carries
`negative_eigenvalue_count`:

- **0**: stable. Under `prescribed` values it means: as long as those values are held. The same shell under the **load** that they
  need may already have snapped, so a 0 there says nothing about its strength. A falling `support_force` is the sign of it.
- **1 or more**: a real shell has left the path before. A higher load on it is **not a strength**. The function warns,
  `unstable_from` gives the load factor, and `highest_stable_load_factor` the largest load factor before it.

**A step can also jump to another stable branch**, and then no state is unstable. `unsure_steps` lists such steps, with a warning, and
`highest_stable_load_factor` counts only what comes before the first of them.

`critical_points` lists every change of that number: a `"limit"` (the load turns), a `"bifurcation"` (another shape
branches off), or `"both"`. With given `load_factors` the load cannot turn, so it says `"limit or bifurcation"`. `temperature_critical_points` lists those that the shell passes while it comes to its temperatures,
before any load; their load factors are fractions of the temperatures. A real shell has snapped there, and the function warns.

**A perfect shape does not buckle by itself.** A flat plate under a perfect push stays flat in the calculation, on an
unstable path, and the function says so. Give the shell a small imperfection to follow the buckled shape: `imperfect_mesh`
moves the vertices along a [buckling mode](plate_shell_buckling.md). A symmetric quarter model leaves out the modes that
break its symmetry: the whole roof in the table below becomes unstable at 516 N, its quarter model only at about 570 N.

## Inputs

Plies, supports, loads and temperatures are those of [`solve_laminated_shell`](shell.md). One `IsotropicPly` is an
isotropic shell.

| Keyword | Meaning |
|---|---|
| `force`, `traction`, `gauge_pressure` | grow with the load factor; they keep their direction and act on the undeformed area |
| `pressure_load` | must be `"fixed_direction"` with a `gauge_pressure`: a pressure that follows the surface is not modelled |
| `prescribed` | instead of loads: values that grow with the load factor |
| `temperature_change`, `temperature_gradient` | act in full from the start; the shell is brought to them first, along a path of its own |
| `held` | a rotation component is one of the total rotation vector |
| `first_load_factor_step` | load factor of the first step; default 0.05. A `largest_step` that you give bounds this step too |
| `largest_step` | m, root mean square displacement; default: the thickness, or 1/200 of the shell's size if that is more |
| `stop_load_factor`, `stop_displacement`, `step_limit` | where the path ends: 1; none, or (vertex, `"ux"` \| `"uy"` \| `"uz"`, m); 200 steps |
| `load_factors` | instead of the arc length: these load factors, without the four entries above. This cannot pass a limit point. Give several: with one value a shell that is pushed by `prescribed` can snap and recover between two states unseen |
| `on_state` | a callable, called as `on_state(index, load_factor)` after each converged state is kept, to show progress. `None` goes on; a non-empty `str` ends the path there with `end` `"caller"`; on the last state it is ignored. The path is the same with or without it |

## Results

`load_factor` (S,), `displacement` and `rotation` (S, N + E, 3) at the vertices, then at the midpoints of `edges`;
`membrane_force_per_width`, `moment_per_width` and `shear_force_per_width` (S, T, 3 or 2) at the centroids, in each
facet's **turned** frame; `support_force` and `support_moment` {tag: (S, 3)}, on the deformed shell and about the origin;
A support reports forces only along the components that it holds.
`strain_energy` (S,). With `prescribed` values, `prescribed_value_work` (S,) is the work of moving them per unit of the load
factor, and `prescribed_value_stiffness` (S,) its slope: where that is negative, a shell pushed by a force has snapped. `end` and `end_reason` say why the path stopped; an early end keeps all states and warns.

`largest_strain` and `largest_facet_rotation` (S,) show how far the theory is stretched. The function warns above 2 %
strain and above 0.1 rad between a point and its facet (refine the mesh there), and refuses 0.5 rad and a total rotation
of 3 rad.

## Method

**Kinematics.** Each facet carries the linear element of the [static solver](shell.md) in a frame that moves with its
three vertices (corotational): only what is left after that motion strains it. Strains must stay small; displacements and
rotations may be large. The unknowns are the displacement and the total rotation vector of each point, so the shell has
an energy that is a function of them, and the stiffness is its second derivative: symmetric at every state. A midpoint
moves from the middle of its two vertices only by two shifts within the plane of its edge, and that plane turns with the edge.
So it stays on the chord along its normal at any rotation. A support that holds displacement components holds the shifts
that would move one of them in the undeformed shape, which are the constraints of the static solver.

A cheaper form, the linear element plus the quadratic part of the membrane strain, was not taken: with it a buckled strut
loses load where the real one gains (1 − 3a²/8 against 1 + a²/8 of the buckling load, a the slope at its ends).

**Path.** Newton's method with arc length. A step is repeated at half its length, up to ten times, when

- it does not converge (after 14 iterations, or up to 45 while the corrections still shrink);
- its chord turns more than 0.25 rad from the path's tangent at either end, load factor included, so that it cannot turn
  back or leap over a limit point;
- it bends sharply and the state halfway does not lie between its ends;
- it passes a bifurcation: a slightly imperfect shell bends sharply there, and a long step would leave it.

The temperatures are followed in the same way, from none to all of them, before the loads. Beside a bifurcation of a symmetric
shell Newton's method may not converge for any short step; the path then steps over it to the state found behind it, and reports it.

A step that still fails the second or third test at its shortest is kept, listed in `unsure_steps` and warned of. So is a leap
past a change of stability, and a state whose negative eigenvalues could not all be counted. When the
path comes back to a state that it had left, `came_back` names both and a warning says so (the rule of the 3D frames): it
has turned back onto itself, or the equilibrium path is a closed loop. The
negative eigenvalues are counted from the pivots of the factorized stiffness.

## Validation

The criteria were registered before the code (A1 to A12). A1, A10 and A11 are not all met. The rows without a number were
registered after a review, before the repair that it led to. Tests:
`tests/galerkin/test_shell_path.py`. References marked *own* are calculated by separate scripts that use no part of the
solver.

| Case | Reference | Criterion | Result |
|---|---|---|---|
| A1 five shells at 1e-6 of their buckling load (flat, cylinder, fold, moved fold, heated; [0/90] with coupling) | the linear solver | 1e-5 | **registered, not met: displacement up to 1.3e-5, membrane force up to 3.3e-4.** The two theories differ there by so much. The difference falls in proportion to the load, to 2e-9 at loads ten thousand times smaller |
| Small loads, edges held at an angle to their normal: a plate at 7 slopes, 3 holds, with and without a held rotation; a roof | the linear solver, support forces included | 1e-5 | met: 1.7e-6 |
| A2 rigid turn and shift of a deformed fold | the same energy and turned forces | 1e-10 | met |
| A3 force and stiffness at random states turned by up to 2.2 rad | differences of energy and force | 1e-6, stiffness symmetric to 1e-10 | met: 1e-11, 1e-15 |
| A4 strip rolled into a half circle | M = D κ, the circle's chord | 1 % at 32 elements, order ≥ 1.8 | met: moment 5e-12, chord 0.04 %, order 2.0 |
| A5 clamped strip, tip force, deflection 0.7 of the length | elastica (own) | 1 % at 32 elements | met: 0.04 % |
| A6 strut past buckling, end slope 0.5 rad | elastica, 1.0320 of the buckling load | 0.5 %, and rising | met: 0.11 %, rising |
| A7 stiffness just after buckling over that before, square plate, 16 × 16 cells on a quarter wave: isotropic with straight sides free to move, with sides held; E₁/E₂ = 11.56 along the load, across it (two waves) | derived: 0.5000, 0.5185, 0.3520, 0.4627 | 2 %, falling | met: −0.18, +0.09, +0.01, −0.12 % |
| A8 isotropic plate at 5 times the buckling shortening | double series of the von Kármán equations (own) | load and deflection 1 % | met: −0.52, +0.07 % |
| A9 quarter of a hinged cylindrical roof, 6.35 mm, force in the middle, snap-through and snap-back, 16 × 16 cells | eight points of Sze, Liu and Lo (2004) as the COMSOL 6.4 tutorial quotes them | 2 % of the largest values | met: 1.1 % |
| A9 hinged shallow arch strip, 32 elements | extensible elastica (own) | limit loads 1 %, order ≥ 1.8 | met: −0.16 and −0.12 %; order 1.8 to 2.7 |
| A10 perfect plate | linear buckling load inside the reported bracket | inside | **registered, not met: bracket 1.0001 to 1.0002 of it.** Linear buckling leaves out the strain before buckling, which is of that size |
| A11 NASA plates | below | below | **registered, not met: in part**, below |
| Hinged plates held in their plane and heated: 5 square ones to 2 to 14 times the buckling temperature, imperfections of 0.01 to 1.2 of the thickness; 8 of 2 : 1 to 1.5 and 4 times, either sign; 16 cells | double series of the von Kármán equations with thermal strain (own) | the right side, 2 %, stable | met: 1.2 % |
| [0/90] plates held in the middle and cooled by 60 to 140 K, [30/−30], one ply thicker; flat and with an imperfection | a tenth of the step | the same state to 1e-5 | met: 4e-15 |
| Shallow panels between hinges, heated and cooled by 150 K, two rises | an eighth of the step | 1e-6, or a warning | met: the same state |
| Strip rolled by its ends to 1.57 and 2.5 rad each, the far edge held in `uz`, with and without `rx`, `rz` | midpoints on their chords; twice the cells | 1e-12; 0.5 % | met: 2e-16; 0.16 % |
| Fold of 2 mm plies, one edge turned by 1.5 rad, the other held in `uz` | balance of the supports; all of the turn | 1e-8; arrives | balance met, 4e-13. **Registered, not met: it stops at 0.83 to 0.88 of the turn**, with 5 % strain and 0.5 rad between a point and its facet, which the function refuses. Post hoc a fold of 0.4 mm arrives |
| A12 count of negative eigenvalues, 276 states | dense eigenvalues | equal | met |
| A12 whole hinged roof | Wardle (2008), arXiv 2509.18429: it first tips to one side, before the limit load | a bifurcation below the limit load; none in the quarter model | met: 516 N against about 570 N |
| A12 48 paths of arches and plates with default steps | a quarter and an eighth of the step | none leaves its reference without a warning | met: 39 follow; in 9 the two references differ, always after the path became unstable, and all 9 warn |
| A12 load control past a limit point | — | warned | met |

Post hoc: A7 was first run with an imperfection of 1e-3 of the thickness and gave 0.508 for 0.5000. The series alone gives
0.511 with it, so the imperfection was the cause; 1e-4 is used. The first version of A12 stepped back along its own path and
leapt over a snap-through; the rule about the chord cured both, and both are tests. The rule of `came_back` came last: it
speaks on 14 of the 48 paths, all of them unstable where it does.

An independent review of the first version found two faults that the criteria above had not looked for. The temperature was applied in one
solve, and plates with an imperfection landed on the wrong side or in another shape, without a warning. And midpoints of an edge
held in some components left their chord once the edge turned. The rows about heat, about rolled strips and about edges held at an angle
came with the repair. One case of them failed at first: the cooled [0/90] square found no equilibrium at 15 % of its
temperature, beside its bifurcation. The step over a bifurcation cured it, and the row above ran on new cases.

A second review found that `highest_stable_load_factor` could name a load reached by a jump (3000 N for an arch that snaps at 177 N),
and that a support could report forces along components it does not hold, up to 1.4 % of the largest. Both are corrected
and tested; a support's force now equals the slope of the strain energy with its movement within 1e-9.

The runs too long for the tests: `studies/shell_path_judgement.py`.

### NASA plates

Square plates pushed together between clamped edges, sides simply supported: M. P. Nemeth, *Buckling and Postbuckling Behavior
of Square Compression-Loaded Graphite-Epoxy Plates With Circular Cutouts*, NASA TP-3007, 1990
([NTRS 19900016761](https://ntrs.nasa.gov/citations/19900016761)). The report prints "Distribution Statement:
Unclassified-Unlimited"; the NTRS record gives the permission as `GOV_PUBLIC_USE_PERMITTED`. Plates without a hole, 32 × 32
cells or as many in longer cells:

| Plate | Buckling load, lb: calculated | report's analysis (criterion 2 %) | test | Stiffness after buckling, 1000 lb/in: calculated | test | After over before: calculated | test (criterion 15 %) |
|---|---|---|---|---|---|---|---|
| A1 aluminium | 1942 | 1773: **registered, not met: +9.5 %** | 1872 | 339 | 329 | 0.477 | 0.608: **registered, not met: −22 %** |
| B1 [0]₂₀ | 9148 | 9272: met, −1.3 % | 9256 | 703 | 482 | 0.346 | 0.238: **registered, not met: +45 %** |
| C1 [90]₂₀ | 2416 | 2473: **registered, not met: −2.3 %** | 2292 | 71 | 63 | 0.402 | 0.477, no criterion |
| D1 [(0/90)₅]ₛ | 6436 | 6544: met, −1.7 % | 6950 | 447 | 448 | 0.401 | 0.469: met, −14 % |
| F1 [(±45)₆]ₛ | 10747 | 10962: met, −2.0 % | 9651 | 206 | 174 | 0.551 | 0.448, no criterion |

- **A1, load.** The report's own load and shortening give E h = 647,000 lb/in, so its analysis used E = 10.0 million psi and
  not the 11.0 that it prints. With 10.0 the calculated load is 1766 lb, −0.4 %.
- **B1, ratio.** The criterion compares two different slopes. The calculated one is that at the moment of buckling. The
  report draws a straight line through the first part of the buckled branch, and the calculated branch bends down: B1's
  slope falls from 0.35 at buckling to 0.24 at 1.05 to 1.3 times the buckling load.
- **A1, ratio.** The test's stiffness *before* buckling is 24 % below E h, which no plate theory gives.

Post hoc, with a line through the calculated branch from 1.05 to 1.3 times the buckling load (the range was chosen after
seeing the tests, so this is no verdict), 16 × 16 cells:

| Stiffness after buckling, 1000 lb/in | A1 | B1 | C1 | D1 | F1 |
|---|---|---|---|---|---|
| calculated | 317 | 495 | 64 | 408 | 189 |
| test | 329 | 482 | 63 | 448 | 174 |
| difference | −4 % | +3 % | +2 % | −9 % | +9 % |

**What the model assumes and the test may not have had.** The plates have no stiffeners. The loaded edges are clamped and stay
straight; the sides rest on knife edges, free to turn and to pull in, at the 9.5 in between the supports (the plates were
10 in wide). The shape is flat but for 1e-4 of the thickness; the report gives no measured shape. Post hoc, how much these
matter for the slope at buckling and just after: hinged loaded edges lower A1's buckling load by 40 % and its slope by 14 %;
sides that cannot pull in lower the load by 20 % and change the slope by 5 %; an imperfection of 5 % of the thickness changes
the slopes of the table by 2 to 7 %.

- **C1, load.** The mesh: post hoc 2442 lb with 72 × 24 cells and 2451 lb with 96 × 32, −0.9 %.
- The report gives no strengths, so its failure loads are not compared.

## Limits

- **Elastic.** No failure and no damage: compare the ply stresses of a state with strengths yourself. The
  [crack band](laminate_crack_band.md) works at small displacements only.
- **The continuity test is a sign, not a proof.** A step from one stable branch to another that passes it stays unseen.
  Repeat a path with a smaller `largest_step`, and compare its end.
- A path can run in a closed loop: the whole roof of the validation does so between 349 and 436 N once it has tipped over. It is
  unstable there; `came_back` tells it, and the path ends at `step_limit`.
- No branch switching: use an imperfection.
- Loads keep their direction; no following pressure and no applied moments.
- Small strain; the thickness does not change; no contact.
- **Strongly orthotropic plates need elements that are longer in the stiff direction.** The buckling load of a [0]₂₀ plate
  came out 26 % low with 8 × 8 cells and 1 % low with 16 × 64.
- Static. JAX and PyTorch values are refused.
