# Phase-field brittle fracture of 3D bodies

`galerkin.phase_field_fracture3d.solve_phase_field_fracture_3d` follows quasi-static brittle fracture in a 3D P1
tetrahedral body where the crack path is not given in advance: the 3D counterpart of
[phase-field fracture of planar bodies](phase_field_fracture2d.md). A damage field d (0 intact, 1 broken) and the
displacement are a stationary point of the regularised Griffith energy, reached by alternate minimisation along a
sequence of load factors (a stationary point, not necessarily a minimum: see Limits). Small strain, one isotropic
linear elastic material. As a document: [`mechanics.phase_field_fracture3d`](../simcase/mechanics_phase_field_fracture3d.md).

## Functional

E(u, d) = ∫ [g(d) ψ⁺(ε) + ψ⁻(ε)] dV + (Gc/c_w) ∫ [w(d)/l + l |∇d|²] dV − W(u), g(d) = (1 − d)² + k.

- AT2: w = d², c_w = 2. AT1: w = d, c_w = 8/3 (an elastic stage below the uniform strength).
- ∫ (1 − d)² ψ⁺ over a tetrahedron is exact for P1 damage: ψ⁺ V (Σ aᵢ² + (Σ aᵢ)²)/20, a = 1 − d at the four nodes.
- Splits (`split`): `"none"`; `"volumetric-deviatoric"`, ψ⁺ = K⟨tr ε⟩₊²/2 + μ|dev ε|², ψ⁻ = K⟨tr ε⟩₋²/2;
  `"spectral"`, ψ⁺ = λ⟨tr ε⟩₊²/2 + μ Σ⟨εᵢ⟩₊² over the three principal strains (batched `numpy.linalg.eigh`). The
  spectral tangent is the derivative of ε⁺ = Q diag(⟨λ⟩₊) Qᵀ by the divided differences of the eigenvalues; two
  eigenvalues within 1e-8 of the element's largest |λ| take the limit H at their mean, H = 1 for λ > 0, 0 for
  λ < 0 and 1/2 at an eigenvalue exactly on its kink (λ = 0, and zero strain), where ε⁺ has no derivative: 1/2
  keeps the tangent between the two one-sided derivatives in every direction (T3).
- Irreversibility: the bound d_n ≥ d_(n−1) at every node (and d ≤ 1). The damage subproblem at fixed u is the
  convex QP of the planar engine, solved by the same primal–dual active set with the hysteresis band 1e-12, the
  interior-point start and the KKT check 1e-10.

## Algorithm and linear solves

Per load factor, from the previous converged (u, d), alternate minimisation: u at fixed d by Newton's method with
energy backtracking, d at fixed u by the QP, until the largest damage change is at most `damage_tolerance` and the
energy decrease of the iteration is at most `energy_tolerance` of the energy (the planar stopping rule and limit).
Every half-step must not raise E beyond 1e-12 of E or 16 machine epsilons of the absolute energy terms.
The strain of a tetrahedron is computed from its displacements less their element mean, and Newton also stops at
the rounding floor of the force, which counts the stresses and |B| |u − ū_e| (|λ| + 2μ): a large rigid motion
converges, and a thin element is not held to more digits than its strain carries.

The displacement systems:
- **direct** (SuperLU, symmetric ordering) up to `DIRECT_LIMIT` = 60,000 free displacement unknowns (`"auto"`),
  refused above `DIRECT_FORCED_LIMIT` = 120,000 when forced (`linear_solver="direct"`);
- **AMG-CG** above it (`"auto"`) or when asked (`"amg-cg"`): conjugate gradients with galerkin's smoothed-aggregation
  AMG for elasticity (rigid-body modes, PyAMG, `galerkin[amg]`), run to the Newton tolerance of the step and
  accepted only at a backward error ‖Kx − b‖ ≤ 1e-12 (‖K‖ ‖x‖ + ‖b‖), ‖K‖ the largest absolute row sum. A solve that
  is not accepted after three corrections raises `PhaseFieldConvergenceError`; there is no fallback to the direct
  solver (its factor can exhaust memory).

## Inputs and refusals

- `prescribed_displacement` {(node or boundary tag, component 0, 1 or 2): m} and `traction` {tagged face: (3,) Pa}
  are multiplied by each load factor. `prescribed_damage` {node or tag: value} is held from the start;
  `initial_damage` (N,) starts the damage, which then only grows.
- Refused before the solve (ValueError): more than `MAX_TETS` = 600,000 tetrahedra or `MAX_FREE_DOFS` = 300,000
  free displacement unknowns; saved histories (load factors × nodes × 7 × 8 bytes) above `HISTORY_LIMIT_BYTES` =
  2 GiB; a forced direct solve above 120,000 unknowns; no tetrahedron with a longest edge of at most l/2; a node in
  no tetrahedron; a part of the body free to move rigidly (the six rigid motions of every connected part must be
  held, a rank test); the value checks of the planar engine (l, Gc, k, model, split, damage values, a
  `prescribed_damage` below `initial_damage`, tolerances, `damage_tolerance` ≤ 1, the iteration limit).
- `PhaseFieldResolutionWarning` after a step that leaves a damaged tetrahedron (d ≥ 0.5 at a node) longer than l/2,
  and after a step in which any tetrahedron whose driving force (1 − d̄) ψ⁺ is at least `DRIVING_SHARE` = 0.5 of the
  largest is longer than l/2 (the planar rule: a crack starting from a coarse tip carries a larger load, before any
  damage reaches 0.5; a notched slab warns with tip cells of 2 l and l, not of l/4); the message names both
  conditions and says to refine "where the crack starts and runs" (with fine flanks and coarse tip cells only the
  flanks carry the largest driving force, and the damaged-cell condition fires instead);
- The resolution and load-step warnings are emitted once per run, also when the run stops: each lists the load
  factors it occurred at (attributes `step_indices` and `load_factors`) and every distinct message once with the
  first load factor it appeared at (the planar `_flush_step_warnings`).
- `PhaseFieldLoadStepWarning` (the planar class) after a step that grows the crack area, the volume of the
  tetrahedra with mean d ≥ 0.5 over the band width (2 l ln 2 for AT2, 4 l (1 − 1/√2) for AT1; diffuse AT2 damage
  below 0.5 does not count: an intact cube of 10 l strained uniformly to 0.75 of its peak, AT2 damage 0.16, grows
  none), by more than 2 l × min(2 l, the body's smallest extent) (`JUMP_LENGTH` = 2 of the planar module: a front
  of 2 l, or one as short as a thin body is thick, advancing 2 l; the engine does not measure the front's length)
  while raising the load factor by more than `JUMP_LOAD` = 10 % of its size; the first step counts from the damage
  relaxed at zero load. A seeded bar of section 3 l × 2 l broken in one step warns; the same bar loaded in 40 steps
  ends with 5.25 l² Gc of fracture energy against 6.54 l² Gc in one step. In a slab l/4 thick with an edge crack
  of 2 l, one step from 1 to 20 times its load spreads d ≥ 0.9 to 1.9 l off the crack plane and grows about
  2 l², below (2 l)² but above the 0.5 l² of its thickness, and warns. A break is unstable, so a crack that jumps
  through a section warns in any step;
- `UserWarning` when l is more than `LENGTH_SCALE_WARNING` = 0.25 (the planar value) of the body's middle extent:
  a crack across an extent H keeps about tanh(H/(2 l)) of Gc (AT2), and a crack spans the two other extents. A
  3D strip 8 l × H × l/4 with a held crack along its middle gives 1.003, 0.967, 0.765, 0.464, 0.245 and 0.124 Gc at
  l/H = 0.1, 0.25, 0.5, 1, 2 and 4 (tanh(H/(2 l)) 1.000, 0.964, 0.762, 0.462, 0.245, 0.124), and warns from
  l/H = 0.5. The smallest extent is often the thickness along a crack front (the thin T1 prism, which no crack
  crosses), so it is not used; a crack across the smallest extent is not warned: a thin plate split in its own
  plane, or a strip whose extent across the crack H is its thinnest, keeps 0.762 Gc at H = 2 l and 0.463 Gc at
  H = l without a warning. The rule allows them so as not to warn on every thin prism and plate cracked through
  its thickness; where a crack runs across the thinnest extent, compare with the tanh(H/(2 l)) above. Bodies whose middle extent is
  below 4 l, such as the homogeneous bars, warn; also a unit slip. A `UserWarning` also when ν is above
  `POISSON_LOCKING_WARNING` = 0.49: P1 tetrahedra lock as ν approaches 1/2, so the displacements and the energy
  release rate come out too small.
- `PhaseFieldStrengthWarning` when the mean largest principal stress of the tetrahedra before their peak (every
  node's damage below `STRENGTH_DAMAGE`: 0.01 for AT1, which has an elastic stage, and 1/4 for AT2, the damage of a
  homogeneous bar at its peak stress, since AT2 damages from zero load) exceeds 0.8 of
  `uniform_strength` (AT1 √(3 E Gc/(8 l)), AT2 (9/16) √(E Gc/(3 l)), the peak stress of a homogeneous uniaxial bar):
  the load may be governed by strength rather than by a crack's toughness. `result.uniform_strength` reports it.
- `PhaseFieldConvergenceError` (the planar class): the staggered limit, an active-set cycle, a KKT residual, an
  unaccepted AMG-CG solve, or a converged step under a traction that has separated: the residual stiffness carries
  more than half of the strain energy, k Σ vol ψ⁺ / Σ vol (g ψ⁺ + ψ⁻) > 0.5 (`SEPARATION_SHARE`, the planar rule),
  so k alone carries the load. A closed through crack in compression with either split (the reaction equals the
  traction to 1e-9) and a crack mouth on the loaded face converge; a through crack under a small tension traction
  and a uniform bar past its peak stop. Each piece cut off by broken nodes (d ≥ 0.99, `pieces_held_by_broken_nodes`
  of the planar module on the tetrahedra) whose prescribed components do not hold all six of its rigid motions (the
  rank test of the supports: a piece on a symmetry plane, held in one component, can still slide), on whose free
  rigid motions the traction does work (relative 1e-9; a piece on rollers loaded across them is held), and that
  carries the traction is checked by
  itself with the same share over the energy of the piece and its band, so a loose piece stops even when a
  prescribed load stores more energy elsewhere. With k = 0 the share is that of k = 1e-6, so a crack pressed shut
  converges (spectral: the reaction equals the traction to 1e-6); when the displacement solve fails first, a
  cut-off piece is named instead of the Newton iterations. With k = 0 an exactly singular
  displacement matrix (a node whose tetrahedra are all broken) raises `PhaseFieldConvergenceError` naming
  `residual_stiffness`, with the converged steps kept. Without a traction nothing is checked (a crack opened by a prescribed displacement and a
  large rigid motion converge).

## Validation

Registered on 2026-12-23 before the code, with three amendments (answers to the open questions and the planar
review's fixes; T1, T3, T5 and the solver acceptance; the hysteresis band and the separation check under a
traction, judged by the planar strain-energy share rule). Tests:
`tests/galerkin/test_phase_field_fracture3d.py`, `test_phase_field_fracture3d_planes.py`,
`test_crosscheck_skfem_phase_field_fracture3d.py`; long cases: `studies/phase_field_fracture3d_gates.py`.

E = 210 GPa, ν = 0.3, Gc = 2.7 kN/m unless stated; meshes are Kuhn boxes (six tetrahedra per cell) or one-layer
prisms extruded from planar meshes. The 1e-6 checks of T1 use damage_tolerance 1e-9 and energy_tolerance 1e-13
(amendment 2). Measured on 2026-12-23 (Linux, one thread). "Post hoc" marks what was decided after registration.

| | Check | Criterion | Measured | |
|---|---|---|---|---|
| T1 | thin prism (t = 1e-3 h_min, uz = 0 at every node) against the planar engine in plane strain: a 40 × 40 plate with interior nodes moved by ±2 %, an edge crack to x = 0.3, l = 0.1; AT1 and AT2 with the splits none and spectral; two steps before the onset and three after | reaction and energies per thickness ≤ 1e-6 relative, damage on both layers ≤ 1e-6, staggered iterations ±2 | before the onset, all four cases: ≤ 1.9e-7 relative, damage ≤ 1.0e-6 (9.97e-7 AT2 spectral). After it: AT2 spectral 2.4e-7, damage 9.3e-7; AT2 none 3.5e-6; AT1 none 1.0e-4, damage 2.4e-6; AT1 spectral 8.1e-5, damage 1.8e-6. As the plate breaks the reaction falls by two to three orders (AT1 breaks along the held bottom edge) and its relative difference grows. The 3D solves stop 1 to 35 staggered iterations earlier | met before the onset and on the whole path for AT2 spectral; **registered, not met** after the onset for AT2 none, AT1 none and AT1 spectral, and for the iteration counts |
| T2 | homogeneous bar (ν = 0, L = l/2, side rollers) against the AT1 and AT2 closed forms: loading to 4 ε_c, unloading to 0, reloading to 4.5 ε_c; held, reloaded and reversed paths of the planar review | stress and damage ≤ 1e-8; damage uniform to 1e-10; AT1 d = 0 below ε_c; held paths keep the first step's damage | stress 2.7e-13, damage 4.1e-14, uniform to 2.1e-15, AT1 d exactly 0 below ε_c; held, reloaded and reversed paths within 8.1e-15 of 1/2 (AT2) and 5/8 (AT1) | met |
| T3 | splits: (a) stress and tangent against central differences (26,000 random strains with nearly equal eigenvalues at gaps 1e-4, 1e-8, 1e-12; the registration asked for 1e5); at the kinks the one-sided limits; (b) equitriaxial compression to 10 ε_c; (c) uniaxial-strain compression; (d) no split; (e) the plane-strain state against the planar `energy_density` | (a) 1e-5 away from the kinks, symmetric and between the one-sided differences at them (amendment 2); (b) d ≤ 1e-12 with both splits; (c) spectral d ≤ 1e-12; (d) compression equals tension to 1e-10; (e) 1e-12 | (a) within 1e-5 of the largest stress and tangent away from the kinks, between the one-sided differences at them (at worst 0.27 of the slack 1e-6), with H = 1/2 at a kink; (b) and (c) d exactly 0; (c) measured only, volumetric–deviatoric: d = 0.98 (AT1), 0.94 (AT2), the deviatoric part is degraded; (d) within 1e-10; (e) 2.8e-16 (energies), 3.0e-16 (stresses) | met |
| T4 | 3D toughness of an opening crack (bar 8 l × 2 l × 20 l, c = l/4, 122,880 tetrahedra, a broken element row held at d = 1, 200 steps) | reported only: Gc_eff/Gc − 1 (planar 0.1375 at c = l/4) | the registered case measures no crack growth: with the row held broken, the fracture energy is that of the held row at every load (Gc_eff/Gc − 1 = 0.1275 AT2, 0.0957 AT1 on the same section, unchanged over 60 steps); replaced by amendment 4 (post hoc): a bar 2 l × l/2 × 10 l (3,840 tetrahedra, c = l/4), one node layer seeded at initial damage 0.9 that breaks under the load (peak 70–75 N, last reaction 0.3–0.4 % of it), 60 steps: Gc_eff/Gc − 1 = 0.149 (AT2), 0.116 (AT1), against the planar 0.1375 and 0.1054; AT1 gives 0.116 to 0.117 for seeds 0.5, 0.9 and 1; AT2 gives 0.225 with seed 0.5, whose higher peak (221 N) damages the whole bar first (`studies/phase_field_fracture3d_gates.py t4 --model AT2`, 30 s) | **registered, not met** (the registered case measures no crack growth; replaced by amendment 4, reported: 1.149 and 1.116 Gc) |
| T5 | penny-shaped crack, 1/8 model, l/a = 0.1, against the compliance of the same body | run only at or below 50,000 tetrahedra (amendment 2); AT1 within 10 % | the structured (r, θ, z) mesh with h = l/4 on a ≤ r ≤ a + 3 l, 0 ≤ z ≤ 2 l and the angular spacing that keeps the longest edge at l/2 has 226,560 tetrahedra (`studies/phase_field_fracture3d_gates.py t5mesh`); not run | **registered, not met** (mesh above the limit; no verdict on the load) |
| T5, post hoc | amendment 5 (post hoc, above the 50,000 limit of amendment 2): AT1, l/a = 0.2, 1/8 of a cylinder of radius and height 2 a on the same (r, θ, z) rule, 72,900 tetrahedra (74,520 before the axis cells collapse), 38,684 free unknowns (direct) | the reference σ_c (compliance of the sharp crack on the same mesh mapped to a (1 ± 0.02), Gc_eff = 1.116 Gc from T4 amendment 4) within 3 % of Sneddon; then onset between 0.9 and 1.1 σ_c | reference σ_c = 0.682 GPa, 0.923 of Sneddon's 0.739 GPa: the body of 2 a is too small for the infinite-body value (the same rule gives 0.980 at 4 a, 93,636 tetrahedra, and 0.983 at 6 a); the probes were not run (`studies/phase_field_fracture3d_gates.py t5ref`, 11 s) | not decidable (post hoc, above the 50,000 limit of amendment 2) |
| T5, post hoc, 4 a | amendment 6 (post hoc, above the 50,000 limit of amendment 2): the same case and rule in a cylinder of radius and height 4 a, 93,636 tetrahedra, 49,364 free unknowns (direct), one load step per probe, a 12-hour limit per probe | the reference within 3 % of Sneddon; no onset (front past a + 2 l) at 0.9 σ_c and onset at 1.1 σ_c | reference σ_c = 0.724 GPa, 0.979 of Sneddon (14 s). Every probe started and broke the body through in its one step: at 0.9 σ_c the front was at 2.59 a after 45 staggered iterations and at 4 a (the outer radius) when the step converged after 52 (1,361 s); 1.1 σ_c: 20 iterations; 1.0 σ_c (run as the rule asks): 28. The top stress after each step is the residual stiffness's (1.2, 0.7 and 0.9 MPa), so the onset stress is below 0.9 σ_c but not measured; the crack also ran into the coarse cells outside the refined ring (the resolution warning of every probe) (`studies/phase_field_fracture3d_gates.py t5probes --outer 4`, 4,179 s) | **registered, not met** (post hoc, above the 50,000 limit of amendment 2): the crack starts below 0.9 σ_c |
| T6 | independent scikit-fem 12.0.2 implementation (stored values; its own splits, Newton and L-BFGS-B bounds; damage change 1e-9): the T2 bars and a notched block (2,880 tetrahedra, AT2, spectral, k = 1e-6, 10 steps) | damage ≤ 1e-5, reactions and energies ≤ 1e-6 | bars: reaction 5.9e-9 (AT2), 9.0e-10 (AT1); damage 2.0e-9, 1.1e-9. Notched block: reaction 1.8e-9, strain energy 1.5e-9, fracture energy 4.3e-10, damage 3.3e-8 (the generator took 4,473 s, galerkin 10 s) | met |
| T7 | energy: (a) every half-step; (b) balance in stable growth; (c) brutal jumps | (a) no increase beyond 1e-12; (b) ≤ 0.02 W; (c) measured | (a) no increase in any run (it would raise); (b) the notched block of T6: at most 1.2e-3 W (post hoc case); the registered growth of T4 and T5: T4 measures no growth, its amendment-4 bar breaks unstably, and T5 was not run; (c) not measured | (a) met; (b) not decidable for the registered cases |
| T8 | resolution and size | (a) refuse every longest edge > l/2; (b) warn on a damaged coarse tetrahedron, `resolution` > 0.5; (c) no warning in the runs of T1–T6; (d) the size, history and memory refusals come before the solve | (a) refused (longest edges √3 l); (b) warned, resolution above 0.5; (c) the test files turn the warning into an error; (d) refused with lowered limits before any assembly | met |
| T9 | direct against AMG-CG: a bar (1,536 tetrahedra) and the T1 prism (before the onset) | energy-norm difference ≤ 1e-8; displacement and damage ≤ 1e-8 outside d > 0.95; staggered iterations ±1 | within the criteria in both (the prism test takes 474 s) | met |
| T10 | eleven error injections | each caught by a test | all eleven caught by the CI selection: I1 (no bound) 21 failures, I2 (AT1 c_w = 2) 5, I3 (ψ⁻ degraded) 14, I4 (one staggered iteration) 4, I5 (no resolution check) 1, I6 (g = 1 − d) 15, I7 (reaction sign in the work) 2, I8 (no l in the gradient term) 2, I9 (eigenvectors reversed in ε⁺) 3, I10 (tetrahedron integral over 12) 5, I11 (AMG-CG without the backward-error check, rtol 1e-4) 1 | met |
| T11 | OpenBLAS Haswell and SkylakeX, one thread, and Haswell with `NPY_DISABLE_CPU_FEATURES="AVX512_SPR AVX512_ICL X86_V4"` | the CI selection passes in each | 86 passed in each | met |
| cost | the default selection of this engine's tests | ≤ 60 s; tests above 30 s marked slow | 34–64 s for 85 tests, 55–63 s for 86 after the closing and locking rule (one core shared with other jobs); 59 s for 88 after the open-crack check (one thread, alone); 34 s for 82 since 2026-12-24 (one thread), when T1 before the onset on the 1 × 1 plate moved to slow and the default run checks it, with the same 1e-6, on the plate scaled to 0.5 × 0.5 (the same cells, l and mean strain), and six cases whose sibling cases or tests stay moved too (the long uniform bar, the large rigid motion, the spectral closed through crack, the spectral crack pressed shut at k = 0, the crack broken through and unloaded, one short crack front); 23 slow tests about 15 min; after amendment 4b (2026-12-25) 81 tests in 32 s, the four it adds 9.5 s (one thread, beside other jobs), one of the 81 failing (the test slab, see the open-crack rule) | met |

Post hoc notes:

- The strain of an element is computed from its displacements less their element mean (B maps a translation to
  zero), and the Newton floor counts the rounding |B| |u − ū_e| (|λ| + 2μ). With |B| |u| the floor of the thin T1
  prism, whose z-derivatives are 1/t, rose a thousandfold and stopped Newton early: T1 before the onset read
  1.3e-6 and damage 9.4e-6. The large rigid shift still converges.
- The separation check under a traction is the planar strain-energy share rule. Amendment 3 had registered a
  topological check (broken nodes cutting a loaded part from its supports); in the planar engine it stopped a
  closed crack in compression and a crack mouth on a loaded edge, and the share rule replaced it there and here.
- The kinks of the spectral tangent use H = 1/2 (amendment 2 left the value open); at zero strain d ε⁺ = I/2.

## Cost and practical size

One load step below cracking of a unit cube on a uniform Kuhn mesh (bottom held, top raised by 1e-4, l = 2.5 times
the cell diagonal, AT2), one thread (Linux, OpenBLAS), measured on 2026-12-23 with
`python studies/phase_field_fracture3d_gates.py cost` (`--cells 20 32 44`, then `--cells 32 --solver direct` and
`--cells 32 --solver amg-cg --split spectral`). The memory is the peak of the process up to that case.

| Tetrahedra (nodes) | Split | Solver | Wall time | Staggered iterations | Per iteration | CG iterations of the step | Peak memory |
|---|---|---|---|---|---|---|---|
| 48,000 (9,261) | none | direct (auto) | 81.0 s | 8 | 10.1 s | – | 0.8 GB |
| 196,608 (35,937) | none | AMG-CG (auto) | 113.7 s | 6 | 19.0 s | 247 | 2.1 GB |
| 196,608 | none | direct (forced) | 1,072.9 s | 6 | 178.8 s | – | 5.0 GB |
| 196,608 | spectral | AMG-CG | 120.8 s | 4 | 30.2 s | 248 | 2.0 GB |
| 511,104 (91,125) | none | AMG-CG (auto) | 599.9 s | 5 | 120.0 s | 258 | 5.4 GB |

A step in which a crack starts takes hundreds to thousands of staggered iterations (planar G4 probes: up to 2,041),
so at 10 to 20 s per iteration such a step takes hours at 50,000 to 200,000 tetrahedra; the crack-onset step of
the registered cost table was not measured. The AMG-CG solve keeps its iteration count as the mesh grows (247 to
258); above 60,000 free unknowns the forced direct solve is 9 times slower at 197k tetrahedra and uses 2.4 times
the memory.

### Measured runs

The runs of this page, one thread (OpenBLAS, Linux, a core often shared with other runs, so the times may be
high); staggered iterations summed over the steps:

| Case | Tetrahedra | Steps (solves) | Staggered iterations | Linear solver | Wall time | Per iteration |
|---|---|---|---|---|---|---|
| T1 thin prism, AT1 none, full path | 9,600 | 5 | 189 | direct | not recorded (3D alone) | – |
| T1 thin prism, AT2 none, full path | 9,600 | 5 | 141 | direct | not recorded (3D alone) | – |
| T1 thin prism, AT1 spectral, full path | 9,600 | 5 | 193 | direct | not recorded (3D alone) | – |
| T1 thin prism, AT2 spectral, full path | 9,600 | 5 | 153 | direct | not recorded (3D alone) | – |
| T4 amendment 4, AT2, seed 0.9 | 3,840 | 60 | not recorded (largest step 67) | direct | 29.5 s | – |
| T4 amendment 4, AT1, seed 0.9 | 3,840 | 60 | not recorded (largest step 79) | direct | 33.4 s | – |
| T6 notched block against scikit-fem, AT2 spectral | 2,880 | 10 | 69 | direct | 10.4 s (the test, with its zero-load solve) | – |
| cost: unit cube below cracking, none | 48,000 | 1 | 8 | direct | 81.0 s | 10.1 s |
| cost: the same | 196,608 | 1 | 6 | AMG-CG | 113.7 s | 19.0 s |
| cost: the same, direct forced | 196,608 | 1 | 6 | direct | 1,072.9 s | 178.8 s |
| cost: the same, spectral | 196,608 | 1 | 4 | AMG-CG | 120.8 s | 30.2 s |
| cost: the same | 511,104 | 1 | 5 | AMG-CG | 599.9 s | 120.0 s |
| T5 post hoc, 2 a body: the elastic reference (three sharp-crack solves) | 72,900 | 3 elastic | – | direct | 10.7 s | – |
| T5 post hoc, 4 a body: the elastic reference | 93,636 | 3 elastic | – | direct | 14.2 s | – |
| T5 post hoc, 4 a body: timing runs at 0.9 σ_c, AT1 | 93,636 | 1 | 2 and 6 (stopped there) | direct | 150.4 s and 387.4 s | 59 s (the difference of the two) |

The time per iteration grows with the tetrahedron count and with the spectral split (see the cost table above);
the iteration count grows near a crack's onset (hundreds to thousands in one step). Estimate a run as iterations
× time per iteration from the rows nearest in size, split and solver.

## Limits

- 3D, P1 tetrahedra, small strain, quasi-static, one isotropic material; no dynamics, plasticity, cohesive or
  anisotropic toughness, thermal loads, adaptive meshing or P2; no simcase document type.
- Alternate minimisation stops at a stationary point, not necessarily a minimum; a perfectly uniform body has no
  place to localise and can stay in an unstable uniform state past its peak (a long bar pulled without a seed stays
  uniform). Seed a homogeneous body where a crack should start with `initial_damage`, for example 0.5 on the nodes
  of a cross-section.
- The external work is the trapezoidal rule over the load steps; a large first step that already grows damage
  misses part of it (planar G3): load the first step in smaller ramps.
- The staggered loop is slow at a crack's onset (hundreds to thousands of iterations, each one to several
  displacement solves): see the cost table; a practical size today is about 50,000 tetrahedra on one thread, using
  symmetry.
- A traction cannot follow a crack through the body (the separation check stops the step): prescribe a displacement.
- The split `"none"` damages in compression as in tension, and a closed crack then carries nothing;
  `"volumetric-deviatoric"` carries only the volumetric part of its contact. The closing and locking checks are the
  planar engine's ([planar page](phase_field_fracture2d.md#inputs-and-refusals)), on the broken tetrahedra (mean
  d ≥ 0.9). The rule and its constants (imported from the planar module) were set on planar cases, post hoc for 3D:
  - The band normal n of each broken tetrahedron is the principal eigenvector (largest eigenvalue) of the
    damage-gradient structure tensor Σ vol ∇d ∇dᵀ over the tetrahedra within `NORMAL_REACH` = 2 l. A tetrahedron
    with no gradient near it has no frame and is not judged.
  - A tetrahedron is closed where the undamaged normal stress s = n·(C ε)·n is negative, per tetrahedron (a mean over
    the band silenced a pressed planar oblique crack at 4 % of its reaction).
  - `PhaseFieldCrackClosureWarning` (the planar class, once per run), splits `"none"` and
    `"volumetric-deviatoric"`: the contact the split drops, Σ vol max(s²/(2M) − ψ⁻_split, 0) where closed
    (M = λ + 2μ, ψ⁻_split = 0 for "none"), is at least `CLOSURE_LOSS` = 0.01 of the strain energy within
    `CLOSURE_REACH` = 3 l of a connected piece of broken tetrahedra (sharing a node). The warning says "pressed
    shut or sheared": where the band is pressed shut the reaction is too low, but with `"none"` it also comes where
    the crack is sheared, not pressed (a flat edge crack with the top moved along it, an opened and slid crack, a
    through crack slid along itself); a band that slides can trip it, and the reaction may then be right. It advises
    `"spectral"` (with `residual_stiffness` 1e-4 if its displacement solve does not converge). Spectral is itself
    5 to 27 % too stiff where a crack is open and oblique or sheared (planar), and that run warns then, as it does
    when the band locks: no split of this engine models the contact there, and the reaction is only a bound.
  - `PhaseFieldBandLockingWarning` (the planar class, once per run), every split: the undegraded kept stress σ⁻
    puts on the band a traction t = σ⁻ n that a frictionless crack cannot carry, Σ vol (t_t²/(2μ) + t_n²/(2M)) with
    only the tension of t_n counted where closed, at least `LOCKING_SHARE` = 0.01 of the same energy. The reaction
    there is too large.
  - The same warning where no crack is closed (the planar rule of amendment 4b; amendment 4, post hoc for 3D, had
    compared reactions): when every piece's contact share, Σ vol s²/(2M) over the closed broken tetrahedra, is below
    `CLOSURE_LOSS`, a step with `"volumetric-deviatoric"` or `"spectral"` makes one more displacement solve with its
    damage held, split `"none"` (an open crack's faces carry nothing) and the same k, from the converged
    displacement (the `"none"` body is built once). The check measures the energy difference at the given loads,
    D = (Π_s − Π_n) / max(E_s, E_n): Π the strain energy less the work of the traction (prescribed displacements are
    held and do no work), E the strain energy, s the run's split and n the `"none"` solve. It warns when D exceeds
    `SPLIT_STIFFNESS` = 0.05. Near 5 % this can differ from a force comparison (planar: an edge crack turned,
    l = 0.036 mm, 5.8 % by force and 4.2 % by energy, measured by an independent check). The extra solve's linear
    iterations are not counted in `linear_iterations`.
  - A step whose strain energy is at most `CLOSURE_FLOOR` = 1e-8 of the run's largest is not judged, and the
    open-crack comparison is silent when max(E_s, E_n) is at most `CLOSURE_FLOOR` of the largest E_n of the path so
    far.
  Measured on the block 1 × 1 × 0.3 mm (AT1, two broken node layers across y = 0.5 mm, the bottom clamped, the
  top prescribed), cells of 0.05 mm and l = 0.2 mm. Each value is the top reaction over the intact block's, or over
  split `"none"`'s for an open crack:

  | Case | none | volumetric-deviatoric | spectral |
  |---|---|---|---|
  | edge crack of 0.3 mm pressed 100 nm (intact 6.44 N) | 0.67, closing | 0.73, closing | 0.97 |
  | the same crack pulled open 100 nm (intact 6.58 N) | 0.67 | 0.67 | 0.68 |
  | through crack pulled 100 nm (2.6e-5 of intact), then unloaded | 1 | 1 | 1 |
  | through crack sheared 100 nm, pressed 1 nm (normal force; intact 0.073 N) | 2e-5, closing | 0.15, closing | 12.3, locking |
  | through crack opened 100 nm, slid 300 nm (normal force; none 1.7e-4 N) | 1 | 1 | −6.4e3, locking |

  Where the table names no warning, the run is silent. On the tests' coarser block (cells of 0.1 mm, l = 0.4 mm,
  above a quarter of the body) the warnings are the same, except that spectral on the pressed edge crack also warns
  locking (0.024 of the energy near the crack) at 0.92 of the intact reaction: a false alarm, since its reaction
  is below the intact one (registered, not met). Volumetric-deviatoric keeps no traction across the opened and
  slid crack here (tr ε > 0 in the open band), unlike the irregular planar mesh.

  Amendment 4b (registered 2026-12-24 with an independent check before the code or any run): the open-crack
  measure D above, in place of the norm of the node reactions over the prescribed degrees of freedom and the work of
  a traction. D on the 3D cases, with the amendment-4 norm (the number its warning gave) in brackets where it was
  measured; the box is 1 × 1 × 1 mm on 10 × 10 × 11 cells (AT2, l = 0.36 mm, k = 1e-6, the bottom held, the top's
  three components prescribed, E 210 GPa, ν 0.3, Gc 2700 N/m):

  | Case | volumetric-deviatoric | spectral | verdict |
  |---|---|---|---|
  | N1, the block above, through crack pulled open 100 nm (contact share 0) | 4.1e-8 (0.09 %), silent | 5.5e-5 (13.2 %, warned), silent | met: the false alarm is gone |
  | N1 on the tests' block (cells of 0.1 mm, l = 0.4 mm) | 6.6e-7, silent | 3.5e-4, silent | met |
  | N2, the box, an edge crack on node layers 5 and 6 where x ≤ 0.5 mm, the top moved 100 nm along z | 1.8e-4, silent | 9.2 %, warns | met |
  | N2 skew: the crack on node layers k and k + 1, k = 4 + round(2 y / 1 mm), a staircase rising 0.18 mm across y (about 10°) | 1.6e-4, silent | 9.9 %, warns | met |
  | N4, the box with a through crack on layers 5 and 6, the top moved along z by 100 nm (1 + 0.5 (2 x / 1 mm − 1)), turned about the line x = 0.5 mm in the crack plane, two steps (0.5, 1); contact share 0 at both | 2.5e-8, silent | 99.6 % at both steps, warns (the band also locks, 0.025 of the energy near the crack) | met |
  | N5, N4 without the turn (100 nm) | 1.3e-8, silent | 8.6e-5, silent | met |
  | N4h, N4 turned with no mean opening (the opening −100 to 100 nm across x), half the crack pressed shut | warns closing (17.2 of the energy near the crack) | the contact share is at least 1 %, so the comparison is not made; the closing warning skips spectral; the band-locking share warns (0.045) | reported |
  | N3, the simcase example slab (12,288 tetrahedra, edge crack 0.3 mm, top 20 nm in two steps), AT2, l = 0.36 mm | 1.7e-6 (0.06 %), silent | 1.6 % (5.3 %, warned), silent | reported |
  | the test slab (1 × 2 × 0.1 mm, 1,200 tetrahedra, three held node layers, AT2, l = 0.36 mm) | 6.9e-6, silent | 4.3 % (13.2 %, warned), silent | **registered, not met**: a true warning of amendment 4 lost; its test fails |
  | the tests' block, edge crack pulled open 100 nm | 2.1e-5, silent | 3.0 %, silent | – |
  | the tests' block, through crack sheared 100 nm and pressed 1 nm (contact share 0) | – | 100 %, warns (it also locks) | – |

  Every measured D is at least 0 (the tests assert D ≥ −1e-9 wherever the comparison is made). Under the reaction
  norm the through crack pulled open was a false alarm (both reactions 1.3e-5 of the intact block's, their top sums
  within 0.04 %, the norm differing in the lateral components where the residual stiffness's node forces differ); by
  energy the two splits agree within 5.5e-5. The spectral edge crack of the test slab, and the example slab at
  l = 0.36 mm, fall below 5 %: the energy weighs the whole body, and the stiffness spectral keeps near the crack
  counts less in it than in the reaction. The example slab on the 0.09 mm mesh (6,144 tetrahedra, spectral,
  l = 0.2 mm) pulled until it breaks (the top raised 0.2, 0.4, 0.6, 0.7, then 0.8 to 1.4 µm in 0.1 µm steps and
  1.6 µm; the top force 1.06 N at 0.7 µm, 0.051 N at 0.8 µm): before the break D is 0.8 to 2.3 %, silent (the
  reaction norm warned at 0.6 µm, 7 %); at every step after it D is 6.2 % rising to 50 %, and it warns, which is
  right, since a separated body should carry nothing (the norm warned at the 3 steps after it). The extra solve is the same one as before, and its cost did not change (0.37 to 0.52 s per judged step on
  the 12,288-tetrahedron example, 1 to 5 % of the step's solve, measured for amendment 4, one thread, alone).

  A crack that opens a little and then slides is not modelled faithfully by any split here: the partly damaged
  tetrahedra beside the broken band keep their undegraded compressive energy, so a normal force remains across the
  open crack, −1.08 N (pressing) with spectral on the block above opened 100 nm and slid 300 nm, 0.16 of the intact
  block's reaction pulled 100 nm (the planar page measured 2247 N/m on a crack opened 1 µm and slid 3 µm; how much of
  the 3D force comes from the flanks and how much from the broken band itself was not separated). A contact model on
  a real crack face, with the crack as a boundary, is the alternative where that force matters.
- A split does not release all shear across a crack: a block sheared purely across a through crack (6,144
  tetrahedra, two node layers at d = 1) keeps 54 % of its intact shear stiffness with the spectral split, and 2e-5
  with volumetric-deviatoric and none.
- Under load control, an onset stress taken from one load step cannot serve as this model's crack-onset criterion:
  once a crack starts it runs through unstably (T5 post hoc, 4 a: every probe broke the body through). Use the
  peak load under displacement control instead.
- A narrow remaining section is not warned: in the planar engine a ligament of l gave a load 54 % low and one of
  2 l 30 % low. A hole smaller than l barely changes the result.
- h ≤ l/2 resolves the damage band; it is not an accuracy limit (planar: h = 0.45 l gave a load 7 % low and a late
  break). Compare with a finer mesh where the load matters.
- The effective toughness of an opening crack at c = l/4 is about 1.1 Gc (T4, amendment 4: 1.149 Gc AT2, 1.116 Gc
  AT1): compare loads with a Griffith value of that toughness, not of Gc.
- The thin-prism equivalence with the planar engine holds in the thin limit only: a one-layer prism is not
  independent of z, its layer difference falling as (t/h)² (T1 uses t = 1e-3 h_min).
