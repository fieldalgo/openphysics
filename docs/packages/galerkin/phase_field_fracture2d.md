# Phase-field brittle fracture of planar bodies

**English** | [한국어](../../locales/ko/pages/packages/galerkin/phase_field_fracture2d.md)

`galerkin.phase_field_fracture2d.solve_phase_field_fracture_2d` follows quasi-static brittle fracture in a
planar P1 body where the crack path is not given in advance. A damage field d (0 intact, 1 broken) and the
displacement are a stationary point of the regularised Griffith energy, reached by alternate minimisation,
along a sequence of load factors (a stationary point, not necessarily a minimum: see Limits). A crack is a band of
width about the length scale l where d reaches 1. Small strain, plane strain or plane stress, one isotropic
linear elastic material. As a document: [`mechanics.phase_field_fracture2d`](../simcase/mechanics_phase_field_fracture2d.md).

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.phase_field_fracture2d import solve_phase_field_fracture_2d

mesh = rectangle_mesh(1e-3, 1e-3, 31, 31)                    # a 1 mm steel square, pulled upwards
x, y = mesh.nodes.T
notch_nodes = np.flatnonzero((x < 0.5e-3) & (np.abs(y - 0.5e-3) < 17e-6))   # a row of elements, half way in

result = solve_phase_field_fracture_2d(
    mesh, youngs_modulus=210e9, poisson_ratio=0.3, plane="strain",
    critical_energy_release_rate=2.7e3, length_scale=100e-6, model="AT2", split="spectral",
    prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 0): 0.0, ("top", 1): 8e-6},
    load_factors=[0.2, 0.4, 0.6, 0.65, 0.7],
    prescribed_damage={n: 1.0 for n in notch_nodes})        # an initial crack: one broken element row
result.damage_history               # (K, N) damage at the nodes per load factor
result.reaction_force_per_depth_history   # (K, N, 2) N/m on the prescribed components
result.strain_energy_per_depth, result.fracture_energy_per_depth, result.external_work_per_depth   # (K,) J/m
```

## Functional

    E(u, d) = ∫ [ g(d) ψ⁺(ε) + ψ⁻(ε) ] dA + (Gc / c_w) ∫ [ w(d) / l + l |∇d|² ] dA − W(u),   g(d) = (1 − d)² + k

- `model="AT2"`: w(d) = d², c_w = 2. Damage grows from the first load; there is no elastic stage.
- `model="AT1"`: w(d) = d, c_w = 8/3. Elastic up to the homogeneous critical strain √(3Gc/(8E l)); the bound
  d ≥ 0 is what keeps d non-negative.
- `residual_stiffness` k (default 1e-6, 0 to 1e-2) keeps a broken region k times as stiff, so the displacement
  problem stays definite.
- In plane strain the energy is that of the 3D state with ε_zz = 0.

### Tension–compression splits (`split`)

Only ψ⁺ is degraded.

| `split` | ψ⁺ | What it gets wrong |
|---|---|---|
| `"none"` | ψ | Cracks under compression as under tension: oedometric compression damages exactly as tension of the same size (G5c). |
| `"volumetric-deviatoric"` (Amor, Marigo and Maurini 2009) | K⟨tr ε⟩₊²/2 + μ\|dev ε\|² | The deviatoric energy is degraded under any compression, so equibiaxial and oedometric compression still damage: \|dev ε\|² = (2/3) e² in both (measured against that closed form, G5). |
| `"spectral"` (Miehe, Welschinger and Hofacker 2010) | λ⟨tr ε⟩₊²/2 + μ Σ⟨ε_i⟩₊² | A positive principal strain is degraded under uniaxial compression with lateral expansion (splitting cracks parallel to the load); crack faces in contact transmit no shear correctly. Equibiaxial and oedometric compression do not damage (d ≤ 1e-12, G5). |

The splits are offered in plane strain only. In plane stress `split` must be `"none"`: the out-of-plane strain
of a split plane-stress state is an unknown of the split itself (a local nonlinear solve per point), not done here.

### Irreversibility

A bound d_n ≥ d_(n−1) at every node, and d ≤ 1. Each damage subproblem at fixed u is then a bound-constrained
convex quadratic program, solved exactly, so every half-step of the alternate minimisation lowers E. The
history-field alternative (Miehe et al. 2010: drive d with H = max ψ⁺) is not offered: it is not a minimisation
of E, it can grow damage where E would not, and it overestimates the dissipated energy (Gerasimov and De
Lorenzis 2019).

## Algorithm

Per load factor, from the previous converged (u, d), alternate minimisation, over-relaxed by default:

1. u at fixed d: Newton's method on the convex, piecewise quadratic energy with an energy backtracking line
   search (one linear solve for `split="none"`); it stops at a free-residual norm of `relative_tolerance`
   (1e-10) times the larger of the internal and applied force norms, or at 16 eps of the absolute force sum.
2. d at fixed u: the bound-constrained QP. A primal–dual active-set method (Hintermüller, Ito and Kunisch 2002)
   from the previous damage; when 8 sweeps do not settle, a few primal–dual interior-point iterations find the
   active set of the whole field and the sweeps restart from there (at most 100 sweeps in all). The KKT residual
   max |min(d − d_lower, max(d − 1, g/A_ii))| must be at most 1e-10 (`KKT_TOLERANCE`); a repeated active set
   (a cycle), the sweep limit or a larger residual raises `PhaseFieldConvergenceError`, never an accepted step.
3. Over-relaxation (`staggered_scheme="over-relaxed"`, the default): the damage moves past the update of step 2,
   d ← clip(d_k + ω (d̂ − d_k)) within the bounds, ω starting at 1.5, up to 1.9 in steps of 0.1. The move is kept
   only when the energy after the next displacement solve is not above that of d̂ (within 64 eps of the energy
   terms); otherwise the iteration returns to d̂ and ω − 1 is halved. `staggered_scheme="alternate"` is plain
   alternate minimisation (the default before 2026-12-23).
4. Stop when the largest nodal damage change of the update of step 2 is at most `damage_tolerance` (1e-5) and
   the energy decrease of the iteration is at most `energy_tolerance` (1e-8) of |E|. An energy increase between
   half-steps beyond 1e-12 of |E| is an internal error. `staggered_iteration_limit` (2000) iterations raise
   `PhaseFieldConvergenceError` with the last converged step (`load_factor`, `displacement`, `damage`).

Near a crack's onset or a brutal jump, alternate minimisation can need many iterations (G4 used up to
20000); raise `staggered_iteration_limit` for such steps.

Outputs per step: the strain energy ∫ g ψ⁺ + ψ⁻, the fracture energy (Gc/c_w)∫(w/l + l|∇d|²), the external
work by the trapezoidal rule from the unloaded state, the staggered iteration count and the largest damage change of the last iteration (`staggered_damage_change`), the
scheme (`staggered_scheme`) and the over-relaxed moves rejected in each step (`staggered_rejected_moves`), the histories, the
reactions on the prescribed components, and `resolution`: the largest h_e / l among triangles with d ≥ 0.5 at a
node (h_e the longest edge).

## Inputs and refusals

- `prescribed_displacement` {(node or `boundary_edges` tag, component): m} and `traction` {tag: (2,) Pa} are
  multiplied by each load factor. Any finite sequence of factors: loading, unloading, reloading.
- `prescribed_damage` {node or tag: value in [0, 1]} is held from the start: an initial crack is one broken
  element row (d = 1 on both of its node lines), not a single node line, which the first steps would still have
  to break. `initial_damage` (N,) starts the damage, which then only grows.
- ValueError: l ≤ 0, Gc ≤ 0, k outside [0, 1e-2], an unknown model or split, a split in plane stress, damage
  values outside [0, 1], a node given two damage values, a `prescribed_damage` below the node's `initial_damage`
  (the damage cannot decrease), non-positive tolerances, a `damage_tolerance` above 1, an iteration limit below 1,
  a node in no triangle, a part of the body free to move rigidly (a translation or the rotation not held by
  `prescribed_displacement`), and **a mesh too coarse for l**: no triangle with a longest edge of at most l/2
  (`RESOLUTION_LIMIT`).
- `PhaseFieldLengthScaleWarning` (a `UserWarning`) when l is more than a quarter of the body's smaller extent H (`LENGTH_SCALE_WARNING` 0.25): the
  damage band no longer fits across it, and a crack across that extent keeps about tanh(H / (2 l)) of Gc (AT2:
  0.965 to 0.124 Gc at l/H = 0.25 to 4, measured on a 20 × 1 strip by an independent check, where a rule on the
  larger extent stayed silent). A unit slip such as mm for m is the extreme case. A uniform state that does not
  localise, such as the closed-form bars of G1, is not affected.
- `PhaseFieldResolutionWarning` after a step (1) in which a triangle with d ≥ 0.5 at a node is longer than l/2: the
  band is not resolved there; or (2) in which any of the triangles whose damage driving force (1 − d̄) ψ⁺ is at
  least half the largest (`DRIVING_SHARE`) is longer than l/2: a crack would start in a coarse region, which
  carries a larger load before any damage reaches 0.5 (in an independent 3D check of a notched strip, AT1: 0.601
  of the reference load with l/4 at the tip, 0.685 with l, 0.804 with 2 l). The second warns at the first loaded
  step; a uniform body with a coarse region warns from the start, since its crack can start anywhere. A run warns
  once, after its last step (also when it stops), listing the load factors and each different condition with the
  first factor it appeared at; `step_indices` and `load_factors` on the warning list the steps.
- `PhaseFieldLoadStepWarning` after a step in which the crack grew by more than 2 l (`JUMP_LENGTH`; the growth of the
  area with d ≥ 0.5 over the band's width there, 2 l ln 2 for AT2 and 4 l (1 − 1/√2) for AT1, from the damage
  relaxed at zero load for the first step; diffuse damage below 0.5, which AT2 makes from zero load, does not
  count) while the load factor rose
  by more than 10 % of its size (`JUMP_LOAD`): the crack path and its length then depend on the load step (an
  independent check: one step to 4 or 16 times a load spread the crack to y = 0.32 and 0.63 mm, fracture energy
  3.71 and 4.19 J/m against 3.24 J/m in small steps). A crack that runs at a small load increase past the peak is
  not warned; it is the unstable growth of the body. Once per run, with `step_indices` and `load_factors`.
- `PhaseFieldConvergenceError` when a converged step under a traction has separated: the residual stiffness
  carries more than half of the strain energy, k Σ area ψ⁺ / Σ area (g ψ⁺ + ψ⁻) > 0.5 (`SEPARATION_SHARE`), so k
  alone carries the load. The share was 1 in every separated case measured (k = 1e-6 and 1e-3) and at most 0.05
  in valid ones (a closed crack in compression with either split, a crack mouth on the loaded edge). With k = 0 a
  separated body has no solution: the piece check or the singular-matrix error below stops it. A fully broken band keeps only
  what the split keeps: with `"volumetric-deviatoric"` only volumetric compression, so a through-cracked plate
  with free sides cannot pass a compressive traction across it and the displacement Newton step fails (with the
  sides held in x it converges and the reaction equals the traction); the error then says how many nodes are
  fully broken and why. Examples: a traction past the peak stress of a uniform bar (displacements of 1.3e3 to 4.3e3 times the bar), and
  small tractions of 1e5 and 1e6 Pa on a plate with a through crack (displacements of 0.011 and 0.11 times the
  plate). A traction cannot follow a crack through the body; prescribe a displacement there. Without a traction
  nothing is checked: a through crack opened by a prescribed displacement, or a large rigid motion, converges.
  The converged steps before it are kept in the error.
- `PhaseFieldConvergenceError` also when a piece is cut off: the nodes with d ≥ 0.99 (`PIECE_DAMAGE`) cut the
  body into pieces, and a piece under a traction that does work on a rigid motion its prescribed components leave
  free (a piece held only in y along a symmetry line, pulled in x; a piece on y rollers loaded in y is held), and
  whose band (the broken triangles that touch it
  and those joined to them through broken nodes) carries more than `SEPARATION_SHARE` of the energy of the piece and
  its band in the residual stiffness, k Σ ψ⁺, has separated, even when another load stores more energy elsewhere
  (the body-wide share above then misses it). With k = 0 the share is taken for k = 1e-6: a crack pressed shut
  (no ψ⁺ in the band, spectral split) holds its piece and converges, one pulled open stops; a k = 0 piece whose
  displacement solve fails is named in the error.
- `PhaseFieldCrackClosureWarning` (once per run) with split `"none"` or `"volumetric-deviatoric"` when a crack is
  pressed shut or sheared and the split drops part of its contact. Where it is pressed shut the reaction is too
  low; a band that slides can also trip it (on irregular meshes, see below), and the reaction may then be right. The check, on the broken triangles (mean d ≥ 0.9):
  - The band normal n of each triangle is the principal direction of the damage-gradient structure tensor over the
    triangles within 2 l. The core of a band, where ∇d = 0, takes it from the flanks.
  - A triangle is closed where the undamaged normal stress s = n·(C ε)·n is negative. A stress and not a strain, so
    a crack parallel to a pull is not "closed" by Poisson contraction.
  - A frictionless closed face keeps at least s²/(2M), M the constrained modulus. The split loses
    max(s²/(2M) − ψ⁻_split, 0) there.
  - Each connected piece of broken triangles is measured against the strain energy within 3 l of it, so energy
    stored elsewhere in the body does not hide a closing crack.
  - The warning comes at `CLOSURE_LOSS` (1 %). A step with less than 1e-8 of the run's largest strain energy is not
    judged.
  - The reaction there is too low (under a traction, the displacement too large). The warning advises `"spectral"`
    (with `residual_stiffness` 1e-4 if its displacement solve does not converge), unless that run warns
    `PhaseFieldBandLockingWarning`. Then no split of this engine models the contact, and the reaction is only a
    bound.
- `PhaseFieldBandLockingWarning` (once per run, every split) when the stress a split keeps undegraded puts on the
  broken band a traction a frictionless crack cannot carry:
  - shear across the band, a tension across a closed band, or any traction across an open band;
  - with energy t_t²/(2μ) + t_n²/(2M) at least `LOCKING_SHARE` (1 %) of the strain energy near the piece.
  Split `"spectral"` locks this way under sliding, and `"volumetric-deviatoric"` across an open band. The reaction
  there is too large, and no split of this engine releases a sliding crack.

  The same warning also compares the run with split `"none"` where no crack is closed (every piece's contact energy
  below 1 % of the energy near it). An open crack's faces carry nothing, so one more displacement solve with the
  step's damage and split `"none"` is the reference. Since amendment 4b the check measures the energy difference at
  the given loads, not a force: D = (Π_s − Π_n) / max(E_s, E_n), where Π is the strain energy less the work of the
  given loads (a traction; prescribed displacements are held and do no work), E is the strain energy, s is the run's
  split and n the `"none"` solve. With plasticity (`galerkin.phase_field_ductile2d`, which shares this check) Π
  takes the condensed elastic and plastic energy of both solves, from the same accepted plastic state, and E the
  elastic energy alone. The warning comes when D exceeds `SPLIT_STIFFNESS` (5 %). The comparison is silent when
  max(E_s, E_n) is at most `CLOSURE_FLOOR` (1e-8) of the largest E_n of the path so far. Every case measured below
  has D ≥ 0 (the tests assert D ≥ −1e-9). The extra solve is one linear solve per load step.

  Near 5 % the energy can differ from a force comparison: on an edge crack turned about the crack plane, l =
  0.036 mm, an independent check measured 5.8 % by force and 4.2 % by energy. Amendment 4b replaced the force
  measure of amendment 4, the norm of the node reactions over the prescribed degrees of freedom (under a traction,
  the work of the traction). Its cases (the reference forces in the table further below), re-run with the energy
  measure (spectral; volumetric-deviatoric stays below 0.4 % in every case, silent, as before):

  | Case | force norm (amendment 4) | D (amendment 4b) | verdict |
  |---|---|---|---|
  | D1 = D4, edge crack of half the width, sheared and opened 1:1 | 11.4 %, warns | 4.2 %, silent | **registered, not met**: a true warning lost |
  | D2, 45° inner crack pulled | 15.4 %, warns | 7.1 %, warns | kept |
  | D3, the edge crack sheared and opened 2:1 | 21.6 %, warns | 10.5 %, warns | kept |
  | D5, oblique edge crack pushed open | 19.7 %, warns | 11.3 %, warns | kept |
  | D6, oblique through crack pulled | 41.9 %, warns | 26.9 %, warns | kept |
  | D7, inner crack at 0, 15, 30, 45, 60° pulled | 5.6, 7.0, 9.3, 10.7, 9.4 %, all warn | 3.0, 3.8, 4.8, 4.9, 4.0 %, all silent | **registered, not met**: five true warnings lost |
  | D8, beam with the crack on its pulled side | 0.6 %, silent | 0.7 %, silent | kept |
  | H1, 2 × 1 mm plate, edge crack 0.6 mm, sheared and opened 1:1 | 7.4 %, warns | 1.7 %, silent | **registered, not met**: a true warning lost |
  | H2, 30° inner crack pulled by a traction | 6.4 %, warns | 6.4 %, warns | kept |
  | H3, the simcase example with spectral (k = 1e-4) | warned at load factor 1.6 | the run stops at its first load factor on this code and on its base (the displacement solve does not converge with the broken band) | not decidable |
  | H4, half-open rocking crack | 12.5 %, warns (a false alarm) | 6.6 %, warns | the false alarm stays |
  | H5, edge crack in pure opening | 2.2 %, silent | 0.7 %, silent | kept |
  | H6, irregular through crack opened 0.5 µm and slid 1 µm | 5080 %, warns | 97 %, warns | kept |
  | H7, 20° inner crack under biaxial pull | 0.2 %, silent | 0.2 %, silent | kept |

  With volumetric-deviatoric the H3 example stays silent (D at most 4.5e-4 over its seven steps). So spectral now
  warns on the oblique and through cracks and the sheared 2:1 edge crack, and is silent on the sheared 1:1 edge
  crack and the inner cracks pulled, where its reaction is 3 to 20 % above `"none"` (the table below). The energy
  weighs the whole body, so a stiffness confined to the crack's neighbourhood counts less in it than in the
  reaction at the boundary that pulls it. On a 1 mm block with an edge crack to half the width (l = 0.1 mm), its top
  and bottom turned and opened so that the top force of spectral equals `"none"`'s within 1e-3 (mean opening 0.14
  of the turn's half-range), D is 2.0 % (the moment differs by 1.8 %): the energy also sees a stiffness the force
  does not.
- Measured on 1 mm plates (l = 0.05 mm, h = l/4). Each value is the force on the loaded part over the intact
  plate's, or over split `"none"`'s for an open crack:

  | Case | none | volumetric-deviatoric | spectral |
  |---|---|---|---|
  | through crack, free sides, pressed | 1e-4, closing | 0.78, closing | 0.97 |
  | 1.25 mm plate held in a middle column, left pulled 1 µm, right crack pressed | 0.69, closing | 0.89, closing | 0.98 |
  | through crack sheared 0.1 µm, pressed 0.01 µm (normal force) | 1e-4, closing | 0.77, closing | 9.4, locking |
  | through crack sheared 0.1 µm, pressed 0.1 µm (normal force) | 1e-4, closing | 0.78, closing | 1.39, locking |
  | through crack opened 1 µm, slid 3 µm, irregular mesh (normal force; none 23 N/m) | 1 | −85, locking | −950, locking |
  | crack parallel to the pull | 0.87, closing | 0.87, closing | 0.88 |

  With split "none", the "closing" in the parallel crack is the band interpenetrating sideways. Spectral differs from
  "none" by 1.4 % there (the force norm of amendment 4).

  Not caught:
  - Spectral is 11 to 19 % low on a pressed half-width crack, a pressed and sheared crack and a pressed oblique crack.
    The oblique one warns locking.
  - For through cracks, the reference was checked against a frictionless contact solution (`galerkin.contact2d`, the
    two halves touching). Sheared and pressed, contact equals the intact plate within 0.2 to 1.7 %. On a half-open
    rocking crack it is 5.6 % above intact, and spectral is within 3 % of it. Partial cracks have no contact reference
    here, since `contact2d` does not take self-contact.
  - Volumetric-deviatoric carries a small pressing force (−46 against 23 N/m) across an opened and slid crack without
    a warning.
  - Wrongly flagged: spectral warns on a half-open rocking crack (D = 6.6 %; 12.5 % by the force norm of
    amendment 4), where it is within 3 % of a frictionless contact solution. The closed part's contact energy is below 1 % there, so "none" is taken as the reference.
  - Wrongly flagged: on irregular meshes, open and sliding cracks are called "pressed shut", because single kinked
    triangles there are in compression:
    - volumetric-deviatoric, opened 1 µm and slid 2.5 or 3 µm. The locking warning comes as well, and is the right
      one.
    - "none" and volumetric-deviatoric, opened 0.5 µm and slid 2 µm at a larger jitter. Reading "closed" over the band (a mean over 2 l) removed this, but silenced a pressed oblique crack at
    4 % of its reaction, so it is not used.

  A crack that opens a little and then slides is not modelled faithfully by any split here. The partly damaged
  triangles beside the broken band keep their undegraded compressive energy, so a normal force remains across the
  open crack: 2247 N/m with "none" and residual_stiffness 1e-4, on a crack opened 1 µm and slid 3 µm. A directional
  split in the band itself, tried as a study, still left 2536 to 2888 N/m there. A contact model on a real crack face
  (`galerkin.contact2d`, with the crack as a boundary) is the alternative where that force matters.

  Against a sharp crack (a split-node solution of the same plate), the diffuse band is softer still. Split "none" at
  l = 0.05 mm on a 0.5 mm edge crack is 11 % low in opening and 20 % low in shear. It is 29 % low on the beam and
  28 % low on a pushed oblique crack. At half the length scale the last two sheared cases are 11 % and 15 % low.

  The rule was chosen before these cases.
- `PhaseFieldConvergenceError` when the displacement matrix is singular (with k = 0 a fully broken band carries no
  stiffness): the message names `residual_stiffness`, and the converged steps are kept. With split `"spectral"`
  and k below 1e-4 a broken band can stall the displacement Newton iteration (its energy is only piecewise
  smooth); the error then advises k = 1e-4, which converges on the shipped example and on an opened oblique crack.
- TypeError: a mesh that is not a `galerkin.mesh.Mesh`, text quantities, JAX and PyTorch values.

## Validation

Criteria G1–G12 were registered before the solver existed, with one amendment before any code (2026-12-22):
E = 210 GPa, ν = 0.3, Gc = 2.7 kN/m unless stated; meshes are right-triangle grids of cell size c (longest edge
√2 c). Tests (CI): `tests/galerkin/test_phase_field_fracture2d.py` (closed forms, profile to c = l/32, compression,
splits, refusals), `tests/galerkin/test_phase_field_fracture2d_cracks.py` (G2b at c = l/4 and the Griffith bracket)
and `tests/galerkin/test_crosscheck_skfem_phase_field_fracture2d.py` (G9). The registered runs too long for CI (G2
to c = l/64, G2b at l/8 and l/16, G3, G4 at l/a = 0.05, G6) were run by hand on 2026-12-22 with
`OPENBLAS_NUM_THREADS=1 python studies/phase_field_fracture2d_gates.py CASE --out FILE` (CASE g2, g2b, g3, g4,
g6; the options are in the script). "Post hoc" marks what was decided after registration. The gates were run
with plain alternate minimisation at `damage_tolerance` 1e-4, the defaults of the time; the gate studies and the
crack tests keep that scheme and tolerance (`GATE_SCHEME` in `tests/galerkin/phase_field_cases.py`), so their
numbers below are reproducible as written. The other tests run with the current default; for the agreement of
the two schemes see [Staggered scheme and tolerance](#staggered-scheme-and-tolerance).

| | Check | Criterion | Measured | |
|---|---|---|---|---|
| G1 | homogeneous bar (ν = 0, plane stress, L = l/2) against the AT1 and AT2 closed forms, loading to 4 ε_c, unloading to 0, reloading to 4.5 ε_c | stress and damage ≤ 1e-8; damage uniform to 1e-10; AT1 d = 0 below ε_c | stress 4.6e-14 (AT2), 1.2e-13 (AT1); damage 1.4e-14; uniform to 1.8e-15; AT1 d exactly 0 below ε_c | met |
| G2 | optimal profile on a strip [−10 l, 10 l] with d = 1 held on x = 0, c = l/4 … l/64 | max error ≤ 2e-2 at c = l/16; L2 order over l/8 → l/32 ≥ 1.8 (AT2), ≥ 1.3 (AT1); \|Gc_eff/Gc − 1\| ≤ 0.05 at c = l/8; fitted exponent in [0.8, 2.2] | 1.5e-4 (AT2), 6.6e-15 (AT1, nodally exact); order 1.89 (AT2), 2.00 (AT1); 6.5e-4 (AT2), 4.9e-4 (AT1); exponent 2.00 and 2.00 (Gc_eff/Gc − 1 = 0.042 (c/l)² and 0.031 (c/l)²) | met |
| G2b | toughness of an opening crack: a bar 8 l × 20 l pulled apart from a d = 1 seed line, c = l/4, l/8, l/16 | Gc_eff/Gc − 1 in [0.5, 2.5] × c/(c_w l); successive halving ratio in [1.6, 2.4] | AT2: 0.1375, 0.0678, 0.0627 (ratios 1.10, 1.09, 2.01); AT1: 0.1054, 0.0499, 0.0470 (ratios 1.12, 1.06, 2.01); halving AT2 2.03, **1.08**; AT1 2.11, **1.06** | **registered, not met** for l/8 → l/16 in both models: at c = l/16 two element rows break (ratio 2.0); the first-order rule holds from l/4 to l/8 only |
| G2b | the same: the last step's reaction | ≤ 1e-6 of the peak (full separation) | 3.2e-2 to 2.9e-1 | **registered, not met**: the rest is the residual stiffness k of the broken row stretched by the whole opening (k E′ U/c ≈ 7e5 Pa of 1e6 Pa at c = l/4); with k = 1e-6 the condition cannot hold. Post hoc, c = l/4 (AT2): k = 1e-8 gives 3.2e-4 against 3.2e-2 at k = 1e-6 (8.0e3 → 80 N/m), the same with a damage tolerance of 1e-7, so it is the residual stiffness and not the irreversibility or an unsettled iteration; choose 1e-8 or less when the reaction after a break matters. |
| G3 | surfing: mode I field K = √(E′ Gc_eff) moving 2 units along a strip, l = 0.025, c = l/4, 80 steps (AT1, AT2) | crack speed in [0.95, 1.05]; d(fracture energy)/d(tip) within 3 % of Gc_eff; crack within l of its line | AT2 (44,229 nodes, 87,040 triangles, 9357 s): speed 1.0000, release 1.0081 Gc_eff, 0.125 l off the line; AT1 (the same mesh, 10,380 s): speed 1.0000, release 0.9908 Gc_eff, 0.125 l off the line. Reduced case (l = 0.05, 30 steps, AT2): 1.0005, 1.0025 Gc_eff, 0.125 l | met (AT1, AT2) |
| G3 | the same: energy balance at every step | \|E_el + E_frac − E_frac(0) − W\| ≤ 0.02 W | AT2: 4.4 % after the first step, at most 2.02 % for t ≥ 0.5, 0.74 % at the end; each step's increment balances to 0.23 %. AT1: 3.57 % after the first step, above 2 % up to t = 0.35, at most 1.69 % for t ≥ 0.5, 0.62 % at the end; each step's increment balances to 0.20 %. Reduced case 7.8 %; the first step jumps from zero to the full field, and the trapezoidal work misses the damage formed in it (0.26 of W at l = 0.1); after it each step balances to under 1 %. Post hoc: the first step split into 2 and 4 equal ramps of the field gives 2.05 % and 0.54 % after it (7.8 % in one; l = 0.1: 18.0, 4.6, 1.2 %), falling with the square of the ramp step, as the trapezoidal rule's error does. Load the first step in smaller ramps: 2 ramps gave 2.05 %, 4 ramps 0.54 %. | **registered, not met** (AT2: 4.4 % at the first step, 2.02 % in the window; AT1: 3.57 % at the first step, 1.69 % in the window) |
| G4 | Griffith load of an edge-cracked plate (a = 0.3, initial crack one broken row) against `crack_tip_integrals` on a sharp notch, U_c = U √(Gc_eff/J(U)) | initiation (tip 2 l past a) within 5 % (AT1), 10 % (AT2) of U_c at l/a = 0.05; energy balance ≤ 0.02 W below initiation | no split: AT1 0.968 U_c (3.2 %), AT2 0.966 U_c (3.4 %); balance 4.9e-5 and 2.8e-4; spectral (AT1, AT2), run on 2026-12-23: AT1 0.967 U_c (3.3 %), AT2 0.963 U_c (3.7 %); balance 5.2e-5 and 2.4e-4; 5.9 h and 7.6 h of one core, the probes near onset up to 5164 and 6056 staggered iterations. Reduced case (l/a = 0.1, AT1, no split): 0.952 U_c, balance 1.1e-4. Probes near onset took up to 2041 staggered iterations (last damage change 9.97e-5); with the default limit of 2000 such a probe raises | met (AT1, AT2; no split and spectral) |
| G5 | homogeneous compression, 10 steps to 10 ε_c (AT1) | spectral: d ≤ 1e-12 (equibiaxial, oedometric); volumetric–deviatoric: the closed form with \|dev ε\|² = (2/3) e² to 1e-8; none: oedometric compression equals tension to 1e-10 | spectral d exactly 0; volumetric–deviatoric within 2.8e-15 of its closed form, which reaches d = 0.95 (AT2) and 0.98 (AT1) under compression; none: equal to tension exactly (d up to 0.98) | met |
| G6 | single-edge-notched shear (1 × 1 mm, notch to the centre, l = 0.015 mm, AT2, spectral, 2000 steps of 1e-5 mm) | kink angle in [−80°, −40°]; reaches the bottom at x in [0.7, 1.0] mm; against the independent implementation (coarse case) | stopped by hand at step 800 of 2000 (ux = 0.008 mm, 1 h 59 min on one thread, about 8 s per step beside three other runs) to free its core for G3 and G4: reaction 4.2e5 N/m on a linear curve, two staggered iterations per step, no crack growth yet | **partial** (not decided; it supports no conclusion); comparison **not run** |
| G7 | energy | every staggered half-step lowers E (≤ 1e-12 increase); balance ≤ 0.02 W in stable propagation; brutal jumps measured | no increase in any run (it would raise); balance: see G3, G4; the notched block of G9 1.6e-3 (post hoc); brutal jumps: pending (G6) | see G3 |
| G8 | resolution | refuse a mesh with every longest edge > l/2; warn on a damaged coarse triangle; no warning in the registered runs | refused (shortest longest-edge 0.566 l); warned (44 triangles, resolution 0.622); no warning (the tests turn the warning into an error) | met |
| G9 | independent scikit-fem 12.0.2 implementation (stored values, own splits, Newton and L-BFGS-B bounds), damage change 1e-9 | damage ≤ 1e-5, reactions and energies ≤ 1e-6 | bars: reaction 6.3e-9, damage 2.2e-9; strips: damage 3.6e-8, energy 4.8e-15; notched tension (AT2, spectral): reaction 6.0e-10, energies 4.2e-10, damage 7.1e-8 | met for the cases run; the coarse shear case: **not run** (its generator run would take hours with L-BFGS-B), so G6(c) is not decidable |
| G10 | nine error injections | each caught by a test | all nine caught: I1 (no bound), I2 (AT1 c_w = 2), I6 (g = 1 − d) by G1; I3 (ψ⁻ degraded) by G5; I5 (no resolution check) by G8; I8 (no l in the gradient term) by G2; I9 (eigenvalues swapped in ψ⁺) by G12; I4 (one staggered iteration) and I7 (reaction sign in the work) by the G9 notched case, post hoc targets (G1 does not see the staggering of a displacement-driven homogeneous bar; G3 and G4 are not in CI) | met |
| G11 | OpenBLAS Haswell and SkylakeX, one thread, and default threads | the CI gates pass in each | 49 passed in each | met |
| G12 | stress and tangent of the three splits against central differences at d = 0, 0.3, 0.9 (20 random strains; nearly equal principal strains) | ≤ 1e-6 | within 1e-6 | met |
| cost | CI: the fast checks and the reduced G3 (l = 0.05, 30 steps) and G4 (l/a = 0.1) | ≤ 6 min in all | CI checks 86 s in all (G1, G2 to c = l/32, G2b at c = l/4, G5, G8, G9, G12, refusals and the Griffith bracket below); reduced G3 1300 s and G4 1623 s, so they are in the study script, not in CI | **registered, not met** (the reduced G3 and G4) |
| CI, post hoc | the crack driving force: the G4 plate at l/a = 0.2 loaded in one step to 0.9 and 1.1 U_c (AT1, AT2) | below: tip advance < 2 l; above: ≥ 2 l | 0 and 10.3 l (AT1), 0 and 11.8 l (AT2); onset between 0.9 and 1.1 U_c in both; a damage step driven by 1.3 ψ⁺ raises (the energy rises in the damage half-step) | met |
| G13, post hoc | unloading and reloading a surfing crack (study script, l = 0.05, 37,760 triangles, AT2, split "none"): at t = 1 the field is held at s = 1 twice, unloaded to 0.5 and 0, reloaded to 0.5 and 1, then moved on to t = 2 beside a monotonic run | (a) damage change between those steps ≤ 1e-10; (b) reaction ∝ s within 1e-6; (c) damage at the reload equals that at the first arrival within 1e-8; (d) beyond, the tip within l/4 and the fracture energy within 1 % of the monotonic run | (a) 3.1e-11 (one hold step stopped at damage tolerance 1e-11, the rounding fallback of the script); (b) 9.6e-12; (c) 8.6e-11; (d) tip 0, fracture energy 1.6e-15. The field leads the crack here, so (d) shows only that the crack moves again when the field does; a crack re-initiating under a load that grows alone is not tested | met |

Post hoc notes:

- G2: on c ≥ l/32 the AT2 profile error stops at 4.5e-5, the truncation exp(−10) of the strip; against the exact
  profile of the finite strip, cosh((10 l − |x|)/l)/cosh(10), the L2 order is 2.00 at every mesh.
- The damage subproblem's interior-point start (when 8 active-set sweeps do not settle) was added after the
  registration: from the previous damage alone the free set grows by one node layer per sweep (AT1 at c = l/64
  needed over 100 sweeps). The 100-sweep limit and the KKT tolerance are as registered; no registered run raised a
  cycle or a KKT error.
- Toughness: Gc_eff/Gc − 1 is set by the broken row (G2b), not by the profile (G2): 0.1375 against 2.6e-3 at
  c = l/4 (AT2). G3 and G4 use G2b's value at c = l/4.


## Cost and practical size

One load step of the edge-cracked plate ([0, 1] × [−1, 1], a = 0.3) on uniform meshes, l = 2.5 times the triangle
diagonal, plane strain, one thread (Linux, OpenBLAS; four cores shared with two other runs, so the times may be
high), measured on 2026-12-22 with `python studies/phase_field_fracture2d_gates.py scale`:

| Triangles (nodes) | Model, split | Load | Wall time | Staggered iterations | Per iteration |
|---|---|---|---|---|---|
| 50,176 (25,425) | AT2, none | below cracking (top 1e-4) | 6.3 s | 9 | 0.70 s |
| 99,856 (50,403) | AT2, none | below cracking | 15.1 s | 8 | 1.89 s |
| 200,704 (101,025) | AT2, none | below cracking | 38.0 s | 8 | 4.76 s |
| 200,704 | AT1, none | below cracking | 49.7 s | 12 | 4.14 s |
| 200,704 | AT2, spectral | below cracking | 161.8 s | 9 | 18.0 s |
| 200,704 | AT2, none | crack growing (top 4e-4), stopped at 30 iterations | 151.1 s | 30 | 5.04 s |
| 200,704 | AT2, spectral | crack growing, stopped at 30 iterations | 1499 s | 30 | 50.0 s |

Where the time goes (cProfile): the sparse factorisation of the displacement and damage matrices, 1.2 to 2.2 s
each at 200,704 triangles, is 77 to 80 % of a step without a split (3.4 factorisations per staggered iteration
while the crack grows); with the spectral split the per-element eigen-split of the strain takes 597 s of the
1499 s, and the displacement Newton factorises about 11 times per iteration. The time per iteration grows faster
than the triangle count (6.8 times from 50k to 200k).

A step at a crack's onset takes hundreds to thousands of staggered iterations (up to 2041 in G4). At 2000
iterations that is about 23 minutes at 50,000 triangles (AT2, no split), about 2.8 hours at 200,000 and about 28
hours at 200,000 with the spectral split. **A practical size today is about 50,000 triangles on one thread;**
spend them in the band where the crack runs (h ≤ l/2 there) and keep the rest of the body coarse.

The tests follow the same budget: the pull-request selection (`-m "not slow"`) of the phase-field engine and
document tests (with the closed-form split and cross-check files) runs 133 tests in about 85 s on one thread
(2026-12-23, beside three other runs); `tests/galerkin/test_phase_field_fracture2d_cracks.py`
(G2b at c = l/4 and the Griffith bracket; its module fixture alone takes about 40 s) and the document read-back
test are marked `slow` (5 tests, about 70 s) and run with the full suite on main.

### Measured runs

The runs of this page, one thread (OpenBLAS, Linux, a four-core machine often shared with other runs, so the times
may be high); staggered iterations summed over the steps:

| Case | Triangles | Steps (solves) | Staggered iterations | Wall time | Per iteration |
|---|---|---|---|---|---|
| G2b, c = l/4, AT2, the default scheme | 5,120 | 200 | 368 | 21.7 s | 0.06 s |
| the shipped document example, 7 load factors past the peak | 7,534 | 7 | 761 | 372 s | 0.49 s |
| the example before 2026-12-23 (l = 0.06 mm, 3 factors) | 3,024 | 3 | 70 | 9.9 s | 0.14 s |
| the edge-cracked plate at 0.9 U_c (l/a = 0.1), one step | 22,876 | 1 | 17 | 4.8 s | 0.28 s |
| the same at 0.96 U_c, one step | 22,876 | 1 | 935 | 305 s | 0.33 s |
| G4 probes, l/a = 0.1, AT1, no split | 22,876 | 21 | 8,149 | 1,639 s | 0.20 s |
| G4 probes, l/a = 0.05, AT1, spectral | 49,662 | 22 | 14,227 | 21,222 s | 1.49 s |
| G4 probes, l/a = 0.05, AT2, spectral | 49,662 | 22 | 19,118 | 27,365 s | 1.43 s |
| G3 surfing, AT1, 80 steps | 87,040 | 80 | not recorded | 10,380 s | – |
| G3 surfing, AT2, 80 steps | 87,040 | 80 | not recorded | 9,357 s | – |

The time per iteration grows with the triangle count and, with the spectral split, by about 3 to 10 times (see the scale table above); the
iteration count grows near a crack's onset (hundreds to thousands in one step). Estimate a run as iterations ×
time per iteration from the rows nearest in size and split.

## Staggered scheme and tolerance

The default scheme (`staggered_scheme="over-relaxed"`) and tolerance (`damage_tolerance` 1e-5) were adopted on
2026-12-23 under a condition registered before the measurements: on the stable cases, the over-relaxed scheme
must give the answer of plain alternate minimisation at the same tolerance. The measurements, one thread, against
a reference of alternate minimisation at `damage_tolerance` 1e-7 and `energy_tolerance` 1e-12 (the largest relative
reaction difference along the path, R, and the damage L2 difference, both against the reference; iterations summed
over the steps; `python studies/phase_field_fracture2d_speed.py defaults --target CASE`):

| Case | Previous default: alternate, 1e-4 | Alternate, 1e-5 | Over-relaxed, 1e-5 (default) | Same answer |
|---|---|---|---|---|
| G2b, c = l/4, AT2, 200 steps (5,120 triangles) | R 6.59e-3, L2 3.67e-3, 379 iterations | R 6.59e-3, L2 3.52e-3, 393 | R 6.59e-3, L2 3.41e-3, 368 (110 moves rejected) | yes |
| edge-cracked plate at 0.9 U_c, l/a = 0.1 (22,876) | R 1.96e-5, L2 9.24e-5, 22 | R 1.97e-6, L2 9.28e-6, 30 | R 1.73e-6, L2 8.12e-6, 17 (2) | yes |
| the same at 0.96 U_c | R 3.16e-3, L2 4.31e-3, 1321 | R 3.49e-4, L2 4.76e-4, 1780 | R 3.48e-4, L2 4.74e-4, 935 (1) | yes; the same crack tip, 21.5 l |
| one step of a growing crack, 50,176 triangles (top 4e-4) | R 2.61e-7, L2 4.92e-9, 39 | R 2.61e-7, L2 4.92e-9, 39 | R 2.87e-3, L2 0.119, 25 (4) | **no**: another branch (see Limits) |

At 0.96 U_c the default took 305 s against 431 s for the previous default and 584 s for alternate minimisation
at the same tolerance (a loaded four-core machine; the ratios held in a quieter run). On G2b, where most
over-relaxed moves are rejected, it is about as fast as alternate minimisation at 1e-5 (21.7 s against 20.0 s).
`staggered_rejected_moves` gives the rejected moves of each step.

The energy tolerance sets a floor of its own. On G2b the reaction difference stays at 6.59e-3 for every damage
tolerance from 1e-4 to 1e-6 while `energy_tolerance` is 1e-8 or 1e-10; `energy_tolerance` 1e-12 with
`damage_tolerance` 1e-6 brings it to 2.5e-6 (608 iterations against 379, about 35 % more time). Where the reaction
after a crack has grown matters, set `energy_tolerance` 1e-12; it is not the default. A stop on the estimated
remaining error (the damage change times q/(1 − q), q the ratio of the last two changes) was studied and not
adopted: at 0.96 U_c it reached R 1.3e-5 in 2455 iterations, more than `damage_tolerance` 1e-6 needs for 3.2e-5,
and it did not lower the G2b floor.

## Limits

- 2D, P1, small strain, quasi-static, one isotropic material. No dynamics, plasticity, cohesive or anisotropic
  toughness, thermal or hydraulic loads, no adaptive meshing, no P2.
- Splits in plane strain only. The history-field variant is not offered.
- No arc-length or crack-length control: a snap-back is passed by a brutal jump within one load step, and the
  energy released in the jump is not in the trapezoidal external work.
- The external work is the trapezoidal rule over the load steps, so a large first step that already grows damage
  misses part of it (G3: 7.8 % in one step). Load the first step in smaller ramps: 2 ramps gave 2.05 %, 4 ramps
  0.54 %.
- After a full break the reaction that remains is the residual stiffness k of the broken band, proportional to k:
  3.2e-2 of the peak at k = 1e-6 and 3.2e-4 at k = 1e-8 (G2b, c = l/4). k only has to keep the displacement problem
  definite; choose 1e-8 or less when the reaction after a break matters.
- The default `staggered_iteration_limit` of 2000 is close to what a crack's onset needs: 1783 to 2041 iterations
  in G4. `PhaseFieldConvergenceError` at the limit means: raise the limit, or lower the load step there.
- The broken element row costs about Gc c / (c_w l) per unit crack length beyond Gc (G2b): the effective
  toughness of a structured band at c = l/4 is 1.14 Gc (AT2) and 1.11 Gc (AT1). Compare loads with Gc_eff, or
  refine the band.
- Where a step is unstable (a crack runs and the energy drops at once), the over-relaxed default and plain
  alternate minimisation can stop on different branches, both stationary points: one step of a growing crack at
  50,176 triangles ended with the crack 3.7 l further and the energy 1.8e-4 lower under the default (see
  [Staggered scheme and tolerance](#staggered-scheme-and-tolerance)). Neither is the better solution; compare
  such steps with `staggered_scheme="alternate"`, or load them in smaller steps.
- With split `"none"` a compressed fibre damages as a stretched one (G5c). A thin arm bent in compression damages
  there before a crack grows along its plane: in a double cantilever beam the bending stress at the arm's root at the
  crack's onset is √(3 E′ Gc / h), whatever the crack length, 5.33 √(l / h) times the AT2 strength, so unless the
  arm is at least about 60 l high (the ratio below 0.7) the arms break instead of the crack running (measured: at
  h = 10 l and 20 l the tip stayed put while the arms damaged). Use the spectral split for bending, or arms well above
  60 l.
- A narrow remaining section is not warned: a ligament of l left the reaction 54 % below that of a fine sharp-crack
  reference, one of 2 l 30 % below (an independent check). The band takes part of the section; keep the ligament
  several l wide, or treat such loads as an upper bound of the damage and a lower bound of the strength.
- A hole smaller than l barely changes the result: the band smears it (an independent check); model such holes only
  when l is well below their size.
- Alternate minimisation is slow at a crack's onset (thousands of iterations); each iteration factorises the
  displacement matrix. The registered shear case took hours on one thread; see
  [Cost and practical size](#cost-and-practical-size).
- A uniform state can stay where it is unstable: alternate minimisation stops at a stationary point of E, not
  necessarily a minimum, and a perfectly uniform bar has no place to localise. A bar 20 l × 2 l (100 × 10 cells,
  rollers, plane strain, 20 load factors to twice e_c = √(Gc/(E l))) pulled without a seed stays uniform: AT2 ends
  at d = 0.81 everywhere with 22 % of its peak reaction and a total energy of 44.0 J/m; AT1 damages the whole bar
  (d ≥ 0.87, energy 35.4 J/m). With a seed, `initial_damage` 0.5 on the nodes of the mid-section, both localise
  into one crack and break (reaction 1e-3 of the peak, energy 6.6 and 5.9 J/m). No warning is raised. Seed a
  homogeneous body where a crack should start, for example
  `initial_damage=np.where(np.isclose(mesh.nodes[:, 0], x_mid), 0.5, 0.0)`.
- Non-proportional loads (a moving boundary field) are a sequence of solves chained through `initial_damage`;
  the solver itself multiplies one load pattern by the load factors.
