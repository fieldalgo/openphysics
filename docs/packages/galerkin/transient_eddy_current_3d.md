# 3D transient eddy currents (time domain)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/transient_eddy_current_3d.md)

`galerkin.transient_eddy_current3d` integrates 3D eddy currents in time on lowest-order Nédélec tetrahedra, in SI
units. It uses the same unknowns, gauge, terminals and stranded coils as the
[3D time-harmonic eddy-current engine](eddy_current_3d.md), with `j omega` replaced by the time step's coefficient.
Use it for switching transients, pulses and non-sinusoidal drives; at one frequency the time-harmonic engine is
cheaper. Like that engine it is an **internal module** (consistent units, not part of `galerkin`'s public API); a
public surface for both 3D engines is a later step. The 2D counterpart is
[2D transient eddy currents](transient_eddy_current.md). As a document:
[`em.transient_eddy3d`](../simcase/em_transient_eddy3d.md).

```python
import numpy as np
from galerkin.eddy_current3d import Conductor, region_conductivity
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.transient_eddy_current3d import solve_transient_eddy_current_3d

base = box_mesh(0.02, 0.02, 0.002, 10, 10, 1)              # a square wire along z in a box of air, metres


def in_wire(points):
    return (np.abs(points[:, :2] - 0.01) < 0.004).all(axis=1)


faces = base.tagged_faces
sides = np.vstack([faces[tag] for tag in ("x0", "x1", "y0", "y1")])
mesh = Mesh3D(base.nodes, base.tets, regions=np.where(in_wire(base.nodes[base.tets].mean(axis=1)), 0, 1),
              region_names=["wire", "air"], tagged_faces={"z0": faces["z0"], "z1": faces["z1"], "side": sides})
terminals = tuple(faces[tag][in_wire(base.nodes[faces[tag]].mean(axis=1))] for tag in ("z0", "z1"))

r = solve_transient_eddy_current_3d(
    mesh, time=np.linspace(0.0, 5e-3, 401),
    electrical_conductivity=region_conductivity(mesh, {"wire": 5.8e7}),
    flux_walls=["z0", "z1", "side"], conductors=[Conductor("wire", terminals)],
    conductor_voltage={0: 1.0})                       # a 1 V step from t = 0+
r.conductor_current[:, 0]                             # A, one value per instant
```

## Formulation

For the modified vector potential `A` (`E = -dA/dt - sum_k V_k grad phi0_k`):

    curl(nu curl A) + sigma dA/dt = -sigma sum_k V_k(t) grad phi0_k + sum_c I_c(t) w_c,     nu = 1/(mu0 mu_r)

- `phi0_k` is the unit-voltage DC potential of solid conductor `k` between its terminal faces, which lie on flux
  walls. `V_k` is its terminal voltage. Its current is the variationally consistent `I_k = -int sigma E . grad phi0_k`.
- `w_c` is the divergence-free current density per ampere of stranded coil `c`, with `sigma = 0` in its region. Its
  flux linkage is `lambda_c = int w_c . A` and its terminal voltage is `V_c = R_c I_c + d lambda_c / dt`.
- Flux walls carry `n x A = n x A_wall(x, t)`. Every other exterior face is natural (`n x H = 0`).
- **Gauge.** The edges of the conducting tetrahedra are joined into super nodes, so the tree of the
  [tree–cotree gauge](magnetostatics_3d.md) runs through air only. This is exactly the time-harmonic engine's gauge.
  Inside a conductor the `sigma M / dt` term removes the gradient kernel, so every conductor edge stays an unknown.
  The step matrix `K + c M_sigma` on the cotree is symmetric positive definite. Each current-driven conductor and
  each voltage-driven coil borders it with one row and one column.
- **Poor conductors and long steps.** Inside a conductor only `sigma M / dt` fixes the part of `A` that is a gradient, and it can be smaller than the
  rounding of `K`. After every step the net current into each node of the conductors is checked by itself, with the current of each
  current-driven conductor. Where it is off by more than 1e-12 of its terms, that part and the voltages of those conductors are solved for alone. This holds for the direct solve,
  saturable iron and `hx-pcg`. A `ConductorPotentialWarning` says when 1e-12 is not reached. Until 2026-12-24 the electric field and the losses could be
  wrong by a factor of 300 at 1e-9 S/m and steps of 1 s, without a word. On 373 random problems (1e-10 to 1e8 S/m, steps of 1e-9 to 1e6 s) `A` and `E` are now within 3e-8 of a reference in extended precision.
  On 4,000 more, with coils from wall to wall, coils cut by symmetry planes and posts that lead a coil's current back, no answer that was right before is wrong or refused.
- **Flux density after long steps.** Under a voltage the gradient part of `A` can grow with time, and its rounding would hide the flux density. Where that could be more than 1e-9 of the largest, the
  direct solve computes the flux density of the step again from the electric field and the coil currents, `K y = M E + b I`, without the gradient. On those 4,000 problems 11 flux densities are more than
  1e-6 off, at most 8e-4, instead of 566: all but two beside conductors whose conductivities are 1e10 or more apart. With saturable iron and with `hx-pcg` it still comes from `A`, and a `ConductorPotentialWarning` says when that rounding is above 1e-6.
- **Circuit rows.** The voltage of a coil in series with a large resistance can be many orders of magnitude larger than the terms of the field's equations, and a solve of both together then loses
  the field. With circuit rows the direct solve therefore checks the field's equations and each of the circuit's by their own terms, and refines the solution where one is off by more than 1e-10.
- **What rounding still hides.** The electric field and current of a conductor that carries almost nothing (a post beside two coils that lead each other's current back, or on a voltage without a way
  back), and the voltage or current of a coil beside a conductor under a very large voltage, are small differences of large terms. A `ConductorPotentialWarning` names them where their rounding shows. On those
  3,992 answers 8 were more than 1e-6 off in one of the results without a word (at most 7e-5 on two processor settings), and 27 were told that were not.
- **Why this formulation.** It reuses the validated time-harmonic engine unchanged, so the sinusoidal steady state
  can be compared with it edge by edge on the same mesh. A T–Ω formulation would need cuts for multiply connected
  conductors and coils. A Coulomb-gauged A–φ formulation adds a nodal potential and a constraint with no gain for
  these cases.
- **Time integration** is the same as the 2D module. The grid is uniform ([to rounding](transient_eddy_current.md#time-grid)) and starts from rest:
  `A = 0` at `time[0]`, and sources and wall values act from the first step. The scheme is backward Euler, or BDF2
  `(3 A^{n+1} - 4 A^n + A^{n-1}) / (2 dt)` after `backward_euler_steps` backward-Euler steps (the default is one;
  use two for a current step, see [A current step](#a-current-step)). `dA/dt` in `E`, the currents,
  the loss and the coil voltages is the scheme's own difference quotient. Each distinct step coefficient is factorized
  once (sparse LU), which gives two factorizations at most; the backward-Euler one is released before
  BDF2's is built, so one is held at a time. Without circuit rows, on meshes large enough for the nested-dissection order below, one or two
  backward-Euler steps before BDF2 make no factorization: BDF2's is made first and preconditions conjugate gradients on
  `K + M / dt`, whose eigenvalues then lie between 2/3 and 1 on any mesh. The backward error is at most twice that of a direct
  solve with BDF2's matrix, or the step gets its own factorization. A document with 230,504 unknowns and 20 steps took 252 s instead of 413–423 s.
- **Factorization order.** The step matrix and the Newton matrix of saturable iron are positive definite on the edges. A
  conductor driven by a current or a coil driven by a voltage adds a row and a column, which are scaled to the edges' size
  and leave a positive pivot. From a certain mesh size on (about 5 cells through the thinnest direction and 100 in the
  section of the two shorter ones, a cube of 10 cells a side; the cells are counted along each axis, whatever their shape)
  the matrices are factored with diagonal pivots in a nested-dissection order made once from the mesh positions, the circuit
  unknowns last. With circuit rows the mesh must also have 12,000 unknowns and about 7 cells through its thinnest direction.
  A factor with a rounding-sized pivot, or with a backward error above 1e-10 on a check solve, is made again in SuperLU's
  minimum-degree order with partial pivoting. That is also the factor of smaller and thinner cases, whose results are
  bit-for-bit those before 2026-12-23. [Validation](#validation) states what the dissected factor gains with a circuit and
  how far the answers moved.

Displacement current is neglected. `sigma` and `mu_r` are real, linear and constant per tetrahedron.

## Inputs

| Argument | Meaning |
|---|---|
| `time` | Uniform, strictly increasing instants in s, at least two. `time[0]` is the rest state. |
| `electrical_conductivity` | S/m, a scalar or one value per tetrahedron. `region_conductivity` builds one from region names. |
| `relative_permeability` | A scalar or one value per tetrahedron. |
| `flux_walls`, `wall_vector_potential` | Wall face tags, and a callable `(points (P, 3), t) -> (P, 3)` in Wb/m whose tangential part is imposed, or `None` for zero. |
| `conductors` | `Conductor(regions, terminals)` entries from `galerkin.eddy_current3d`. |
| `conductor_voltage`, `conductor_current` | `{index: value or callback t -> value}` in V or A. A conductor named in neither is held at 0 V (shorted through its walls). A current-driven conductor's voltage is an unknown. |
| `stranded_coils` | `StrandedCoil(current_density, resistance)` entries: A/m² per ampere per tetrahedron, and Ω. |
| `coil_current`, `coil_voltage` | Likewise. A coil named in neither carries 0 A (open). A voltage-driven coil needs a resistance > 0, and its current is an unknown. |
| `time_integration` | `"bdf2"` (default) or `"backward_euler"`. |
| `backward_euler_steps` | Under BDF2, the backward-Euler steps before BDF2 starts: an integer from 1 (default) to the number of steps. 2 for a current step from rest. |
| `tree` | `"bfs"` (default) or `"dfs"`. The results do not depend on it (G12). |
| `solver` | `"direct"` (default: the tree–cotree gauge and sparse LU) or `"hx-pcg"` (an iterative solve, linear materials only; see [Iterative solve (hx-pcg)](#iterative-solve-hx-pcg)). |
| `fallback` | On the `"hx-pcg"` path, when a step solve is not accepted: `"auto"` (default), `"direct"` or `"raise"` (see the iterative solve). |

Refused with a named error:
- a time grid that is not uniform, not increasing, not finite or shorter than two instants;
- a port given both a current and a voltage;
- a voltage-driven coil without a resistance;
- a `backward_euler_steps` that is not an integer, or outside 1 to the number of steps;
- a coil current density that does not vanish where `sigma > 0`, or that is not divergence free on the mesh;
- conductor terminals off the walls;
- currents prescribed for conductors between flux walls that nothing joins, when they do not add up to zero at some step: no solution
  exists ([the way back of a conductor's current](eddy_current_3d.md#the-way-back-of-a-conductors-current)). Opposite currents in a pair are solved,
  and only the difference of their voltages has a value: their common part is given as 0, up to the rounding of the voltages in very poor conductors. A conductor or coil on a voltage, or metal
  without a name, takes the current that is left. If the way back is only a coil on a prescribed current, drive one of the two by its voltage;
- negative or non-finite conductivity;
- complex or ill-shaped wall values, unknown port indices and text for a quantity;
- a coil that links a void shaped like a ring which no flux wall and no conductor closes, even when it carries no current:
  its flux linkage is not defined ([holes through the mesh](magnetostatics_3d.md#holes-through-the-mesh)).
- a singular cotree block (a domain with a hole);
- an unknown `solver` or `fallback`, `solver="hx-pcg"` with `magnetic_material`, and `"hx-pcg"` without PyAMG
  (an `ImportError` that names the option and `galerkin[amg]`).

A mesh with boundary faces that lie on other boundary faces without sharing their nodes warns
(`CoincidentBoundaryFacesWarning`, as in the [time-harmonic engine](eddy_current_3d.md#boundary-faces-that-share-no-nodes)):
the solve sees a gap with n × H = 0 there.

## Results

`TransientEddyCurrent3DResult` holds read-only arrays. Index 0 of every series is the rest state.

| Field | Shape, unit |
|---|---|
| `time` | (S+1,) s |
| `vector_potential`, `electric_field` | (S+1, E) edge dofs of `A` in Wb and of `E` in V |
| `magnetic_flux_density` | (S+1, T, 3) T, per tetrahedron |
| `conductor_voltage`, `conductor_current` | (S+1, n) V and A |
| `coil_current`, `coil_voltage` | (S+1, m) A and V |
| `joule_power` | (S+1,) W: `int sigma \|E\|^2` plus `sum R_c I_c^2` |
| `magnetic_energy` | (S+1,) J: half the integral of `nu \|B\|^2` |
| `source_work` | (S+1,) J: the work of the conductor and coil sources from rest (see [A current step](#a-current-step)) |
| `backward_euler_steps`, `time_integration` | The step rule used |
| `solver_info` | `None` on the direct path; with `"hx-pcg"`: `path` (`"hx-pcg"` or `"direct-fallback"`), the iterations and corrections of every step solve, the port columns' iterations, the AMG levels, the steps stopped at the increment floor (`floor_steps`, `floor_residuals`, `floor_residual_max`), and the setup, solve, matrix-product, preconditioner and projection times |
| `potentials`, `coil_load`, `conductance`, `stiffness`, `gauge`, `space` | For post-processing: the unit DC potentials, the coil loads, the sigma edge mass, `K`, the gauge and the edge space |

## Validation

The cases, references, gates and injected faults were registered before any code on 2026-12-22. **The gates were set
after a probe**: the probe stepped the time-harmonic engine's matrices on the unchanged code base, and each gate was
then set at two to five times the probe's value, or at the method's order bound. "Met" below is therefore not a
blind prediction, except for G9, G10, G11 and the injection I6, which were not probed.

Units are SI and copper has `sigma = 5.8e7 S/m`. The judged run used the committed module, one BLAS thread and
Python 3.12 on Linux.

The cases:
- **Slab:** a conductor `|x| < 0.01 m` filling its box, with the walls stepped to `A = (0, B0 x, 0)`. The reference is
  a Fourier series of 4,000 terms.
- **Sphere:** `a = 0.1 m` in a uniform field stepped to `B0`. The exact exterior field is imposed on the box walls, so
  the box adds no error. With `tau = mu0 sigma a^2` and `lam_n = (n pi)^2 / tau`, the references are
  `m(t) = -2 pi a^3 (B0/mu0) sum 6/(n pi)^2 exp(-lam_n t)` and
  `P(t) = 12 pi sigma B0^2 a^5 / tau^2 sum exp(-2 lam_n t)`. Both come from the interior modes `j1(n pi r / a)`. Their
  transfer functions equal the frequency-domain sphere of `refsol.eddy_current_3d`: the moment to within the series
  tail (≤ 1.3e-4), and the mean loss to 5e-15.
- **Wire:** a round wire with a perfect coaxial return and a 1 V step. The reference is the inverse Laplace transform
  of `1 / (s Z(s))`, with the Bessel impedance of the [3D page](eddy_current_3d.md#validation) evaluated at
  `j omega -> s`. It is inverted by the fixed Talbot method (Abate and Valkó, 2004); M = 24 and M = 32 agree to
  4e-12.
- **RL:** a stranded toroid with a voltage step through `R = 1e-4 Ω`.
- **Transformer:** a current transformer whose solid wire is driven by a current ramp, with the stranded toroid open.

| Gate | Check | Criterion | Measured | Verdict |
|---|---|---|---|---|
| G1 | slab edge dofs vs the interpolant at 0.2 tau (n_x = 32, 64, 128) | ≤ 4e-4 at 32; orders ≥ 1.8 | 1.37e-4, 3.48e-5, 8.91e-6; orders 1.98, 1.97 | met |
| G1b | slab B in L2 / B0 | ≤ 5e-3 at 64; orders ≥ 0.9 | 2.18e-3; orders 1.00, 1.00 (piecewise-constant B) | met |
| G2 | slab loss at 0.2 tau, and at 0.05 and 0.1 tau (n_x = 64) | ≤ 1e-3; ≤ 2e-3; orders ≥ 1.8 | -2.57e-4; -1.02e-3, -7.5e-4; orders 2.03, 2.08 | met |
| G3 | time orders (slab, 25 → 200 steps) | BDF2 ≥ 1.8, BE ≥ 0.9 | BDF2 2.13, 2.06; BE 0.96, 0.98 | met |
| G4 | sphere moment, \|m − m_ex\| / \|m(0+)\| at 0.05, 0.1, 0.2 tau (inside size a/5, a/8) | ≤ 1e-2 at a/8; orders ≥ 1.5 | 3.2e-3, 4.4e-3, 3.0e-3; orders 2.17, 1.90, 1.67 | met |
| G4b | sphere loss at a/8 | ≤ 1e-2 at 0.05 tau; ≤ 1e-1 at 0.1 and 0.2 tau, and below a/5 | -1.6e-3; **-2.0e-2, -5.3e-2** (a/5: -5.0e-2, -1.1e-1) | met (see below) |
| G5 | sinusoidal steady state on the sphere (a/delta = 2, 200 steps per period) vs the time-harmonic engine on the same mesh | edge dofs ≤ 1e-4, mean loss ≤ 2e-3, moment ≤ 1e-3 | 1.8e-5, 4.5e-4, 2.6e-4 | met |
| G5b | 100 → 200 steps per period | ratios ≥ 3 | 4.00, 3.94, 4.00 | met |
| G6 | wire current at 0.05, 0.2, 1 tau_w vs Talbot (surface size a/10; a/6) | ≤ 1e-2 (a/10); ≤ 2e-2 (a/6) | 3.1e-3, 1.5e-3, -2.8e-4; a/6 ≤ 5.6e-3 | met |
| G7 | the recovered current fed back as the drive (wire; RL coil) | voltage and field ≤ 1e-9 | wire 6.3e-10, 8.9e-13; coil 3.5e-13, 1.5e-14 | met |
| G8 | RL current at tau_L, 2 tau_L, 5 tau_L vs the exponential (L from `inductance_matrix_3d` on the same mesh) | ≤ 1e-4 | 6.1e-6, 3.3e-7, 1.6e-7 (both meshes) | met |
| G9 | transformer `V2 = M' l dI/dt` during the ramp; `V2` after it / ramp value | ≤ 1e-2; ≤ 1e-8 | 4.4e-4; 2.0e-9 | met (not probed) |
| G10 | energy balance `int V I dt = W(T) + int P dt` | BDF2 ≤ 1e-2; BE reported | BDF2: wire -4.4e-6, RL -1.5e-6, transformer 4.3e-7; BE: wire 7.7e-4, transformer 5.5e-3, RL 3.1e-4 (the RL value was run after the results) | met (not probed) |
| G11 | DC limit after 30 tau_w: current vs `G V`, B vs `magnetostatics3d` | ≤ 1e-6 | -1.7e-15; 3.8e-14 | met (not probed) |
| G12 | `tree="bfs"` vs `"dfs"` | B and loss ≤ 1e-10 | 9.2e-13, 4.5e-14 | met |
| G13 | zero sources stay at rest | exactly 0 | 0 | met |
| G14 | two runs in one process and a fresh process | identical bytes | identical | met |
| G15 | refusals | named errors | — | met |
| G16 | six injected faults | each detected | all six (below) | met |

**G4b's later times.** The loss at 0.1 and 0.2 tau is 2.0 % and 5.3 % low, inside the 10 % criterion and halved from
the coarser mesh. The likely cause, checked after the results, is the decay rate of the slowest mode. The loss
decays as `exp(-2 lam_1 t)`, so a relative error `delta` in the discrete `lam_1` gives a loss error that grows like
`2 delta lam_1 t`. Between 0.1 and 0.2 tau the discrete loss decays 3.4 % (a/5) and 1.7 % (a/8) faster than the
series. The polygonal sphere accounts for about a third of that: its volume is 1.4 % and 0.57 % short, which
raises `lam_1 ∝ 1/a^2` by about 1.0 % and 0.4 %. The remainder is the mesh's own eigenvalue error. The moment
decays at the same rate. Its error is measured against `m(0+)` (G4), so it stays at a few 1e-3.

**Injections** (G16). Each was set through a test hook of the module, one process each.

| Injection | Expected | Result |
|---|---|---|
| I1 the σ-mass term dropped | G1 fails | refused: the all-conductor slab's cotree block is singular without it |
| I2 BDF2 coefficient 1.5 → 1.45 | G3 order < 1.5 | order -6.3 |
| I3 sign of the current-drive constraint flipped | G7 ≥ 1e3 × its gate | voltage error 1.0 |
| I4 coil resistance ignored | G8 ≥ 10 × its gate | 4.0 |
| I5 wall values frozen at the first step | G5 ≥ 10 × its gate | 1e4 × |
| I6 tree run through conductor edges | G5 or G4 ≥ 10 × its gate | loss 0.77, moment 0.67 (≥ 670 ×) |

I1 was registered to fail G1 by 100 times its bound. The solve refuses instead, which is a detection, but not by the
registered measure.

**The dissected factor with a circuit** (2026-12-24, criteria registered before the answers were compared). Every solve of the
tests with a circuit, about 19,450 on each of two processor settings, was made with both factors, whatever the mesh size.

| Gate | Check | Criterion | Measured | Verdict |
|---|---|---|---|---|
| F1 | change of a solve's edge values and circuit unknowns against partial pivoting, each relative to its largest | ≤ 1e-10 | 3.6e-10 and 2.3e-7; 2,421 and 2,391 solves above | **registered, not met** |
| F2 | largest distance from an answer refined in extended precision, against partial pivoting's (about 2,100 solves each) | ≤ 2 times | 9.6e-11 against 1.3e-10 and 1.7e-10 against 1.2e-10 (edges); 9.7e-9 against 1.9e-8 and 1.4e-7 against 1.8e-7 (circuit) | met |
| F3 | a factor that fails its checks | the bits of partial pivoting | identical | met |
| F4 | time of one factorization, its order and checks included, on ten boxes not used to set the limits, 17 of 20 matrices above them | none slower than 1/0.9 times partial pivoting; median ≥ 2 times as fast | 2.0 to 17.7 times as fast, median 5.0 | met |

F1 is missed where partial pivoting's own answer is as uncertain: a conductor's voltage or a coil's current can be a small
difference of large terms.

The limits for a circuit were set from the same time (median of three to nine, one BLAS thread) after wider ones had failed:

| Rule tried | Times as fast as partial pivoting |
|---|---|
| 9,000 unknowns | 0.84 to 1.23 on five slender bars |
| the limits without a circuit | 0.57 to 1.46 on seven of 16 matrices, plates of 5 and 6 cells the slowest |
| those and 12,000 unknowns | 0.56 to 1.23 on seven of 25, six of them plates of 5 and 6 cells |
| those and 7 cells through the thinnest direction (used) | 2.0 to 17.7 (F4) |

The new tests run in 52 s by default, single thread; the fine meshes are marked slow. Linux only so far.

## Saturable iron

`solve_transient_eddy_current_3d(..., magnetic_material={region: FrohlichBH | BHCurve}, iteration_limit=50)` takes
the single-valued isotropic B–H curves of [3D magnetostatics](magnetostatics_3d.md#nonlinear-bh), with the same laws:
interpolation, extrapolation and the energy density w(|B|) = ∫H dB. A curve region keeps `relative_permeability` 1.
The nonlinear material, its consistent tangent and the line search are magnetostatics3d's own, shared through
`galerkin._magnetostatics3d_common`; there is one B–H implementation. Iron may conduct: its eddy currents and loss are
part of the solve. With `magnetic_material=None` the engine is the linear one, bit for bit.

Each step minimises a convex functional of a over the cotree:
½ a·(K0 + c M_σ) a + Σ V_T [w(|B_T|) − ν0 |B_T|²/2] − a·(loads), with K0 using the curves' initial reluctivity ν0.
The circuit unknowns are eliminated into it: a voltage-driven coil adds (c/2R)(b·a)², and a current-driven conductor's
voltage is eliminated through its DC conductance. Newton starts from the previous step. Its matrix is the consistent
tangent K0 + c M_σ + V curlᵀ[ν I + (dH/dB − ν) b̂b̂ᵀ] curl, bordered by the circuit rows as in the linear engine and
factorised at every iterate, except when it is the matrix just
factorised: a step starts from the last state of the step before. Its step is damped by magnetostatics3d's Armijo line search on the functional. Newton
stops by magnetostatics3d's rule: the free residual and the correction both ≤ 1e-10. It also stops when the free
residual is ≤ 1e-13. The residual is a max norm over the cotree, divided by the largest of the step's load, its
σ-mass history term and the magnetic force, so the test keeps its meaning when the drive passes through zero. The
second rule was added after a probe on the solenoid core, where the residual reached 1e-16 while the correction
stayed at 2–8e-10. A step that does not converge within `iteration_limit` raises a ValueError naming the step, its
time and the last residual and correction. Steps are not rejected or shortened: the time grid stays uniform.

The result adds `magnetic_coenergy`, and `newton_iterations` and `newton_stop` per step (1 for the first rule, 2 for
the floor). `magnetic_energy` is ∫H·dB over iron plus ½ν|B|² elsewhere.

**Choosing the step.** In saturation the incremental permeability falls by about μ_i, which is 1000 for the test
curve, so the circuit's time constant L_inc/R falls with it. A uniform step that resolves the unsaturated rise
crosses the saturation knee in a few steps. The flux linkage stays accurate, because it changes at the bounded rate
V − R i. The current can be off by tens of per cent in the steps around the knee (N3r below: 11 % at 100 steps, 2.4 %
at 400). To follow the current, take dt ≲ L_inc/(10 R) at the largest current, with L_inc ≈ L0/μ_r,inc and
μ_r,inc = (1/μ0) dB/dH at the peak flux density.

### Saturable iron: validation

Registered before the code (2026-12-22, with one amendment before the code). The thresholds of N2–N5 were set after a
probe that stepped the problem with the existing pieces on the unchanged code, at two to five times its values or at
its trend. N1 and N6 are blind. The curve is Frohlich, μ_i = 1000, B_s = 1.6 T; steel σ = 2e6 S/m. Measured on Linux
with the Haswell and SkylakeX OpenBLAS kernels (one thread), equal to the digits shown:

| Gate | Case and reference | Criterion | Measured | Verdict |
|---|---|---|---|---|
| N0 | linear runs unchanged (the linear digest under each kernel) | bit-identical | identical | met |
| N0b | magnetostatics3d after the move (nonlinear toroid core, two curves, two currents) | bit-identical | identical | met |
| N1 | DC limit: a conducting core after 30 τ against `solve_magnetostatics_3d` with the curve | B ≤ 1e-8 | 3.4e-10 | met |
| N2 | slab \|x\| < 5 mm, a 1 T flux step, 0.1 ms (a sharp saturated front), against a 1D finite-volume solution written in the test (4,000 cells, SciPy BDF); B in L2 | ≤ 2.5e-2 at n_x = 64; orders ≥ 0.8 | 4.48e-2, 2.31e-2, 1.11e-2; 0.95, 1.07 | met |
| N2b | B in the middle (the front has not arrived) | ≤ 1e-4 | 2.0e-8 | met |
| N2c | 50 → 200 steps change the error by | ≤ 0.1 × the mesh error | 1.3e-5 | met |
| N3 | inrush: magnetostatics3d's solenoid with a saturating core, 10 V through 0.5 Ω (20 A steady, B = 1.53 T in the core), against dλ/dt = V − R i(λ) solved by SciPy with λ(i) in closed form; max λ error over time | ≤ 2e-2 at 400 steps; decreasing | 3.93e-2, 1.48e-2, 6.62e-3 (100, 200, 400 steps) | met |
| N3b | the steady current against V/R | ≤ 1e-9 | 6.7e-16 | met |
| N3c | λ at the end against the closed form (the mesh error) | ≤ 5e-3, smaller on the finer mesh | 2.6e-3, 1.3e-3 | met |
| N3r | max current error over time (reported) | — | 0.109, 0.082, 0.024 | reported |
| N4 | tangent against a central difference of the force | ≤ 1e-8 | 7.1e-9 | met |
| N5 | Newton iterates per step | ≤ 30 | ≤ 30 in every judged run (asserted); 13 in N1, the only maximum recorded | met |
| N5b | steps stopped by the floor rule: five more full Newton iterates change B by | ≤ 1e-9 | ≤ 4.5e-10 (86 of 100 steps; 14 by the first rule) | met |
| N6 | energy balance ∫ Σ V I dt = W(T) + ∫ P dt (BDF2) | ≤ 1e-2 | inrush −1.4e-3; conducting core −4.0e-4; current-driven iron wire −5.3e-3; **DC limit (a current step) −2.87e-2** | **registered, not met** on the DC-limit case; met on the other three |
| N7 | two runs and a fresh process | identical bytes | identical | met |
| N8 | refusals (a curve with μ_r ≠ 1, a curve that is not FrohlichBH/BHCurve, an unknown region, an empty map, a bad `iteration_limit`, non-convergence naming the step) | named errors | named | met |
| N9 | four injected faults | each detected | all four (below) | met |

Backward Euler on the inrush balance: 2.2e-3 (reported).

**N6 on the DC limit, investigated after the results.** That case drives the coil with a 20 A current step. Summing
the scheme's own per-step work instead of the trapezoid gives the same −2.87e-2, so the quadrature is not the cause.
The first step's work is 1.78 times the whole run's, so the following steps return energy: the coil voltage after a
current step undershoots below zero (0.65 V, then −0.26 V). With backward Euler the same case gives +0.50: the first
step dissipates the work of the jump instead. Both come from discretising a discontinuous current drive in time: the
coil's air flux jumps at t = 0⁺. Saturation is not the cause. A voltage drive, or a current that starts at its
steady value, balances to within 5.3e-3 (N3 and the other N6 cases).

The four injections, each in a scratch checkout of the code:

| Injection | Expected | Result |
|---|---|---|
| J1 the tangent's dH/dB term replaced by ν (a secant tangent) | N4 ≥ 1e3 × its bound | 3.2e-2 |
| J2 the σ mass dropped on the nonlinear path | N2 fails | detected: the line search refuses the slab's first step |
| J3 the energy reported as ½νB² (secant) instead of ∫H dB | N6 ≥ 10 × its bound | iron wire 0.156 |
| J4 the coil's (c/R) b bᵀ term left out of the Newton matrix | N5 or N3 fails | Newton does not converge in the first step (named) |

TEAM problem 10 (steel plates around a coil) was not evaluated: it is not on COMPUMAG's TEAM problems page, so there
is no description or data to use. The 2D transient engine takes no B–H curve, so there is no nonlinear 2D twin.

**Size.** The largest measured case, the solenoid at 33,874 cotree unknowns, peaked at 0.35 GB (one process, ten
steps, one BLAS thread). At these sizes the fixed cost of the process dominates the peak, so a fit does not
extrapolate. An estimate from the linear engine's records: a complex sparse LU of 1.8e5 unknowns took 11.8 GB, and a
real one needs about half the memory per entry. That puts about 2.5e5 cotree unknowns in 13 GB for one factorisation,
plus the time series, about 8 (K + 1)(3E + 3T) bytes. This is an estimate, not a measurement.

## A current step

A current switched on at t = 0 from rest makes the flux linkage jump at t = 0⁺: the air part of the inductance acts
at once. BDF2 started after a single backward-Euler step differences across that jump at its first BDF2 step, so
the port voltage undershoots: −1.28 V after +2.57 V on a linear coil, −0.26 V after +0.65 V on a saturating core.
For such a drive, start BDF2 after two backward-Euler steps:

```python
r = solve_transient_eddy_current_3d(mesh, time=t, electrical_conductivity=sigma, stranded_coils=[coil],
                                    coil_current={0: 20.0}, backward_euler_steps=2)
balance = (r.source_work[-1] - r.magnetic_energy[-1] - np.trapezoid(r.joule_power, r.time)) / r.source_work[-1]
```

The default stays one step, so existing results do not change. Three or more steps add numerical dissipation: on the
saturating core a third step moved the balance to +4.7e-2 in the probe.

**The work of the sources.** A time trapezoid of Σ V I misprices the jump: its first interval gives ½ V₁ I₁ Δt for
a step whose work is ∫ I dλ. `source_work` is the running sum over steps and ports of
½ (I_{k−1} + I_k)(ψ_k − ψ_{k−1}), where ψ is the scheme's own integral of the port voltage: the step's coefficients
applied to ψ, so ψ_k − ψ_{k−1} = V_k Δt on a backward-Euler step. For a coil ψ is its flux linkage plus R times the
scheme's integral of its current, so the magnetic part is ½ (I_{k−1} + I_k)(λ_k − λ_{k−1}). The rule is exact for the
jump of a linear inductance and second order under BDF2. A solid conductor has no flux linkage of its own; ψ serves
every port alike.

**Validation (registered before the code, 2026-12-22, with one amendment before the code; the increment solve is a
second amendment, post hoc, after the first judged run).** The gates came after a
probe that patched the step schedule in memory on the unchanged engine. C2b's bound was set from that probe. The
amendment replaced the work formula ½ (I_{k−1} + I_k) V_k Δt, which is first order on BDF2 steps, with the one above,
and added C7b. Cases: RL, the air toroid coil (R = 1 mΩ) under a 1 A current step, 100 steps to 5 µs; wire, the
round wire of G6 under a 1 A conductor current step, 400 steps to τ_w; core, the saturating conducting core of N1
under a 20 A coil current step, 300 steps to 30 τ. Measured on Linux with the Haswell and SkylakeX OpenBLAS kernels
(one thread), equal to the digits shown:

| Gate | Check | Criterion | Measured | Verdict |
|---|---|---|---|---|
| C1 | energy balance with `source_work` and the trapezoid loss, `backward_euler_steps=2` | ≤ 1e-2 | RL 1.2e-14; wire −1.17e-3; **core +4.88e-2** | **registered, not met** on the core; met on RL and the wire |
| C2a | the voltage after the first step does not go negative, RL and wire, two start steps | min V ≥ 0 | RL +1.0e-3 V (= R I); wire +9.2e-8 V | met |
| C2b | the same on the core, two start steps (bound set after the probe) | min V ≥ −5e-2 × the first step's voltage | −1.54e-2 V against 0.655 V (−2.3e-2 of it) | met |
| C2c | backward Euler throughout, all three | min V ≥ 0 | RL 1.0e-3 V; wire 9.2e-8 V; core 0 | met |
| C3 | the default unchanged | the linear digest under each kernel; N2, N3 to the last digit | identical | met |
| C4 | BDF2's order with two start steps (G3's slab, 25 → 200 steps) | last order ≥ 1.8 | 2.05, 2.02 | met |
| C5 | G5's sinusoidal steady state with two start steps | G5's bounds | 1.8e-5, 4.5e-4, 2.6e-4; ratios 100 → 200 ≥ 3.9 | met |
| C6 | refusals of `backward_euler_steps` | named errors | named | met |
| C7 | `source_work` is the formula above, zero at rest; for a coil ψ − R ψ^I = b·a | 1e-12 relative | within the bound (asserted) | met |
| C7b | `source_work` under smooth drives against closed forms (RL under I = sin ωt and V = sin ωt, with the mesh's inductance) and the wire at 1600 steps; one and two start steps | order 100 → 200 ≥ 1.8 | RL current 1.97, 1.94; RL voltage 1.95, 2.08; wire 1.98, 1.92 | met |
| C8 | three injected faults | each detected | J1 the keyword ignored: C2a −1.28 V (RL); J2 the end-of-step current: C1 on RL 0.48 (48 × its bound); J3 the point formula V_k Δt on BDF2 steps: C7b orders 1.00, 0.98 | met |

"The voltage does not go negative" is therefore met on the linear cases and **registered, not met** on the saturating
core with two start steps. There BDF2, which is not monotone, still undershoots by 2.3 % of the first voltage; C2b's tolerance
was set after the probe. Where strict non-negativity matters, use `time_integration="backward_euler"` (C2c), which is
first order.

**C1 on the core, investigated before the code (probe, not a gate).** At 300 steps the first two steps carry 99 % of
the core's loss (0.551 of 0.554 J). With 600 and 1200 steps the work (0.80, 0.91, 1.05 J) and the loss (0.55, 0.75,
0.86 J) still rise, and the residual changes sign (+4.9e-2, −4.7e-2, −2.1e-2). The eddy loss of a current step into
a conducting saturating core is concentrated at t = 0⁺ and is not resolved in time at 300 steps. The earlier
formula's −4.1e-3 on this case was a cancellation of its first-order error against that, not a balance.

**The start refined, after the results (post hoc).** The time grid is uniform, so the span of the first two coarse
steps (0 to 0.2 τ) was run on its own from rest with 2 to 128 steps. The residual over that span falls from +5.3e-2
(2 steps) to −2.1e-2 (8), −1.4e-2 (16) and −1.0e-2 (32), then stays at −1.1e-2 (64) and −1.6e-2 (128). The magnetic
energy at its end converges (0.2069 J), but the work (0.80 → 1.38 J) and the loss (0.55 → 1.20 J) still grow at 128
steps (Δt = τ/640). Refining the start removes most of the residual, so the coarse grid's +4.9e-2 is a time-resolution
effect. The jump's work and loss themselves are not converged at the finest step tried, so the balance of this case
is not established at any step size tried.

Why, also post hoc. A Newton stop 100 times tighter leaves the 64- and 128-step residuals unchanged to 1e-9, so the
stop is not the cause. The surface saturates at once (peak |B| 1.55 T, differential μ_r 3.7 there), and the diffusion
time μσh² of the smallest core cell (h = 4.4 mm) falls from 4.8e-2 s unsaturated to 1.7e-4 s saturated, ten times
below Δt = 1.7e-3 s at 128 steps; the saturated skin is never resolved in time. The same span with a linear core
(μ_r 1000, cell time 4.8e-2 s) converges: its residual falls from −7.6e-2 at 2 steps to −3.2e-3 at 128, and its work
and loss converge at order about 0.6, near the Δt^(1/2) of a loss rate that decays as t^(−1/2) after a step. The
saturating core's work increments still shrink only at order 0.2–0.4 at 128 steps. The terms are measured by
different rules: the work by the current trapezoid against the scheme's integral of V, the loss by the time trapezoid
of the step-end Joule power (zero at rest), the energy at the end.

**Guidance.** To resolve a current step into saturating conducting iron, Δt must fall below μ_d σ h² of the
saturated surface cells (μ_d the differential permeability there), which can be orders of magnitude below the
unsaturated time constant. Otherwise drive a short ramp instead of a step, and do not read the loss of the first
interval to the accuracy of the rest of the run.

## Iterative solve (hx-pcg)

`solver="hx-pcg"` solves each step's system K + c M_σ (c = 1/Δt for backward Euler, 1.5/Δt for BDF2) on every edge
off the flux walls, without the tree gauge, by conjugate gradients. It needs the optional PyAMG dependency
(`galerkin[amg]`) and takes linear materials only.

- **Kernel.** The matrix is singular on the gradients of potentials that are constant on each conductor-and-wall
  group, as in the time-harmonic `hx-pcg` (σM_σ/Δt removes the gradient kernel inside a conductor). Every load the
  engine builds is orthogonal to it. The residual and the preconditioner output are projected off it at every
  iteration.
- **Preconditioner.** The real auxiliary-space (Hiptmair–Xu) operator of the time-harmonic solve, built on the step
  matrix itself: one symmetric Gauss–Seidel sweep, the nodal vector interpolation with one smoothed-aggregation
  V-cycle, and a gradient correction on the vertices of conducting tetrahedra. It is set up once per step
  coefficient, so twice at most, and one is held at a time.
- **Tolerances.** Those of the time-harmonic solve in real arithmetic: power-of-two scaling, relative tolerance
  1e-13 against the norm of the load, the iteration cap ceil(100 n^(1/3)), and up to three corrections accepted on B
  (max |curl e| ≤ 1e-12 max |B|; on the increment steps max |B| is the largest of the new field's, the previous
  step's and the run's largest so far, so a drive passing through zero or switched off is accepted).
- **Ports.** Current-driven conductors and voltage-driven coils border the direct system. Here they are eliminated
  by a Schur complement: once per coefficient their columns A_c⁻¹[−M_σ d, b] are solved; each step then needs one
  solve and a small dense system of the port equations.
- **Increments.** Each step solves for the change from the previous step, δ = a₀,k − a₀,k−1, from the load
  f_k − A a₀,k−1. The relative tolerance then applies to the change itself, with an absolute floor of
  2^-52 ‖|A||a₀,k−1| + |f_k|‖ on its residual. A step whose change is already below the floor keeps the previous
  solution and is listed in `solver_info["floor_steps"]`, with its final residual over the norm of its full load in
  `solver_info["floor_residuals"]` (the largest in `floor_residual_max`). Corrections are accepted on the full field's B.
  This was added after the first judged run (post hoc, below). A plain warm start, starting each step's full solve
  from the previous solution, saved only 6–7 % of the iterations on the selection cases and is not used.
- **Fallback.** When a step solve is not accepted (the cap, a breakdown, a failed projection, no accepted
  correction):
  - `fallback="auto"` (default) solves the whole run directly, unless the direct solve's estimated peak memory
    exceeds the memory available. The estimate is about 2.88e-6 N^1.20 GiB for N cotree unknowns, a fit on box
    meshes; other geometries fill differently. The memory available is the smaller of `MemAvailable` and the room
    under a cgroup limit on Linux, the free and inactive pages on macOS, and Windows's own number there. If it exceeds that, the run raises `TransientEddyCurrent3DConvergenceError` naming the
    estimate, the memory and the failed step. If neither memory reading is available, it solves directly.
  - `"direct"` always solves directly.
  - `"raise"` always raises `TransientEddyCurrent3DConvergenceError`.

`solver_info["path"]` says which ran.

**Validation (registered before the code, 2026-12-22, with one amendment before the code; the increment solve is a
second amendment, post hoc, after the first judged run).** The agreement bound 1e-10 is the time-harmonic
`hx-pcg`'s, fixed from the tolerances before any comparison. Cases:
- R1: G1's slab;
- R2: G6's wire driven by current;
- R3: G8's air toroid driven by voltage;
- R4: G9's current transformer;
- R5: a unit box with a conducting cube in its middle, all faces walls with a stepped uniform field, `box_mesh(n, n, n)`.

Measured with the increment solve, on Linux with the Haswell and SkylakeX OpenBLAS kernels (one thread). Each
difference is max |hx-pcg − direct| / max |direct| over the run; the largest over B, the loss, the energy, the source
work, the port currents and the port voltages is listed, with the port voltage separately where it is larger.

| Case | Largest difference (Haswell / SkylakeX) | Largest iterations per step | Gate 1e-10 |
|---|---|---|---|
| R1 slab, BDF2 and backward Euler | 2.2e-14 / 2.2e-14 | 45 | met |
| R2 wire, three step rules | 5.3e-13 / 5.2e-13 (voltage) | 29; ports 48 | met |
| R3 air toroid, two step rules | 7.9e-14 / 1.0e-13 | 0; ports 48 | met |
| R4 transformer | 5.6e-12 / 9.0e-12; voltage 7.2e-10 / 8.0e-10 | 43; ports 103–104 | **not met** (voltage) |
| R5 box, n = 12, 16 | 1.1e-13 / 1.2e-13 | 84, 89 | met |

- The default `solver="direct"` is unchanged: G14's digest per kernel is the same, the default never imports PyAMG.
- Iteration growth on R5 from n = 12 to 24: 84, 89, 94, 100 (SkylakeX 101), 1.19 times, against the bound 2.
- The energy balance (source work against the trapezoid loss) of R2–R4 agrees with the direct solve's to 1.7e-13
  (the gate 1e-8).
- G1, G2's slab and G4's sphere meet their own analytic bounds on the hx-pcg path. Two runs, in one process and in a
  fresh one, give identical bytes.
- R4's secondary voltage goes to about 1e-13 V after the ramp. There the difference is 7.2e-10 of its peak against
  the bound 1e-10, and the direct solve itself moves by 7.6e-10 when σ changes by one part in 2^52 (see
  [Limits](#limits)). Read R4's voltage after the ramp to about 1e-9 of its peak. The registered solve, before
  the increments, missed by 7.3e-10 / 8.6e-10.
- The increment solve against the registered one (Haswell, iterations of all step solves and solve time):

  | Case | Registered | Increments | Steps at the floor |
  |---|---|---|---|
  | R1 | 1,147 its, 1.6 s | 569 its, 0.7 s | 23 of 25 |
  | R2 | 4,752 its, 9.3 s | 1,743 its, 3.5 s | 97 of 100 |
  | R4 | 20,513 its, 142 s | 5,947 its, 43 s | 172 of 200 |
  | R5 n = 24 | 302 its, 54 s | 199 its, 39 s | 0 of 3 |

  R3 needs no iterations (σ = 0: its load comes from the port alone). A step stopped at the floor leaves a residual
  of at most 7.6e-15 of its full load on these cases (1.25e-12 has been measured on another). R4's whole field at the last instant differs from the direct solve by
  5.4e-13, 6.0e-13 and 8.6e-13 (relative) over 50, 100 and 200 steps: the floor does not accumulate.

**Robustness and size**, on the registered solve before the increments unless stated (judged only as solved
without a fallback; all were):
- On R5's box at n = 12: Δt = 1e-4, 1e-2, 1 and 100 times the cube's diffusion time take 91–93, 67–73, 50–52 and
  49 iterations per step; σ = 1e3, 1e6 and 6e7 S/m take 49, 67–73 and 89–91; two conductors in contact at 1e6 and
  1e2 S/m take 67–71; a mesh stretched 20 : 1 : 1 takes 467–491.
- A load with a kernel component of rounding size (64 · 2^-52 of its norm) is accepted with the projection and
  refused without it.
- Two faults injected in the registered checks are not caught by any test, and no test is offered for them: with
  the conductor-gradient correction removed, R5 still converges in fewer iterations (71 and 85 against 85 and 102
  at n = 12 and 24), so the correction is not needed there; and with the kernel projection removed inside the
  iteration, every load the engine builds is already orthogonal to the kernel, so R3 agrees to 2.1e-14. The
  projection matters only for a load with a kernel component, as in the line above.
- At `box_mesh(40, 40, 40)` (383,661 cotree unknowns, 433,720 edges), where the direct solve ran out of 12 GiB,
  hx-pcg solved three steps in 544 s at a peak of 1.6 GiB with the increments (121, 59, 59 iterations; 712 s and
  121, 124, 124 before). The direct solve at n = 24 (81,685 cotree unknowns) took 231 s and 2.6 GiB; hx-pcg took
  52 s and 0.39 GiB.
- The fallback's memory estimate against the measured direct peak: 0.79–1.06 on the boxes, 0.27–0.39 on the slab,
  the wire, the toroid and the transformer, so it underestimates other geometries by up to a factor of 3.7.
- On R1 the preconditioner takes 82 % of the solve time and the matrix products 2 %; on the box at n = 20 the
  projections take 70 %.

## Limits

- **TEAM problems are not evaluated.** A conductor with a hole, such as a ring or the plate of TEAM 7, can be solved when
  its hole is meshed as air: only the whole mesh, air and conductors together, must have no ring void.
- Lowest-order edges: `B` is piecewise constant and first order in `h`. The edge dofs and the loss converge at
  second order on the slab.
- The direct sparse LU limits the mesh size as for the time-harmonic engine (see its
  [size limits](eddy_current_3d.md#size-limits)); on a fully 3D box mesh here it stopped between 279,019 and
  383,661 cotree unknowns (12 GiB). `solver="hx-pcg"` goes further, for linear materials only (it refuses saturable
  iron). On a mesh stretched 20 : 1 : 1 it needs about seven times the iterations (467–491 per step against
  67–73), and a conductivity contrast of 1e4 between conductors in contact takes 67–71.
- `solver="hx-pcg"` iterates on every step, while the direct solve factorises once per step coefficient and then only
  back-substitutes: on R5's box at n = 16, 3 steps took 15.7 s direct and 6.5 s hx-pcg, 30 steps 19.1 s and 56.3 s.
  Use it for few steps or when the direct solve does not fit in memory.
- The B acceptance 1e-12 is not always attainable: a 20 mm bar with μr = 300 and a 0.1 mm gap was not accepted at
  the first step after 430 to 1,300 iterations, while 1e-9 was accepted there and agreed with the direct solve to
  1.2e-11 in B. `fallback="auto"` then solves directly (memory permitting); `"raise"` raises.
- In the air, `vector_potential` and `electric_field` of the hx-pcg path are in another gauge than the direct solve's
  (the two differ by a gradient there); B, the loss, the energy and the port quantities agree.
- The accuracy is relative to the largest field of the run so far: after a source is switched off, a field that
  dropped to 1e-6 of the largest agreed with the direct solve to 6.2e-9 of itself (2.5e-9 with a 100 S/m conductor),
  one that dropped to 1e-12 only to 6.4e-3 of itself without a conductor; both within 3e-14 of the largest field.
- A very weak conductor in contact with a good one loses relative accuracy. In one bar with a weak and a good half, the electric fields of the weak half from the
  direct solve and from `hx-pcg` differed by 6e-10 of the largest at a conductivity ratio of 1e8, by 2e-6 at 1e11 and by 2e-3 at 1e13. Above 1e12 a `ConductorPotentialWarning` says so.
- With saturable iron or `hx-pcg`, `magnetic_energy` and the flux density lose digits where `A` is almost only a gradient: after steps far longer than the time constants under a voltage. A
  `ConductorPotentialWarning` says so.
- `fallback` applies to `solver="hx-pcg"` only: `"raise"` or `"direct"` with the direct solver is refused.
- A port voltage that falls to almost nothing after a ramp is known only to rounding, with either solver. On G9's
  current transformer the secondary voltage after the ramp is about 1e-13 V, against 1.1e-4 V during it. Changing σ
  by one part in 2^52 moves the direct solve's value there by 7.6e-10 of the peak voltage. Read such a voltage to
  about 1e-9 of the peak, not closer.
- Saturable iron through single-valued isotropic B–H curves ([Saturable iron](#saturable-iron)). Not offered:
  hysteresis, anisotropy, laminated cores (no homogenisation), temperature dependence, rejected or adaptive steps.
  A current step into a conducting saturating core misses the energy bound (N6, and C1 with
  `backward_euler_steps=2`); see [A current step](#a-current-step).
- A current-driven solid conductor that fills the whole domain (no air for the gauge tree) leaves the step matrix
  singular; the gauge needs air around a current-driven conductor.
- Not offered: motion, P2 edges, adaptive time steps, or external circuits beyond one
  resistance per coil (use [`galerkin.circuit_eddy_current3d`](circuit_eddy_current_3d.md)). Losses inside the strands are not modelled.
- An internal module: no unit surface or registry names yet.
- Validated on Linux. Other platforms are checked by the project's platform tests.
