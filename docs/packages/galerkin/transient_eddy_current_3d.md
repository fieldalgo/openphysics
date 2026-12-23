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
from galerkin.transient_eddy_current3d import solve_transient_eddy_current_3d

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
- **Why this formulation.** It reuses the validated time-harmonic engine unchanged, so the sinusoidal steady state
  can be compared with it edge by edge on the same mesh. A T–Ω formulation would need cuts for multiply connected
  conductors and coils. A Coulomb-gauged A–φ formulation adds a nodal potential and a constraint with no gain for
  these cases.
- **Time integration** is the same as the 2D module. The grid is uniform ([to rounding](transient_eddy_current.md#time-grid)) and starts from rest:
  `A = 0` at `time[0]`, and sources and wall values act from the first step. The scheme is backward Euler, or BDF2
  `(3 A^{n+1} - 4 A^n + A^{n-1}) / (2 dt)` after one backward-Euler step (the default). `dA/dt` in `E`, the currents,
  the loss and the coil voltages is the scheme's own difference quotient. Each distinct step coefficient is factorized
  once (sparse LU), which gives two factorizations at most.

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
| `tree` | `"bfs"` (default) or `"dfs"`. The results do not depend on it (G12). |

Refused with a named error:
- a time grid that is not uniform, not increasing, not finite or shorter than two instants;
- a port given both a current and a voltage;
- a voltage-driven coil without a resistance;
- a coil current density that does not vanish where `sigma > 0`, or that is not divergence free on the mesh;
- conductor terminals off the walls;
- negative or non-finite conductivity;
- complex or ill-shaped wall values, unknown port indices and text for a quantity;
- a coil that links a void shaped like a ring which no flux wall and no conductor closes, even when it carries no current:
  its flux linkage is not defined ([holes through the mesh](magnetostatics_3d.md#holes-through-the-mesh)).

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
| `magnetic_energy` | (S+1,) J: `1/2 a^T K a` |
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

The new tests run in 52 s by default, single thread; the fine meshes are marked slow. Linux only so far.

## Limits

- **TEAM problems are not evaluated.** A conductor with a hole, such as a ring or the plate of TEAM 7, can be solved when
  its hole is meshed as air: only the whole mesh, air and conductors together, must have no ring void.
- Lowest-order edges: `B` is piecewise constant and first order in `h`. The edge dofs and the loss converge at
  second order on the slab.
- The direct sparse LU limits the mesh size as for the time-harmonic engine (see its
  [size limits](eddy_current_3d.md#size-limits)). There is no iterative solve.
- Linear materials only. Not offered: motion, P2 edges, adaptive time steps, or external circuits beyond one
  resistance per coil (use [`galerkin.circuit_eddy_current3d`](circuit_eddy_current_3d.md)). Losses inside the strands are not modelled.
- An internal module: no unit surface or registry names yet.
- Validated on Linux. Other platforms are checked by the project's platform tests.
