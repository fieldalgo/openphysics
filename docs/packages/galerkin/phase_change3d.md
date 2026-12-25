# Phase change in 3D by the enthalpy method

**English** | [한국어](../../locales/ko/pages/packages/galerkin/phase_change3d.md)

**At a glance**

- **What it does:** `galerkin.phase_change3d.solve_phase_change_heat_3d` advances 3D transient heat conduction with
  solid–liquid phase change on a fixed P1 tetrahedron mesh (`Mesh3D`). It is the 3D counterpart of the 2D region solve
  of [phase change](phase_change.md#several-material-regions): one material per mesh region, inert or melting
  (isothermal or across a mushy range), k and c per phase, k(T) tables. Latent heat is carried by the nodal lumped
  mixture enthalpy, and each backward-Euler step is solved by the 2D engine's semismooth Newton method.
- **Boundaries:** prescribed temperature on exterior nodes (constant or callback(time)), and constant inward flux,
  convection and surface radiation ε σ (T⁴ − T_amb⁴) on `tagged_faces`, as [3D transient heat](transient_heat3d.md)
  takes them.
- **Large meshes:** above 10,000 free nodes each Newton direction is solved iteratively (conjugate gradients or
  GMRES), and `stored_steps` keeps nodal fields only at chosen times.
- **Documents:** the document kind `thermal.phase_change3d` runs it from a format 0.3 `3d` component
  ([3D phase change documents](../simcase/thermal_phase_change3d.md)).
- **Limits:** constant boundary data and sources; no flow, density change, supercooling or contact resistance;
  only `box_mesh` and a mapped octant are validated. See [Limitations](#limitations).
- **Validation:** pre-registered on 2026-12-24 before the code. The reductions to 3D transient heat, a dense backward
  Euler, a uniform source and two lumped bodies, the exact equivalence with the 2D solver on an extruded bar, a
  freezing sphere against a front-tracking solution, heat balance, regions, solver behaviour and nine injected
  errors. Several items are **registered, not met**; the heavy tier (meshes of 36,000 to 1,000,000 nodes) meets every
  one of its gates ([Validation](#validation)).

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.phase_change3d import solve_phase_change_heat_3d

mesh = box_mesh(0.05, 0.05, 0.05, 10, 10, 10)                 # metres; one region, "domain"
wall = mesh.boundary["x0"]
initial = np.full(mesh.num_nodes, 295.0)
initial[wall] = 320.0                                          # the wall starts at 320 K
pcm = {"thermal_conductivity": {"solid": 0.24, "liquid": 0.15},          # W/(m K)
       "volumetric_heat_capacity": {"solid": 1.8e6, "liquid": 1.9e6},   # J/(m^3 K)
       "volumetric_latent_heat": 1.9e8,                                  # J/m^3
       "solidus_temperature": 300.0, "liquidus_temperature": 302.0}      # K
result = solve_phase_change_heat_3d(
    mesh, regions={"domain": pcm}, time=np.linspace(0.0, 3600.0, 61), initial_temperature=initial,
    prescribed_temperature={int(i): 320.0 for i in wall},
    convection={"x1": (10.0, 295.0)}, radiation={"z1": (0.9, 295.0)})
melted = result.melted_volume[-1, 0]                           # m^3
```

The values in this example illustrate the units; they are not a validated material record, and the solve result
is not quoted here.

The exact keyword-only API is:

```text
solve_phase_change_heat_3d(
    mesh, *, regions, time, initial_temperature, prescribed_temperature,
    heat_source_density=None, inward_heat_flux=None, convection=None, radiation=None,
    lumped_mass=True, preconditioner="diagonal", stored_steps=None, monitor=None)
```

## Model

In each region Ω_r:

```text
dH_r/dt - div(k_r(T) grad T) = Q_r                                  in Omega_r
-k grad T . n = -q_in                                               on Gamma_q
-k grad T . n = h (T - T_amb)                                       on Gamma_h
-k grad T . n = eps sigma (T^4 - T_amb^4)                           on Gamma_rad
T = T_D(t)                                                          on exterior prescribed nodes
```

- The enthalpy law H_r(T), the liquid fraction, the mushy-range rule for k and the Kirchhoff function u_r = ∫ k_r dT
  are those of the [2D page](phase_change.md#model). T_s = T_l gives an isothermal change. An inert region has
  H = c (T − T_ref) and one phase.
- T is continuous across region interfaces and the normal flux is continuous (no contact resistance).
- q_in, h, T_amb, ε and Q_r are constants. Flux, convection and radiation may share a face, and add.
  σ = `scipy.constants.Stefan_Boltzmann`. Faces not named are insulated.

## Discretization and solve

The unknown is the nodal mixture enthalpy H̄_i = Σ_r w_i^r H_r(T_i) / w_i, with w_i^r = Σ V/4 over the node's
region-r tetrahedra (the lumped P1 weight). The temperature T_i = T̄_i(H̄_i) is the node law of the 2D region solve,
unchanged. Each step solves

```text
R = W (H - H_old)/dt + sum_r C_r(u_r(T)) + Hc T - B + G + Rad(T) - F = 0
```

- W = diag(w_i). C_r is the edge form of region r's k = 1 P1 tetrahedron stiffness: one flux K1^r_ij (u_r(T_j) −
  u_r(T_i)) per edge, added to row i and subtracted from row j.
- Hc and B are the exact convection face mass h A/12 (1 + δ_ij) and its ambient load (`_thermal3d.boundary_system`),
  taken from a common temperature first; G is the outward flux load, −q_in A/3 per face node.
- Rad(T) is the outward radiation of `_radiation3d` on the P1 face interpolant of the nodal T(H̄), Radon's 7-point
  rule (degree 5).
- F = Σ_r Q_r × (the exact integral V/4 per vertex), for constant Q_r.
- Dirichlet nodes hold H̄ = H̄(T_D); a value at an isothermal melting temperature is refused. Reactions are R at the
  fixed rows.

**Newton.** The Newton iteration is the 2D region solve's own code (`galerkin._phase_change_regions.advance`, shared):
the start from H_old with fixed rows set; the tangent W/dt + Σ_r K1^r diag(k_r dT/dH) + Hc diag(dT/dH); the side
rule at kinks (3 passes); the line search (Armijo 1e-4, 20 halvings); five relaxation steps when no descent is found;
the stopping test (normalized free residual ≤ 1e-12, or ≤ 1e-8 at its rounding floor) together with the step's own
heat balance (`balance_accepted`, or 4 eps of the convection summands), with the shift at the rounding floor of
[phase change](phase_change.md) (a body cooled to its ambient); at least one iteration; the cap of 1000
iterations plus 8 per free node. Three additions:

1. the radiation tangent, Rad′(T) diag(dT/dH̄), with Rad′ the consistent face matrix of 4 ε σ T³;
2. a line-search trial with a radiating node at T ≤ 0 K is not admissible (it is halved); the relaxation adds
   (the face matrix of 4 ε σ T_max³) / (smallest capacity), T_max the largest of the iterate, the previous step, the
   ambients and the prescribed values. That bound is not proven to make the relaxation globally convergent. A
   relaxation step that takes a radiating node to T ≤ 0 K raises;
3. the balance's convection-summand level adds the radiation summands Σ ε σ (T⁴ + T_amb⁴) A.

The normalized residual's driving scale adds ε σ |T⁴ − T_amb⁴| A per node for radiation, and its absolute floor the
summands ε σ (T⁴ + T_amb⁴) A, as convection adds its own (the registration did not name this term; it is the analogue
of convection's). A step that does not converge raises `PhaseChange3DConvergenceError` (a ValueError) with
`time_index`, `time`, `history` and `reason`.

**Linear solve of each Newton direction.**

- **At or below 10,000 free nodes** (`_spd_solve.ITERATIVE_ABOVE`), and always with the consistent mass: SuperLU on
  the free block of the tangent, as in 2D.
  The diagonal gives the pivots, in the minimum-degree order for a symmetric pattern: at 4,632 free nodes a direction takes 0.10 s instead
  of 0.18 s with SciPy's default order, which stays for a solution whose backward error is above 1e-13.
- **Above:** the tangent is J = W/dt + (𝒦 + C) D with D = diag(dT/dH̄) ≥ 0, 𝒦 = Σ_r K1^r diag(k_r(T)) and
  C = Hc + Rad′(T). The plateau nodes P (D = 0 exactly) decouple; with y = D δ on the other free nodes N,

  ```text
  A y_N = -R_N,      A = W_N D_N^-1 / dt + (K + C)_NN
  delta_N = D_N^-1 y_N,     delta_P = -dt W_P^-1 (R_P + (K + C)_PN y_N)
  ```

  which is the direct solve's direction in exact arithmetic. When every region has one constant k (no table,
  k_s = k_l), A is symmetric positive definite and is solved by `_spd_solve`'s conjugate gradients with its
  constants unchanged (1e-13, correction limit 1e-10, three corrections, ceil(100 n^(1/3)) iterations,
  `"diagonal"` or `"amg"`). Otherwise A is solved by right-preconditioned GMRES(50) (`scipy.sparse.linalg.gmres`,
  restarted cycle by cycle within the same cap) with the same scaling, preconditioner and correction rule; with
  `"amg"` the V-cycle is built on A's symmetric part. A solve that is not accepted falls back to the direct solve
  while the free block has at most 100,000 nodes; above that its last iterate is used as an inexact direction, which
  the line search and relaxation judge, and is counted in `inexact_directions`.
- **Where dT/dH̄ is tiny but not zero** (a narrow mushy range with a large latent heat: D = 1/(c_m + L/ΔT)), the rows
  of A on those nodes are dominated by W/(dt D), which grows as 1/D. The diagonal preconditioner and the
  power-of-two scaling divide each row by that diagonal, so the large entries do not slow the iteration; the
  direction δ = y/D has the relative accuracy of y. Only D = 0 exactly is eliminated; no threshold is applied. On
  the G4′ case with a 0.01 K range (D about 5e-4 of the solid value) the iterative path agreed with the direct one to
  5.7e-15 with the same Newton counts and 65–380 linear iterations per step (86–833 without the range). The
  stopping test and the balance use the true residual, so a linear solve changes the iterations, not the converged
  step, up to the stopping tolerance.

The reduced matrix is assembled for every Newton direction. The cost measured in T0 is in [Validation](#t0-pre-flight).

## Inputs and results

| Input | Contract |
|---|---|
| mesh | a `Mesh3D` that passes `Mesh3D.check`, with `regions` and `region_names` (every `box_mesh` has one region, `"domain"`); positive volumes |
| regions | `{region name: material}` over `mesh.region_names` exactly; the material keys of [the 2D region solve](phase_change.md#several-material-regions) |
| time | 1D, at least two, nonnegative, strictly increasing seconds |
| initial_temperature | (N,) K, or `{region name: K}` naming every region (each node then starts at the mixture enthalpy of its regions' own values); must agree with the prescribed values at time[0] as in 2D |
| prescribed_temperature | exterior node → K or callback(time) → K; an interior node is refused |
| heat_source_density | `None`, a constant W/m³, or `{region name: W/m³}` naming every region |
| inward_heat_flux | `None` or `{face tag: q_in}`, constant W/m², positive enters |
| convection | `None` or `{face tag: (h, T_amb)}`, constant, h ≥ 0 |
| radiation | `None` or `{face tag: (ε, T_amb)}`, constant, 0 ≤ ε ≤ 1, T_amb > 0 K; no callback; temperatures on radiating nodes must be > 0 K |
| lumped_mass | `True` (default); `False` (consistent P1 mass) only when no region has latent heat or a melting range; direct solves only |
| preconditioner | `"diagonal"` (default) or `"amg"` (PyAMG, `galerkin[amg]`) for the iterative path |
| stored_steps | `None` (every time) or the indices of `time` whose nodal fields and step rates are kept |
| monitor | `None` or callback(info) after every Newton iteration: `time_index`, `time`, `iteration`, `residual`, `linear_iterations`, `inexact_directions`, `elapsed_s` and the read-only iterate `enthalpy`; an exception it raises stops the solve |

Faces are validated as `solve_transient_heat_3d` validates them: a nonempty exterior tag, no face twice within one
condition, not every face fully prescribed. Text raises TypeError; other malformed input raises ValueError.

`PhaseChange3DResult` is frozen, its arrays are read-only copies and `.units` maps each quantity field to its SI
unit (W, J, m³: totals over the body, no "per depth").

- `time` (Nt,); `stored_time_index` (S,) and `stored_step_index` (S′,): the times and the steps (step i ends at
  time[i]) whose nodal fields are kept.
- `temperature`, `liquid_fraction` and `volumetric_enthalpy` (S, N) at the stored times. At a node shared by regions
  the enthalpy is H̄ and the liquid fraction is the latent-heat-weighted mean. Off an isothermal plateau the
  fraction is read from H̄, not from the rounded temperature (as in the 2D region solve).
- The nodal step rates (S′, N), W: `generated_heat_rate`, `reaction_heat_rate` (at fixed nodes, positive injects),
  `residual_heat_rate`, `heat_storage_rate`, `outward_prescribed_heat_rate`, `outward_convective_heat_rate` and
  `outward_radiative_heat_rate`.
- Always kept, per step (Nt−1,): `total_<rate>` for the six rates, `heat_rate_magnitude` (the sum of their absolute
  nodal values), `heat_imbalance` (the imbalance the solve judged), `region_heat_storage_rate` (Nt−1, R) =
  Σ_i w_i^r (H_r,i − H_r,i^old)/dt, `iteration_count`, `linear_iterations`, `inexact_directions` and
  `newton_residuals`.
- Per time (Nt,): `stored_heat` (J); per region (Nt, R): `latent_heat`, `sensible_heat` (J) and `melted_volume` (m³).
- `heat_flux(time_index)` computes the (T, 3) W/m² flux, −grad of each tetrahedron's own region Kirchhoff
  interpolant, at a stored time. It is not stored: per stored time it would be 144 MB at 1e6 nodes.
- `temperature_bounds`, a read-only mapping: `lower` and `upper` (K, the range of the start, prescribed and ambient
  temperatures), `lower_checked` and `upper_checked` (a side is checked only when no source or flux of that sign
  adds or removes heat), `minimum` and `maximum` (K, over every time) with `minimum_at` and `maximum_at`
  ((node, time index)), and `causes`, the known causes of an excursion that apply to the run (`"obtuse"`,
  `"convection"`, `"consistent mass"`). An excursion on a checked side issues `PhaseChange3DBoundWarning`
  ([bound warning](#bound-warning)).

On every step storage = generated + reaction − prescribed − convective − radiative, summed over the nodes.

## Validation

Pre-registered on 2026-12-24 before any engine code, with its reference scripts run and their outputs stored first.
Measured on Linux (Python 3.12, NumPy 2.5.4, SciPy 1.18.1, one thread, Intel Xeon at 2.10 GHz). Tests:
`tests/galerkin/test_phase_change3d.py` (cases in `phase_change3d_cases.py`); the heavy tier is
`studies/phase_change3d_heavy.py`. A gate that is met is asserted at its threshold; a gate registered, not met is
computed, printed and recorded by the tests, not asserted. Notation: rel(X, Y) = max|X − Y| / (max Y − min Y); L2 is
the lumped norm (Σ w e² / Σ w)^(1/2) over the stated temperature difference.

### References

- **A5, A6:** the 0D backward-Euler recursion V (H_n − H_{n−1})/dt = −A q(T(H_n)) of a 1 cm cube, solved per step by
  bisection (`studies/phase_change3d_reference_zero_d.py`, stored in `tests/galerkin/phase_change3d_zero_d.json`).
  "200 steps to full freezing" was fixed there before any engine result: t_end = 1.1 × the continuous lumped time to
  the solidus, 200 equal steps (Δt = 16.7590 s for A5, 15.2272 s for A6).
- **B, C1, R2–R4:** the one- and two-phase Neumann solutions and the contact-melting and layered steady references
  of the [2D page](phase_change.md#validation) (same tests' code).
- **S:** one-phase inward freezing of a sphere (R = 1 m, k = c = 1, L = 20, T_m 273.15 K, surface at 263.15 K,
  Ste = 0.5) by front fixing and Chebyshev collocation, N = 12 to 24, three start depths: t(0.9 R) = 0.0108976229 s,
  t(0.6 R) = 0.1417712466 s, t(0.4 R) = 0.2694391883 s; outward surface rates 1230.34257741, 222.50331980 and
  113.57134742 W. Two separate methods were registered as agreement gates for the reference itself, both met before
  the engine ran:

  | s/R | front tracking | finite differences, 800/1600 points, Richardson | rel. diff (gate 1e-6) | enthalpy method, 4000 cells, 4000 steps | rel. diff (gate 2e-3) |
  |---|---|---|---|---|---|
  | 0.9 | 0.0108976229 s | 0.0108976229 s | 2.4e-9 | 0.0108920392 s | 5.1e-4 |
  | 0.6 | 0.1417712466 s | 0.1417712467 s | 4.3e-10 | 0.1417632987 s | 5.6e-5 |
  | 0.4 | 0.2694391883 s | 0.2694391883 s | 5.5e-12 | 0.2694284093 s | 4.0e-5 |

  The scripts are `studies/phase_change3d_reference_sphere_fd.py` and `..._sphere_enthalpy.py`.

**The extruded bar (C1).** On a `box_mesh(X, b, b, n, m, m)` bar (Kuhn split) every tetrahedron lies in one slab and
projects into one cross-section triangle, so for a P1 function of x only each row of the stiffness over its lumped
weight is the 1D lumped row, on every node of an interior plane. The x-only extension of the 1D solution then solves
the 3D equations. The end planes break this (a node there has one role only), so **both end planes must be
prescribed**; region interfaces break it too, so it holds for one region. No one-layer extrusion of a genuinely 2D
problem is exact.

### Gates

| Gate | Case | Threshold | Measured | Verdict |
|---|---|---|---|---|
| A1 | L = 0, one region (k 2, c 3), `box_mesh(1,1,1,6,6,6)`, 10 unequal steps; x0 300 K, convection x1 (10, 280 K), 50 W/m² on y0, 1e3 W/m³; consistent mass against `solve_transient_heat_3d` | rel(T) ≤ 1e-10; each nodal rate within 1e-10 of Σ\|rates\|; ≤ 2 corrections | 4.0e-15; 2.7e-17; 1 per step | met |
| A2 | A1 lumped, against a dense backward Euler written in the test | rel(T) ≤ 1e-12 | 2.7e-14 | met |
| A3 | A1 with radiation on z1 (0.8, 250 K), start 300 to 400 K, consistent mass, against `solve_transient_heat_3d(radiation=…)` | rel(T) ≤ 1e-8; radiative rate within 1e-8 of Σ\|rates\| | 1.7e-13; 8.4e-16 | met |
| A4 | insulated `box_mesh` 4³, uniform source, solid to liquid in 60 steps; isothermal and 1 K range | H̄ = H̄₀ + Q t_n within 1e-13 relative; spread ≤ 1e-13 of \|H̄\|; one correction per step | per step against \|H̄₀ + Q t_n\|: 1.40e-13 and 1.76e-13; spread 1.55e-13 and 2.05e-13; one correction | **registered, not met** (see Limitations); one correction met |
| A5 | 1 cm cube, k 1000, c 2e6, L 3e8, 268.15–273.15 K, from 278.15 K, convection (10, 253.15 K) on all faces, 200 steps | \|mean f − f_0D\| ≤ 1e-3; \|mean T − T_0D\| ≤ 1e-3 (T₀ − T_amb), every step | 1.4e-5; 8.3e-5 | met |
| A6 | A5 with radiation (0.9, 200 K) | as A5 | 6.2e-6; 1.2e-5 | met |
| B1 | perturbed bar `box_mesh(4, 0.25, 0.25, 256, 16, 16)`, two-phase Neumann case | e_s ≤ 1e-2 at 0.25 s | 7.7e-3 | met |
| B2 | as B1 | L2 / 20 K ≤ 1e-2 | 1.8e-4 | met |
| B3 | as B1 | wall heat within 1e-2 | 1.5e-3 | met |
| B4 | reported | max error; e_s, L2 at 64, 128; orders; plane spread | n_x = 64: e_s 4.5e-2, L2 2.2e-3, max 1.5e-2, wall heat 1.8e-3, plane spread 3.9e-2 of 20 K; n_x = 128: e_s 5.1e-3, L2 9.4e-4, max 1.8e-2, wall heat 2.1e-3, plane spread 3.8e-2; n_x = 256: max 4.2e-3, plane spread 1.1e-2; orders 64–128 / 128–256: e_s 3.14 / −0.59 (not monotone, the staircase of fixed-grid enthalpy schemes), L2 1.23 / 2.41, max −0.26 / 2.11 | – |
| C1 | 2D strip against the Kuhn bars n × 1 × 1 and n × 2 × 2, both ends prescribed, cases (i) two-phase, (ii) one-phase St = 1, (iii) 0.4 K range and a liquid k(T) table; n = 50, 200 | rel(T), rel(H̄), max\|Δf\|, in-plane spread ≤ 1e-9; rel(T) against the one-material solve ≤ 1e-9; equal iteration counts on ≥ 95 % of the counted steps (fewer than 80 % counted: not decidable) | every bar: rel(T) ≤ 1.7e-14, rel(H̄) ≤ 1.9e-14, max\|Δf\| ≤ 1.4e-13, spread ≤ 5.7e-15, one-material ≤ 1.7e-14; iterations equal on 100 % of the counted steps; counted: n = 50 (i) 85 % and 51 %, (ii) 54 % and 45 %, (iii) 82 % and 73 %; n = 200: 2 % to 5 % | magnitudes met; iteration criterion met on (i) and (iii) n × 1 × 1 at n = 50, **not decidable** on the other bars |
| C2a | 0.1 m water-like square, 2D against a one-layer slab, n = 64 | L2 ≤ 1e-2 of 25 K | 6.5e-6; reported: 2.2e-4 (n = 16), 3.4e-5 (n = 32) | met |
| C2b | as C2a | L2(64) ≤ 0.5 L2(16) | L2(64)/L2(16) = 0.030 | met |
| C2c | as C2a | frozen area per depth within 3e-2 | 2.6e-6; reported: 2.4e-5 (16), 5.6e-6 (32) | met |
| C2d | reported | 2D self-change 32–64; z-spread; four layers | 2D self-change 32–64: 4.0e-2 of 25 K; z-spread 0.070 K (16), 0.018 K (32), 0.0047 K (64); four layers at 64: L2 8.0e-6, frozen 3.8e-6, z-spread 0.0092 K | – |
| S1 | mapped octant, n = 32 / 64 | e_V ≤ 2e-2 / 1e-2 at t₁, t₂ | n = 32: 3.6e-3, 1.9e-3; n = 64: 1.0e-3, 6.6e-4 (t₁, t₂) | met |
| S2 | as S1 | L2 / ΔT ≤ 1e-2 / 5e-3 | 32: 3.6e-3, 2.8e-3; 64: 1.8e-3, 2.8e-3 | met |
| S3 | as S1 | max / ΔT ≤ 5e-2 / 3e-2 | 32: 1.5e-2, 1.9e-2; 64: 6.5e-3, 1.9e-2 | met |
| S4 | as S1 | surface rate within 5e-2 / 3e-2 | 32: 4.0e-3, 2.1e-3; 64: 5.1e-3, 3.7e-3 | met |
| S5 | reported, n = 8, 16 | – | n = 8: e_V 2.1e-2 / 7.7e-3, L2 3.9e-2 / 2.3e-2, max 8.2e-2 / 4.9e-2, rate 7.6e-2 / 9.1e-2 (t₁ / t₂); n = 16: e_V 2.3e-3 / 2.5e-4, L2 2.9e-2 / 1.1e-2, max 8.2e-2 / 4.6e-2, rate 3.7e-2 / 2.7e-2; front radii f = 1/2 along x, y, z and the diagonal, spread over R: n = 32 7.7e-4 (t₁), 9.3e-4 (t₂); n = 64 6.3e-5, 1.9e-4 | – |
| E1 | every run of A, B at 64, C1, S at 8 and 16, R, from the stored rates | each step ≤ 1e-12 of Σ\|rates\|; cumulative ≤ 1e-10 | at most 1.8e-13 per step and 1.7e-14 cumulative, except A6: one step 3.35e-11 (others ≤ 6.1e-13), cumulative 2.0e-13; the heavy runs (B, S, H): at most 4.4e-15 per step | met except A6: **registered, not met** |
| E1′ | runs above 10,000 free nodes (B at 128) | each step within the engine's rule; recomputed = engine's imbalance to 1e-14 | within the rule; equal to 1e-14 (asserted on every run) | met |
| E2 | `box_mesh(0.1, 0.01, 0.01, 50, 1, 1)`, k 200, c 2e6/4e6, L 3e8, 2 K range, one step under a constant flux | ≤ 1e-12 of the step's rate | 4.0e-15 | met |
| E3 | `box_mesh` 4³ at 300 K, convection (10, 300 K) and radiation (0.9, 300 K) on all faces, 20 steps | every step accepted; max\|T − 300\| ≤ 1e-12 × 300 K | all accepted; 0 | met |
| R1 | two identical regions against one: A1, C1 (i) n = 50, S n = 8 | ≤ 1e-12 relative | 3.3e-15, 0, 5.8e-15 | met |
| R2 | contact melting, `box_mesh(12, 0.015, 0.015, 800, 1, 1)`, 800 steps | e_s ≤ 1e-2; T_c within 1e-2; L2 ≤ 5e-3, max ≤ 2e-2 | 2.6e-3; 1.2e-3; 3.3e-4, 1.4e-3 (interface spread 0.041 K) | met |
| R3 | R2 at 100 cells per half, 200 steps: the two regions' rates sum to zero | ≤ 1e-12 of the largest region rate | 5.6e-14 | met |
| R4 | two tabled inert layers, steady by one step of 1e8 s, n = 50, 100, 200 | nodal max ≤ 1e-4 of the wall difference at 200 | 2.9e-10 at every n | met |
| R5 | start by region, `box_mesh` 6³, PCM at T_m + 1 K, wall at T_m − 5 K | stored heat within 4 eps; H̄ and f at shared nodes within 1e-14 | 1.6e-16; 4.8e-16, 3.5e-16 | met |
| R6 | reported | R2 at 100 and 200; interface in-plane spread | 100: e_s 2.1e-2, T_c 5.4e-3, L2 1.6e-3, max 1.4e-2, spread 0.10 K; 200: 4.0e-4, 2.4e-3, 6.1e-4, 4.4e-3, 0.069 K | – |
| G1 | S n = 8, 2 K range, radiation (0.9, 200 K) in place of the Dirichlet data, steps 5–15 | order of the last three residuals ≥ 1.5 on steps with an unchanged active set; ≥ 5 such steps | 10 qualifying steps; orders 0.67 to 1.23 | **registered, not met**; post hoc see Limitations |
| G2 | refusals | each raises by name | strings (TypeError), an isothermal Dirichlet value, mismatched initial data, outside a k(T) table, unknown regions, an interior prescribed node, a non-exterior or duplicate face (`Mesh3D.check`), ε outside [0, 1], T_amb ≤ 0, `lumped_mass=False` with latent heat, a callback ambient, an unknown preconditioner | met |
| G3 | S n = 8 with the cap lowered to 2 | `PhaseChange3DConvergenceError` with time_index and history | raised at the first step, history of 3 residuals | met |
| G4 | S n = 32, first 8 steps, iterative against direct | rel(T) ≤ 1e-9; Newton iterations within 10 % + 1; no inexact directions | 5.7e-15; identical counts (34 in all); none (iterative 11 s, direct 314 s) | met |
| G4′ | the mapped box 10³ (1,000 free nodes) with `ITERATIVE_ABOVE` lowered to 500: symmetric, nonsymmetric (GMRES), and a 0.01 K range | as G4 | rel(T) 5.7e-15 in all three; identical Newton counts; no inexact directions | met |
| H1 | H case, 1e6 nodes | peak RSS ≤ 8 GB | 3.0 GB (T0 projected 2.9 GB) | met |
| H2 | as H1 | mean wall time per step ≤ 30 min | 225 s (5.7 Newton iterations per step, 40 s each) | met |
| H3 | H at 68,921 to 1e6 nodes | log–log slope of peak RSS ≤ 1.15 | 0.84 (315 MB, 947 MB, 3.0 GB at 68,921, 262,144, 1e6 nodes) | met |
| H4 | reported | linear and Newton iterations, inexact directions, AMG | [heavy tier](#heavy-tier) below; AMG at 1e6 nodes: the same 57 Newton iterations, 1,511 linear iterations (18,791 diagonal), no inexact direction, 90 s per step (225 s), peak RSS 7.0 GB (3.0 GB) | – |

**Causes.** A4: the worst step is n = 20, where H̄₀ + Q t_n = −0.33 is near zero, and its error is the rounding of
20 Newton solves. C1: the rounding floor of the stopping test becomes active once the front slows, so few steps
count. E1 on A6: the step stopped at 2.0e-13 of driving terms that are mostly conduction fluxes. G1: the last of the
last three residuals of each step is its rounding floor. Details and the post hoc readings are in
[Limitations](#limitations).

### Injections

Each injected error must be caught by the gate named.

| Injection | Caught by | Measured under the injection | Verdict |
|---|---|---|---|
| (a) lumped weight V/3 in place of V/4 | A2 and A4 | A2 9.2e-2; A4 11 | caught |
| (b) convection face mass lumped | A1 and A2 | A1 2.8e-3; A2 2.7e-3 | caught |
| (c) radiation at the vertex temperatures (T_i⁴ A/3) | A3 | 1.2e-2 | caught |
| (d) radiation tangent left out of J | G1 | G1's registered orders 0.99–1.00 on 11 qualifying steps; but G1 in that form is not met without the injection either (above), so it does not tell them apart; Newton iterations 51 → 399 | **registered, not met** as a discriminating check; post hoc see Limitations |
| (e) plateau elimination without (K + C)_PN y_N | G4′ (iterations) | symmetric 3,1,4,… → 4,2,6,…; nonsymmetric up to 22 against 4: outside 10 % + 1 | caught |
| (f) K1 u in place of the edge form | E2 on 400 cells | 5.3e-11 to 1.6e-10 > 1e-12 (edge form: 1.2e-13 or less) | caught; with E2's own 50 cells, 8.9e-13 to 1.9e-12 by the linear solve and the BLAS kernel, not always |
| (g) start by region from one nodal temperature | R5 | stored heat 9.1e-2 off | caught |
| (h) an interior node accepted as prescribed | G2 | accepted | caught |
| (i) the summand rule without the radiation summands | E3 | every step still accepted | **registered, not met**; post hoc see Limitations |

**Causes.** (d): G1's registered order is below 1.5 with and without the injection, so it does not separate them.
(i): the convection summands of E3 cover the rounding without the radiation ones.

### Bound warning

After a solve the engine compares every nodal temperature, stored or not, with the range of the start, prescribed
and ambient temperatures (prescribed values as the solve sampled them, at the requested times). A side is checked only
when no source or inward flux of that sign adds or removes heat. An excursion beyond 1e-9 of the run's temperature
scale issues a `PhaseChange3DBoundWarning`, one per side exceeded; its text names the possible causes in this run (which apply, not which
one acted): obtuse dihedral angles (a positive off-diagonal stiffness entry), convection with h Δx/k > 1 (the
consistent face mass; k of the region behind the face, its smallest value) and `lumped_mass=False`. Radiation has a
face term of the same kind (an effective h of 4 ε σ T³, about 6 W/(m² K) at 300 K and 230 at 1000 K) and is not
named as a cause. The result is unchanged; `temperature_bounds` holds the bounds, the checked sides, the extremes
and the causes. The checks were registered before the code (a 40 × 8 × 8 mm water-like bar in 2 mm cells, melting
at 273.15 K, unless stated).

| Check | Case | Expected | Measured | Verdict |
|---|---|---|---|---|
| W1 | interior nodes moved by up to 0.3 of a cell, one-phase melting from a wall 20 K above melting, solid 1 mK below, Δt = 5 s | warning, lower side, obtuse named | 1.31 K below; obtuse | met |
| W2 | the same bar on the plain `box_mesh` | no warning, no cause | 0 K beyond either bound | met |
| W3 | insulated uniform body with a positive source, heated above every given temperature | upper side not checked, no warning | not checked, no warning | met |
| W4 | the other 3D cases of the default and slow tiers (A, C, E, G, R, S at 8 and 16) | no warning | none, except S at n = 16: 1.5e-3 K above 273.1501 K, obtuse (7,269 positive entries) | **registered, not met** for S at 16; met elsewhere |
| W5 | W1 with an inward flux of −100 W/m² on x1 | lower side not checked, no warning | not checked, no warning | met |
| W6 | plain `box_mesh`, x0 at 293.15 K, convection h = 5000 W/(m² K) at 393.15 K on y1 (h Δx/k = 25.7) | warning, upper side, convection named | 22.7 K above the ambient; convection on 'y1' | met |
| W7 | plain `box_mesh`, no latent heat, `lumped_mass=False`, a 20 K step at x0, steps of 0.5 s | warning, lower side, consistent mass named | 0.78 K below the start | met |

**Causes.** W4 on S at 16: the mapped octant is not a Kuhn mesh; it has positive off-diagonal stiffness entries, and
the warning reports the excursion as registered.

### T0 pre-flight

Two steps of the H case (a paraffin-like PCM below z = 0.05 m and a steel-like inert solid above, x0 at 330 K,
convection on z1, radiation on y1, a flux on x1, a source in the solid, Fo_h = 10 in the solid; k_s ≠ k_l, so the
GMRES path), one thread, one process per size. Run 2026-12-24, about two minutes in all.

| Nodes | Peak RSS | Newton iterations per step | Linear iterations per step | Wall per step | Per Newton iteration | Per linear iteration | Per residual (approx.) |
|---|---|---|---|---|---|---|---|
| 68,921 | 302 MB | 7, 6 | 2,189, 1,943 | 7.5 s | 1.15 s | 2.5 ms | 0.15 s |
| 262,144 | 928 MB | 6, 6 | 1,909, 1,965 | 49.6 s | 8.27 s | 20.4 ms | 0.75 s |

"Per residual" is the wall time outside the Newton directions over the residual evaluations, so it includes the
side-rule passes' bookkeeping. Projection by the log–log slope between the two sizes:

- 1e6 nodes: peak RSS 2.9 GB (slope 0.84), 60 s per Newton iteration (slope 1.48), so about 6 min per step at T0's
  6 to 7 iterations; the registered size is kept (the 12 GB rule is not triggered).
- S at n = 64 (274,625 nodes, 128 steps): 8.9 s per Newton iteration, 1.6 h at 5 and 9.5 h at 30 iterations per step
  (2.0 h at T0's mean); under 24 h, so the registered time span is kept.

The per-iteration cost grows faster than the nodes (slope 1.5 to 1.6): the GMRES(50) orthogonalization and the
reduced matrix assembled for each direction.

### Heavy tier

Run 2026-12-24 with `studies/phase_change3d_heavy.py` at the engine code of this page's first 3D release, one thread,
one case per process, on an Intel Xeon at 2.10 GHz; the measured values are in the gate table above. Newton iterations
and cost:

| Case | Nodes | Steps | Newton iterations per step (mean, max) | Linear iterations | Inexact directions | Wall | Peak RSS |
|---|---|---|---|---|---|---|---|
| B, n_x = 256 | 74,273 | 512 | 4.5, 11 | 394,489 | 0 | 34 min | 388 MB |
| S, n = 32 | 35,937 | 64 | 3.0, 22 | 45,097 | 0 | 2 min | 269 MB |
| S, n = 64 | 274,625 | 128 | 4.8, 40 | 228,546 | 0 | 61 min | 1.1 GB |
| G4 (S 32, 8 steps) | 35,937 | 8 | 4.3, 11 (both paths) | 7,610 | 0 | 11 s iterative, 314 s direct | 859 MB |
| R2, 400 cells per half | 3,204 | 800 | – | – | – | – | 709 MB |
| H | 68,921 | 10 | 7.9, 11 | 25,572 | 0 | 92 s | 315 MB |
| H | 262,144 | 10 | 5.4, 7 | 17,583 | 0 | 7.6 min | 947 MB |
| H | 1,000,000 | 10 | 5.7, 7 | 18,791 | 0 | 38 min | 3.0 GB |
| H, `preconditioner="amg"` | 1,000,000 | 10 | 5.7, 7 | 1,511 | 0 | 15 min | 7.0 GB |

At 1e6 nodes a Newton iteration took 40 s (T0 projected 60 s), a linear iteration 0.107 s and a residual 1.6 s. The
registration's estimate of 5 to 30 Newton iterations per step holds: the means are 3.0 to 7.9, the largest single
step 40 (S at 64). S3 at t₂ is the same at n = 32 and 64 to all printed digits (1.9081e-2), where both meshes hold
the same value at the same radius; post hoc, not examined further.

## Limitations

- **Registered, not met: A4** in its registered form. Read per step against |H̄₀ + Q t_n|, the uniform field is off by
  1.40e-13 (isothermal) and 1.76e-13 (1 K range), spread 1.55e-13 and 2.05e-13, against 1e-13. The worst step is
  n = 20, where H̄₀ + Q t_n = −0.33 is near zero; the absolute error is the rounding of 20 steps of the Newton solve
  (the LU solve with K1's rows summing to zero only to rounding). Post hoc, relative to the run's largest |H̄|: at most
  5.0e-15 and 8.1e-15.
- **Registered, not met: E1 on A6.** One step of the radiating lumped body keeps its heat to 3.35e-11 of its rates,
  not 1e-12 (the other 199 steps at most 6.1e-13; cumulative 2.0e-13). The step stopped at a normalized residual of
  2.0e-13 of its driving terms, which in a 1 cm body with k = 1000 W/(m K) are conduction fluxes far larger than the
  boundary rate; the engine's own balance rule (1e-10) accepts it.
- **Not decidable: C1's iteration criterion** on the n × 2 × 2 bars, on case (ii) and on every bar at n = 200: fewer
  than 80 % of the steps count, because the rounding floor of the stopping test (which holds |K||u| with in-plane
  entries) becomes active once the front slows. Where it was decidable it was met, and the magnitudes are met on
  every bar.
- **Registered, not met: the same number of Newton iterations** after the change of the direct solves' order (2026-12-24). In
  123 compared solves temperatures change by at most 1.4e-13 of the largest (registered: 1e-9, met), but four solves take
  one or two iterations more or fewer in a step, as they do when the last digit of the mesh changes.
- **Registered, not met: G1** in its registered form. The last of the last three residuals of every step is its
  rounding floor (about 1e-14), so the registered order is 0.67 to 1.23. Post hoc, the order of the last three
  residuals above 1e-13 is at least 1.85 where three exist (steps 6, 7, 10–15).
- **Registered, not met: injection (d)** as a check of G1: G1 fails with and without it. Post hoc, the order above
  1e-13 falls to 0.99 and the Newton iterations of G1's run grow from 51 to 399.
- **Registered, not met: injection (i).** E3 still accepts every step without the radiation summands, because its
  convection summands h A |T| are larger than the radiation summands and cover the rounding. Post hoc, the same body
  with radiation only is refused at its first step under the injection (without it all 20 steps are accepted),
  so the summands are needed there.
- Radiation in the relaxation: the bound 4 ε σ T_max³ / (smallest capacity) is not proven to make the relaxation
  globally convergent.
- The iterative path assembles its reduced matrix for every Newton direction, and a direction not accepted by the
  iteration is solved directly up to 100,000 free nodes; above that an inexact direction is used.
- Constant flux, convection, radiation ambient and sources; no callback ambient. No flow in the melt, density
  change, supercooling, nucleation or contact resistance; T is continuous at region interfaces, and on a Kuhn bar
  the interface shares differ between the nodes of one plane (an in-plane spread of 0.07 to 0.10 K at the contact
  plane of R2 at 100 and 200 cells).
- The consistent mass is offered only without latent heat (for comparison with transient heat).
- Meshes from the CAD meshing routes are accepted, but only `box_mesh` and the mapped octant are validated.
  On other meshes the P1 stiffness can have positive off-diagonal entries (dihedral angles above 90°), and the
  scheme is then not monotone: in an independent review a one-phase melting bar on meshloom meshes (238 to 1,935
  nodes) fell 0.2 to 0.6 K below its coldest given temperature, with the front within 0.4 %; on flat cells
  (aspect 10, inner nodes moved by 0.3 of a cell) 3.0 K below, the front 4.1 % off and up to 264 iterations per
  step. Such an excursion is reported by `PhaseChange3DBoundWarning` ([bound warning](#bound-warning)); the mapped
  octant itself has positive entries and S at n = 16 rises 1.5e-3 K above its bound.
- **Strong convection breaks the bounds on any mesh.** The convection face mass is consistent, h A/12 (1 + δ_ij),
  with positive off-diagonal entries: where h Δx/k is well above 1 the surface overshoots. In an independent review
  a bar on a plain `box_mesh` (h = 5000 W/(m² K), h Δx/k = 50) rose 36 K above the hottest given temperature on a
  100 K range; W6 measures 22.7 K at h Δx/k = 25.7. The warning names it; refine at the face. Above about
  h Δx/k = 1 near an edge where the surface temperature jumps, the heat through the face can also be wrong by a
  multiple (in 2D at h Δx/k = 5 the overshoot is gone and the heat is still 40 % too high). The consistent mass (`lumped_mass=False`) also undershoots after a step
  change (W7: 0.78 K).
- **The first half cell's heat is in the start.** A node at a prescribed temperature at t = 0 starts at that
  temperature's enthalpy, so the half cell next to a hot wall is already molten in `stored_heat[0]`, and the heat
  taken up, `stored_heat[-1] - stored_heat[0]` (and the injected heat), converges in first order only. In the same
  review a melting bar took up 20.2, 10.9, 2.8 and 1.4 % too little heat at 5, 10, 40 and 80 cells across it, while
  its front was within 1.6 % at 5 cells and 0.1 % from 10 cells on. For the heat a store takes up, count the
  initial enthalpy of the prescribed nodes' cells, or refine at the wall.
- Not carried over from `transient_heat3d`: thermal contact conductance, `interval_iteration`, callable or
  per-tetrahedron sources, `ThermalConductivityModel`. No P2 tetrahedra, adaptive steps, JAX or PyTorch inputs.
- The Newton iteration is the 2D engine's, with its [known failure modes](phase_change.md#the-conduction-sum-and-the-newton-failures):
  near an isothermal front a step can need many iterations, up to the cap of 1000 plus 8 per free node.
