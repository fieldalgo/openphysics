# 2D RANS with the Spalart–Allmaras model

**English** | [한국어](../../locales/ko/pages/packages/galerkin/rans.md)

[Documentation home](../../README.md)

`galerkin.rans.solve_rans_spalart_allmaras_2d` solves the steady, incompressible Reynolds-averaged Navier–Stokes
equations in 2D, per metre of depth. The eddy viscosity comes from the Spalart–Allmaras one-equation model. These
are the first stages of turbulence modelling in galerkin: one model, planar, steady, fully turbulent, with no
document type.

> **Experimental.** The turbulent flat plate converges to a physical solution on all three validation meshes, but
> its skin friction is not yet grid-converged within the registered 2 %, and the registered comparisons with the
> Coles–Fernholz law and the momentum integral fail. No separated flow has been validated (see
> [Validation](#validation) and [Limits](#limits)). Use the module for verification and method development only,
> not for turbulent engineering results. Every call issues a `RansExperimentalWarning` that says so: on the flat
> plate the skin friction is 13 to 17 % above the Coles–Fernholz correlation at the registered Re_θ, and 2.6 to
> 6.6 % above it with θ integrated only to the edge of the layer (post hoc; T1 below).

```python
from galerkin.rans import solve_rans_spalart_allmaras_2d, wall_distance
```

## Equations

For the velocity u, the pressure p and the Spalart–Allmaras working variable ν̃, with ν = μ/ρ:

- momentum: ρ (u·∇)u − ∇·(2 (μ + μ_t) ε(u)) + ∇p = f;
- continuity: ∇·u = 0;
- model: u·∇ν̃ = P − D + (1/σ) [∇·((ν + ν̃ f_n) ∇ν̃) + c_b2 |∇ν̃|²] + s.

μ_t = ρ ν̃ f_v1 for ν̃ ≥ 0 and 0 otherwise. The model is the standard one of Spalart and Allmaras (*La Recherche
Aérospatiale* 1, 1994), without the trip and f_t2 terms ("noft2"). It is combined with the negative-ν̃ branch and the
S̃ limiting of Allmaras, Johnson and Spalart (ICCFD7-1902, 2012) ("SA-neg").

- ν̃ ≥ 0:
  - χ = ν̃/ν, f_v1 = χ³/(χ³ + c_v1³), f_v2 = 1 − χ/(1 + χ f_v1), S = |ω|, S̄ = ν̃ f_v2/(κ² d²);
  - S̃ = S + S̄ when S̄ ≥ −c_v2 S, otherwise S + S (c_v2² S + c_v3 S̄)/((c_v3 − 2 c_v2) S − S̄);
  - P = c_b1 S̃ ν̃, D = c_w1 f_w (ν̃/d)²;
  - r = min(ν̃/(S̃ κ² d²), 10), g = r + c_w2 (r⁶ − r), f_w = g [(1 + c_w3⁶)/(g⁶ + c_w3⁶)]^(1/6);
  - f_n = 1.
- ν̃ < 0: P = c_b1 (1 − c_t3) S ν̃, D = −c_w1 (ν̃/d)², f_n = (c_n1 + χ³)/(c_n1 − χ³).
- Constants (`galerkin.rans.CONSTANTS`):
  - c_b1 = 0.1355, σ = 2/3, c_b2 = 0.622, κ = 0.41;
  - c_w1 = c_b1/κ² + (1 + c_b2)/σ, c_w2 = 0.3, c_w3 = 2, c_v1 = 7.1;
  - c_v2 = 0.7, c_v3 = 0.9, c_t3 = 1.2, c_n1 = 16.

d is the wall distance: the exact Euclidean distance to the union of the wall edges, which are straight segments.
`wall_distance(mesh, wall_tags, points)` evaluates it.

## Discretization and solution

- **Elements:** Taylor–Hood on straight-sided triangles: P2 velocity, P1 pressure, and P2 ν̃. Element integrals use
  the 12-point degree-6 rule.
- **Stabilization:** SUPG on the momentum and ν̃ equations. The strong residuals include the P2 second derivatives,
  so the method is consistent. The parameters use the element metric G = p² Σ_a ∇λ_a ⊗ ∇λ_a (λ_a the barycentric
  coordinates, p = 2):
  - momentum: τ_m = [2 u·G u + 2 ν_eff² G:G]^(−1/2);
  - ν̃ equation: τ_s = [2 u·G u + 2 ν_s² G:G + s²]^(−1/2), with s = |∂(D − P)/∂ν̃| the reaction rate of the source.

  On an equilateral triangle of side h this is [(2|u|/(h/2))² + (4ν/(h/2)²)²]^(−1/2); on a thin wall cell the
  advective part takes the length along u and the viscous part the wall-normal length.
- **Gradient-jump penalty:** γ ∫_e c ν_eff h_⊥ [∂_n φ][∂_n ψ] over every interior edge e, for φ = u, v and ν̃, with
  γ = 1, [∂_n φ] the jump of the normal derivative, h_⊥ the mean height of the two triangles across e,
  ν_eff = ν + ν̃ f_v1 on the edge, and c = ρ for u and v (the momentum equation's units) and 1 for ν̃. It damps the oscillation of the P2 fields between vertices and edge midpoints
  along thin wall cells, and it vanishes for any field with a continuous gradient.
- **Nonlinear solution:** Newton's method on the coupled system with pseudo-transient continuation.
  - The element Jacobians are the exact derivatives of the element residuals, by complex-step differentiation.
  - A local pseudo time step adds the mass of the velocity and ν̃ equations. It is the CFL number over the sum of the
    element's rates: |u|/h, ν_eff/h_min², the velocity gradient and the production.
  - The CFL number follows switched evolution relaxation on a residual norm: the 2-norm of the momentum residual over
    the largest momentum term at the first step, so that it does not depend on the units. A step that raises the
    norm more than tenfold is undone with a smaller CFL number. The momentum block alone was chosen after
    measurement (post hoc; see [Unit invariance](#unit-invariance-2026-12-22)).
  - The stall rule (registered 2027-01-01): when the norm has risen on three accepted steps in a row with the
    normalized residual at or below 1e-2, the relaxation has been lowering the CFL number while the iterate still
    moves; the CFL number is then raised to the largest CFL number of an accepted step, at least 1e3, and kept at
    least there until a step is undone, at most three times in one solve. On the flat plate at ν = 5e-8 on its finest
    mesh the solve took 188 steps and now takes 18; with the first cell height 0.275 times as large it failed in 400
    steps and now converges in 24 (and in 60 and 23 steps at ν = 4e-8 and 6e-8; the case twice as thick still fails,
    on its coarser mesh, where the rule does not act). Both are the same flow, within 3.4e-7 of each field's largest
    value, as a solve with the CFL number held at 1e4, and within 4.3e-8 of the solve without the rule continued
    below 1e-11. The rule changes how the solve gets there, not the answer, and the answer there is not usable for
    the wall friction: on these finest meshes the skin friction alternates from one wall edge to the next (see
    [Results](#results)) with or without the rule. The margin was small: on the 0.275 mesh the step after the third
    act raised the norm to 1.19 against the 1.20 (ten times the previous norm) that would have undone it; two solves
    from starts changed by 1e-10 took the same steps, and at ν = 4e-8 that step was undone and the solve converged
    on the relaxation alone. The threshold is not tuned to these cases. The rule also acts on the registered plate's
    finest mesh at ν = 2e-7: 14 steps instead of 20, within 1e-8 of the converged state (the 20-step answer was
    2.1e-7 from it). Where the three rises do not occur with the residual that low, the steps are bit-identical to
    those before the rule (every other solve of the RANS and turbulent heat tests). galerkin.rans_sst does not use
    it.
  - Each linear solve scales the blocks of equations and of unknowns by powers of two taken from the largest entries
    of the blocks that always carry the coupling (velocity, pressure gradient, divergence, ν̃), then each row by the
    power of two nearest its largest entry. The step is the same in exact arithmetic; the scaling takes the units out
    of the pivoting, so a change of units by powers of two gives bit-identical results.
  - Without `initial_velocity`, the start is the Stokes flow with the boundary velocities.
- **Stopping:** when the normalized residual of each block, the momentum, the continuity and the ν̃ equations, is at
  most 1e-8. Each block is measured against its own largest term: the momentum rows against their terms' magnitudes,
  the continuity rows against ∫ q |u| (tr G)^½ (a speed over the cell length, in the rows' units; the rows' own
  terms vanish in a developed flow), the ν̃ rows against theirs. Otherwise `RansConvergenceError` is raised and no
  result is returned; its `history` holds the residual of every step, and its text says whether the stall rule
  acted, gives each block's last residual with the place of its largest entry, and what to change (start from the
  solution on a coarser mesh, raise `max_steps`, or refine where the entry lies). Until 2026-12-23 the momentum and continuity rows shared one scale,
  although their units differ: on the laminar air plate in mm-tonne-s the iteration stopped after 3 steps with
  c_f 34 times too large and no warning.

## Inputs

| Argument | Meaning |
|---|---|
| `mesh` | a `galerkin.mesh.Mesh` in metres |
| `mass_density`, `dynamic_viscosity` | constants > 0 |
| `wall_tags` | `boundary_edges` tags: no-slip, ν̃ = 0, and the source of the wall distance |
| `prescribed_velocity` | `{tag: value}`: a 2-vector, a callable `(x, y) -> (..., 2)`, or a pair whose `None` component is free (a symmetry line) |
| `prescribed_spalart_allmaras_working_variable` | `{tag: value or callable}`, ≥ 0 (for example 3ν at an inflow) |
| `body_force_density`, `spalart_allmaras_source` | verification sources |
| `wall_distance` | a callable replacing the computed distance (verification) |
| `initial_velocity`, `initial_spalart_allmaras_working_variable` | the starting state (constant or callable) |
| `characteristic_velocity` | U_ref for the skin-friction coefficient |
| `max_steps` | at most this many pseudo-time steps (default 400) |

Other boundaries are natural: the do-nothing traction and zero ν̃ flux.

The pressure is fixed by a natural boundary or by an edge whose free velocity component has a part along the edge
normal (an outlet held only tangentially, `(None, 0.0)` on x = const). Only without either does the solve add a
mean-zero pressure gauge. A free component counts as tangential when its normal part |n_c| is at most 1e-3 and as
normal from 0.25; an edge between the two is refused (measured: a symmetry line turned by up to 1e-3 keeps the
expected wall shear to 2e-3 with the gauge, and an outlet with |n_x| = 0.07 or less does not converge without it).
With the gauge, the held velocities must carry zero net flux, as in `galerkin.navier_stokes`; otherwise the solve is
refused, since the gauge's multiplier would take up the defect and remove the mass. Until 2026-12-23 the gauge was added whenever no edge was fully natural; with an outlet held
only tangentially its multiplier removed mass (a laminar channel carried 1.0 in and −0.15 out, with wall shear 0.106
for Poiseuille's 0.3).

**Starting on a fine mesh.** Solve a coarser mesh first and start each finer mesh from its solution. On MS1 this
converges in 6 steps on n = 16 and 7 steps on n = 32, where the start from ν̃ = 0 needs about 2100 steps on n = 16;
the flat-plate validation is solved the same way (M1 → M2 → M3). `conditions` holds the other arguments:

```python
import numpy as np

def start_from(previous):
    """Starting fields interpolated from the solution on the previous, coarser mesh."""
    def field(name, shape):
        return lambda x, y: previous.evaluate(np.column_stack([x.ravel(), y.ravel()]))[name].reshape(x.shape + shape)
    return {"initial_velocity": field("velocity", (2,)),
            "initial_spalart_allmaras_working_variable": field("spalart_allmaras_working_variable", ())}

result = solve_rans_spalart_allmaras_2d(meshes[0], **conditions)
for mesh in meshes[1:]:
    result = solve_rans_spalart_allmaras_2d(mesh, **conditions, **start_from(result))
```

## Results

`RansSpalartAllmarasResult`:

- at the P2 degrees of freedom: `velocity`, `spalart_allmaras_working_variable`, `eddy_viscosity` (Pa s) and
  `wall_distance`;
- `pressure` at the nodes;
- per wall tag at the edge midpoints (`wall_points`): `wall_shear_stress` (the shear the fluid exerts on the wall,
  along the edge as listed), `skin_friction_coefficient` and `wall_y_plus` (the y⁺ of the first wall vertex: the
  wall distance of the edge triangle's third vertex times u_τ = (|τ_w|/ρ)^½, over ν);
- `residual_history` and `iteration_count`;
- `negative_working_variable_count`, the number of P2 degrees of freedom where ν̃ < 0 (the model's negative branch,
  where μ_t = 0), and `working_variable_min_over_nu`, the smallest ν̃/ν. They are reported, not warned about: a
  negative ν̃ is allowed by the model (added 2027-01-02; on the flat plate at ν = 2e-9, 138, 161 and 1,252 of them on
  M1–M3, down to −6079ν, spread along the plate up to y = 0.12). The number also counts values negative by
  rounding alone (−1e-12ν and smaller), so read it with the smallest ν̃/ν.

`evaluate(points)` interpolates velocity, pressure and ν̃ at points.

Warnings besides `RansExperimentalWarning`:
- `RansInflowWarning`: the velocity enters through a tag that `prescribed_spalart_allmaras_working_variable` does not
  name. ν̃ keeps its natural (zero-flux) condition there, no turbulence enters and the flow can stay laminar: on the
  flat plate M1 without ν̃ at the inflow c_f(0.97) is the laminar 3.1e-4, 9 times below the 2.68e-3 with ν̃ = 3ν. A
  value of 0 counts as given.
- `RansResolutionWarning`: the largest `wall_y_plus` exceeds `WALL_Y_PLUS_LIMIT` = 5. The wall is resolved, not
  modelled. On the flat plate M3 with its first spacing stretched 2.7 to 10.8 times (largest first-vertex y⁺
  3.0 to 11.3), c_f(0.97) is within 1.4 % of the marching solution, and 6.5 % high at y⁺ 20.9 (post hoc); 5 leaves a
  factor of two. At ν = 2e-9 on the same plate meshes (largest first-vertex y⁺ 71, 48 and 36 on M1–M3) c_f(0.97)
  was 2.12e-4, 5.90e-4 and 1.28e-3: it more than doubled with each halving of the mesh. The message says what was
  measured nearest to the y⁺ it found, and that nothing was measured between y⁺ 11.3 and 20.9 or between 20.9 and
  36; from y⁺ 36 it says that in a turbulent boundary layer such a wall shear is not usable as an answer (text changed 2027-01-02; when it warns is
  unchanged).
- `RansResolutionWarning` also when the wall shear alternates from one wall edge to the next (registered
  2027-01-01). On the finest flat-plate mesh at ν = 5e-8 the shear, taken from the P2 velocity gradient of each wall
  edge's triangle, alternated over 93 % of the plate by about ±18 % of its local value (±33 % with the first cell
  0.275 times as high; ±11 % at ν = 2e-8), the same in a solve with the pseudo time step held large; the mesh
  twice as coarse was smooth and within 1 % of a marching solution. For each wall tag the edges are put in order along
  the wall (cut where it turns by more than 30°); with m_i the mean of an edge's two neighbours and S the median |c|,
  d_i = |c_i − m_i| / max(|m_i|, 0.5 S). A run of at least 5 edges where c_i − m_i changes sign from edge to edge and
  d_i ≥ 0.05 (a sawtooth of about ±2.5 %), covering at least 5 % of the wall, warns. The shear is read along the wall,
  whatever the direction in which each edge is listed, and of several such runs the longest along the wall is
  reported. The message gives the place, the number of edges and d/2 as a share of the local value (of 0.5 S where
  the shear is smaller, as near separation), and asks for a solve on a second mesh before the wall shear is used. A
  single edge's value there is not usable, and neither is a mean over neighbouring edges (the 1-2-1 mean was 4 to 18 % off on that plate). The same check runs in
  [`solve_rans_k_omega_sst_2d`](rans_sst.md). Taking the shear from the wall reaction instead does not remove it
  (the alternation was larger). The cause is not known. It also warns on the registered flat plate's finest mesh at
  ν = 2e-7 (about ±3 % over 79 % of the plate; the mesh twice as coarse ±0.5 %) and on that plate with a stretched
  first spacing (up to ±2.8 % over 31 %): single-edge values of those solves carry that much. At ν = 1e-6 the finest
  plate stays below ±1.6 %. The turbulent heat transfer's wall heat flux has no such check: the same measure fires
  on its reaction flux in cases that are not wrong, so it cannot tell a mesh artefact there.

## Validation

### Backward-facing step against CFL3D (2027-01-02)

NASA's Turbulence Modeling Resource case 2DBFS ([backstep_val](https://turbmodels.larc.nasa.gov/backstep_val.html),
Driver–Seegmiller, Re_H = 36,000), with TMR's own grids and inflow, is compared with TMR's CFL3D answer of the same
SA model, not with the experiment. Registered before any solve: B1, the change of the reattachment length x_r from
grid G4 to G3 within 3 %; B2, x_r within 3 % of CFL3D's 6.066; B3, c_f within 10 % of CFL3D at six stations.

**B1, B2 and B3: registered, not measured (memory, 15 GB).** G3 (about a million P2 unknowns) does not fit in the
15 GB of the machine used: run alone, it was stopped by the out-of-memory killer at 13.9 GB in its third Newton step,
after steps that peaked at 10.9 to 11.6 GB. The next coarser grid, G5, did not converge. So there is no grid change,
and no criterion is claimed from G4 alone.

Reported only, on G4 (54 steps, 51 min, 2.4 GB; Re_H 36,204, 0.57 % above 36,000):

| quantity | G4 | CFL3D | G4 / CFL3D − 1 (raw) |
|---|---|---|---|
| x_r (1-2-1 mean of c_f; raw 6.046) | 6.049 | 6.066 | −0.3 % |
| 1e3 c_f (1-2-1 mean of three edges) at x/H = −3.956 | 2.972 | 2.979 | −0.2 % (+0.6 %) |
| −0.804 | 3.194 | 3.221 | −0.8 % (−3.1 %) |
| 2.804 | −1.687 | −1.680 | +0.4 % (+0.7 %) |
| 3.804 | −1.361 | −1.354 | +0.5 % (+0.7 %) |
| 9.196 | 0.793 | 0.785 | +1.0 % (+0.5 %) |
| 20.196 | 1.614 | 1.619 | −0.3 % (−0.1 %) |
| momentum thickness θ at x/H = −4 (u / u(y = 5)) | 0.183 H | 0.153 H | +20 % |

The inflow layer differs from CFL3D's: θ at x/H = −4 is 20 % thicker (the experiment's 0.139 H is 9.8 % below
CFL3D's). The excess is made near the start of the wall: there c_f is below CFL3D's (0.53 of it at x/H = −109, 0.89
at −100, within 1 % from −90 on), and θ at −109 is already 0.032 H. G4 also warns that the upstream wall shear
alternates from edge to edge (14 edges between x/H = −105 and −41, up to 19 %), and that the step face's first vertex
lies at y⁺ up to 24.9. The centre-line velocity varies by ±1.5 % from one x to the next.

### Unit invariance (2026-12-22)

Earlier development versions weighted the penalty of u and v by ν_eff alone, so in the momentum equation it was
weaker by the factor ρ, and the solution depended on ρ at a fixed ν. This holds for the development versions since the
second stage (2026-12-21), which added the penalty; no release contained the module. Results computed at ρ = 1
(nondimensionalized, as in every case below) are not affected; dimensional results with ρ ≠ 1 from those versions
should be run again. On M2 of the flat plate (ν = 2e-7, the default
start) water (ρ = 998) converged to reversed near-wall flow: 10 wall points with c_f < 0, the smallest u −0.078 and
c_f(0.97) = 5.21e-4 against 2.720e-3 at ρ = 1 (−81 %). Air (ρ = 1.2) moved the velocity by 1.6 %. With the weight ρ
ν_eff every ρ = 1 solve is bit-identical to before, so the validation below is unchanged. Checks registered
2026-12-22, before the fix ran as product code (`tests/galerkin/test_rans_unit_invariance.py`; flat plate M1,
ν = 2e-7, the default start; max-norm differences relative to ρ = 1):

| Check | Case | Registered | Measured | Verdict |
|---|---|---|---|---|
| U1 | mass unit × 1e-4, 1e4 and (slow) × 1e-3, 1e3, 2^-10, 2^10 (ρ and μ scaled, ν unchanged) | velocity, ν̃ and p/k within 1e-8 | at most 4.3e-13; at first velocity 1.45e-8 to 1.60e-8, ν̃ 7.15e-8 to 7.85e-8, p/k 3.5e-9 to 3.9e-9 (see below) | met |
| U4 | ρ = 998 and 1.2, the same ν | as U1 | water 2.2e-13, air 3.2e-13; at first water: velocity 1.60e-8, ν̃ 7.83e-8, p/ρ 3.91e-9; air: 4.5e-10, 2.2e-9, 1.6e-10 (see below) | met |
| U4 | ρ = 998 on M2 | no wall point with c_f < 0; c_f(0.97) within 1e-6 of 2.72039757e-3 (ρ = 1, measured before the fix) | 0 points; 2.7203975713e-3 | met |

**U1 and U4 (water) missed 1e-8 at first and hold it now** (measured again 2026-12-24 with OpenBLAS's Haswell and
SkylakeX kernels). The first differences were of the size the stopping tolerance allows: the run at ρ = 1 stopped at a
normalized residual of 6.8e-9, the others below 1e-10. With the tolerance tightened to 1e-12 in a study (not a solver
option), they fell to at most 1.3e-11 in velocity and 3.2e-10 in ν̃. The step control and linear solves of the next
section closed them. The threshold is the registered one, and the tests assert it.

#### Step control and linear solves in the units of each block (2026-12-22)

The step control and the linear solves above now take the equations in their own units.

- **Before:** the step-control norm summed residual rows of different units, and the linear solves pivoted on them.
  The iteration path, and with it the point where the stopping test is first met, therefore depended on the units.
  Scaling the length unit alone made the flat plate stop at 400 steps without converging, for example with the
  coordinates in millimetres.
- **Step control, chosen after measurement (post hoc):** it uses the momentum block alone.
  - A combination of the three blocks' norms, tried first, took M1 37 steps on the default CPU kernel and 140 on
    machines without AVX-512. It took M2 at ρ = 998 85 steps.
  - The momentum block alone takes the earlier 26, 34 and 38 steps.
- **The checks:**
  - Registered 2026-12-22, before these changes ran as product code. The bitwise criterion of U1 was registered in an
    amendment after a probe of three cases.
  - The tests are in `tests/galerkin/test_rans_unit_invariance.py`, all slow.
  - The case is the flat plate M1 from the default start, with one base unit scaled at a time and the fields mapped
    back to the base units.
  - The base run takes 26 steps on the default kernel and 34 without AVX-512.

| Check | Case | Registered | Measured (default kernel) | Verdict |
|---|---|---|---|---|
| U1 | L, T, M each × 2^-10 and × 2^10 | velocity, ν̃, p and c_f bit-identical; the same step count | bit-identical, 26 steps in all six (also without AVX-512, 34 steps) | met |
| U2 | M × 1e-3 and × 1e3 | the same step count; velocity, ν̃, p and c_f within 1e-8 | 26 steps; at most 4.2e-13 | met |
| U2 | L × 1e-3 | as above | 23 steps; velocity 1.56e-8, ν̃ 7.6e-8 | registered, not met |
| U2 | L × 1e3 | as above | 23 steps; velocity 1.54e-8, ν̃ 7.5e-8 | registered, not met |
| U2 | T × 1e-3 | as above | 24 steps; velocity 1.52e-8, ν̃ 7.4e-8 | registered, not met |
| U2 | T × 1e3 | as above | 22 steps; velocity 1.39e-8, ν̃ 6.7e-8 | registered, not met |

- **U1 and U4 above, judged again with these changes:** the mass unit × 1e-4, 1e4, 1e-3, 1e3, water and air now
  agree within 4.3e-13 in velocity, ν̃ and p, and bit for bit at 2^±10. On M2, water has no reversed flow and
  c_f(0.97) = 2.72039757133e-3. The first values stay recorded above.
- **The U2 misses come from the stopping test:** a decimal unit change perturbs the rounding of the iteration, which
  crosses the stopping tolerance a few steps earlier, at differences of the size that tolerance allows.
  - Without AVX-512 the same cases take 25 to 28 steps against 34, and agree within 1e-9.
  - For L and T the test asserts a regression pin fixed after the measurement (post hoc), not an accuracy gate: every
    field within 1e-7. For M it asserts the registered 1e-8. The step count is recorded and not compared, because it differs between CPU kernels.
- **The RANS checks above:** every recorded value moves by at most 1.4e-6 relative (T2) and no verdict changes. The
  flat plate takes 26 and 10 steps on M1 and M2 as before; the sequenced M3 takes 20 instead of 15.

### Second stage (2026-12-21)

The second stage registered new criteria and re-judged the first stage's with a changed method, before any judged
run: the metric-tensor SUPG above (registered) and the gradient-jump penalty (an amendment written after the
diagnosis below). The criteria, meshes, Re and boundary conditions did not change.

**Diagnosis of the first stage's M2 backflow (not judged).** The P2/P1 inf–sup constant is about 0.41–0.42 on M1–M3,
so the pressure is stable. The laminar M2 solution has no pressure sawtooth, and the turbulent M2 momentum with ν̃
frozen to the M1 field is physical. The coupled M2 solution, by contrast, alternates between the vertices and the
edge midpoints along every near-wall row (26 sign changes over 53 points). The metric-tensor τ alone, other
triangulations of the same nodes and grad–div stabilization did not remove it; the gradient-jump penalty did.

Verification (fast tests):

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| V1a (first-stage case and meshes) | u, v, ν̃ ≥ 2.7; p ≥ 1.8; errors fall | u 2.99, v 2.99, ν̃ 3.04, p 2.35 | met |
| V1b | u, v, ν̃ ≥ 1.8; p ≥ 1.5 | u 2.79, v 2.77, ν̃ 2.86, p 2.24 | met |
| V2, N2 (n = 16), I | as in the first stage | as in the first stage | met |
| V4, MS1 (Eça et al. 2007, Re = 1e6, n × 2n cells stretched to the wall y = 0, n = 8, 16, 32): L2 orders | u, v, ν̃ ≥ 2.0; errors fall | n = 16 does not converge from ν̃ = 0 (residual 0.46 after 400 steps); n = 8 converges | registered, not met |
| V5, MS1 wall drag on n = 32 against 16 ln 2 ν/√π = 6.2571e-6 | within 1 %; its error falls | no converged n = 16 and n = 32 solutions; n = 8: 6.572e-6 | registered, not met |

From the default start, after the default 400 steps the n = 16 iterate has a large ν̃ away from the wall (ν̃ ≈ 2.2e4 ν
where the exact value is 0.12 ν). This was first read as a second solution of the discrete problem; the study below
shows that the state is transient: continued, the iteration reaches the physical solution after 2112 steps, and no
second solution was found. Started from the exact fields,
n = 16 converges in 6 steps to the solution close to the exact one (u error 3.4e-5, drag 6.06e-6); this run is a
diagnostic, not the registered check. From ν̃ = 0 the path of the iteration also depends on rounding: on n = 8 it took
154 to 286 steps on Linux with other BLAS kernels or a 1e-12 change of the start, and did not reach 1e-8 within 400
steps on macOS arm64, while every converged run gives the same solution. Whether the ν̃ = 0 start converges therefore
depends on the platform; the CI test of n = 8 starts from the exact fields (6 to 8 steps). The cause of the failed V4 and V5 is that the iteration from ν̃ = 0 does not
reach that solution on the finer MS1 meshes. The next action is a continuation in the source or in ν that keeps the
iteration on the physical branch, with V4 and V5 judged again.

Flat plate (the first stage's case and meshes, solved in sequence M1 → M2 → M3):

| Check | Registered | Measured | Verdict |
|---|---|---|---|
| V3, laminar limit on M3 | ν̃ = 0; c_f/Blasius within 2 % | ν̃ = 0; 1.0120, 1.0119, 1.0101, 1.0072 | met |
| N1, every turbulent solve converges | ≤ 1e-8 on M1–M3 | 26, 10 and 15 steps; M3 713 s on one thread | met |
| T1, c_f against Coles–Fernholz at the computed Re_θ, M3 | within 5 % at x = 0.5, 0.97, 1.5, 1.9 | +16.8, +16.9, +13.2, +14.0 % (each one point on a ±3 % sawtooth, post hoc below) | registered, not met |
| T2, dθ/dx against c_f/2, M3 | within 3 % at x = 0.5, 0.97, 1.5 | +67, +179, +52 % | registered, not met |
| T3a, sublayer y⁺ ≤ 2 at x = 0.97, M3 | \|u⁺/y⁺ − 1\| ≤ 2 % | 0.38 % | met |
| T3b, log layer 50 ≤ y⁺ ≤ 300, M3 | within 4 % | 0.44 % | met |
| T4, c_f(0.97) on M1, M2, M3 | differences fall; \|M3 − M2\| ≤ 2 % | 2.677e-3, 2.720e-3, 2.795e-3: differences 4.3e-5 then 7.4e-5; 2.66 % (M3 one point on a ±3 % sawtooth, post hoc below) | registered, not met |
| T5, peak of ν_t/ν at x = 0.97, M3 | 0.1 to 0.9 δ99 | 0.48 δ99 | met |
| N2, two turbulent runs on M1 | bit-identical | bit-identical | met |

T1 and T2 use a momentum thickness integrated over the whole 1 m height. The outer velocity falls slowly from 1.0018
to 1.0000 across it, which adds about 75 % to θ at x = 0.97 (Re_θ 13 679 instead of about 7 800). Post hoc, with θ
integrated only up to the edge of the layer, T1 reads +2.6, +5.4, +4.8 and +6.6 % and T2 +2.1, −6.4 and −9.0 %;
these values are reported only and change no verdict. The cause of the failed T4 is that c_f still rises from M2 to
M3. The next action for the plate is a finer mesh level and a corrected θ, registered again.

**Post hoc (2027-01-01): the M3 values are single points on a sawtooth.** On M3 the wall shear alternates from one
wall edge to the next by about ±3 % of its local value over 79 % of the plate (M2 ±0.5 %; see
[Results](#results)); the values above are read linearly between neighbouring edge midpoints, so each is one point on
that sawtooth. At x = 0.97 on M3 the reading is 2.795e-3, the two edges around it 2.657e-3 (x = 0.910) and 2.806e-3
(x = 0.975), their mean 2.731e-3. Read as that mean at every level, c_f(0.97) is 2.717e-3, 2.707e-3 and 2.731e-3 on
M1, M2 and M3: |M3 − M2| is 0.89 %, within the 2 %, but the differences (−1.0e-5, then 2.4e-5) do not fall, so
T4's verdict is the same; part of the "rise from M2 to M3" above is the phase of the sawtooth. T1 read the same way
is about +14.9, +14.3, +11.5 and +12.9 %, above its 5 % as before. These readings are reported only; the verdicts are
unchanged.

**Backward-facing step (registered, not attempted).** The registration made the separated Driver–Seegmiller step
(reattachment length within 5 % of the SA reference 6.02 of Rumsey and Thomas, NASA 2008, and four further checks)
conditional on N1 and T4 being met on the flat plate. T4 is not met, so the step was not run: registered, not met
(gate).

A later, separate registration compares the step with CFL3D instead: see
[Backward-facing step against CFL3D](#backward-facing-step-against-cfl3d-2027-01-02).

Fault injections on the final sources: the metric built from edge vectors instead of barycentric gradients (N2, V1b);
the c_b2 term dropped (V1a, V1b); the typed MS1 with σ = 5 (the check of the typed MS1 against the published drag).
The isotropic viscous length h = sqrt(2 area) in τ, the reaction rate dropped from τ_s and the gradient-jump penalty
removed are not caught by the fast tests; on the slow plate test, the penalty removed fails T3a
(sublayer deviation 9.1 %), while the isotropic viscous length passes every plate check (in 50 min, over the 45-minute
budget) and the dropped reaction rate passes every plate check too (c_f(0.97) moves by 8e-6 relative on M1 and 7e-9
on M3). These two are not caught.

Tests: `tests/galerkin/test_rans_spalart_allmaras.py`, `tests/galerkin/test_rans_spalart_allmaras_negative.py`,
`tests/galerkin/test_rans_ms1.py` (the published drag, the typed MS1 against it and the n = 8 solve from the exact
fields) and the slow `tests/galerkin/test_rans_flat_plate.py` (V3, N1, T1–T5, N2; 20 min on one thread). The slow
plate tests have run on Linux only; the macOS and Windows platform runs cover the fast tests.

#### Causes of the second stage's missed checks (study after the results)

A study registered after these results, before its own experiments, tested the causes written above for V4, V5
and T1, T2 and T4. `studies/rans_unmet_causes_ms1.py` and `studies/rans_unmet_causes_plate.py` rerun it. A cause is
written only where an experiment's predicted signature appeared and the competing one did not. The verdicts and
thresholds above are unchanged. Linux, one OpenBLAS thread, SkylakeX kernel only (each run once).

The study's measurements reproduced the second stage first:
- MS1 n = 8 from ν̃ = 0: 157 steps, drag 6.572e-6.
- MS1 n = 16 from ν̃ = 0: residual 0.463 after 400 steps.
- The plate, M1 → M2 → M3: c_f(0.97) 2.677e-3, 2.720e-3 and 2.795e-3 in 26, 10 and 15 steps (M3 720 s, 2.9 GB).
- The post hoc T1 and T2 values above, digit for digit.

**V4, V5 (MS1): the iteration from ν̃ = 0 is slow, not trapped.**

- **Continued for longer.** n = 16 from ν̃ = 0 with up to 3000 steps reaches a residual of 6.1e-12 after
  2112 steps.
- **The state it reaches is the physical solution:** u error 3.40e-5 and drag 6.0587e-6, the same as the
  solution started from the exact fields.
- **The 400-step state is transient.** The residual stays between 0.1 and 0.6 for about 1800 steps, then falls.
  The last 200 steps show no limit cycle.
- **What this changes above.** The study found no second discrete solution, so the claim of more than one solution is
  not supported. Neither registered signature (a second solution far from the exact one, or a stall above 1e-3)
  appears, so the cause is not decided beyond too few steps.
- **Mesh sequencing.** Starting each mesh from the previous mesh's solution (n = 8 → 16 → 32), n = 16 converges
  in 6 steps (u error 3.40e-5, drag −3.2 %) and n = 32 in 7 steps (u error 7.48e-6, drag +0.09 %).
- **Next action.** Mesh sequencing, with V4 and V5 judged again under a new registration. These values are
  reported only and judge nothing.

**T4 (c_f grid convergence): not decided.**

- **Along the plate.** Refining M3 only in x (twice the x lines, 13 steps, 26 minutes, 5.7 GB) lowers c_f(0.97)
  by 2.37 % (and by 1.13, 1.31 and 0.98 % at x = 0.5, 1.5 and 1.9). The full refinement from M2 to M3 raised it by
  2.66 %.
- **Across the plate.** Refining only in y did not converge within the study's cap of 3 hours: after 51 steps,
  the residual stayed near 6e-4. Its share is unknown.

**T2 (momentum integral): the slope noise accounts for part of it, the c_f error does not.**

- **The slope.** With θ to the layer edge, the registered central difference over ± 0.05 gives T2 = −6.44 % at
  x = 0.97 and −8.98 % at 1.5 on M3. A least-squares slope over x ± 0.2 (9 stations) gives −2.56 % and +0.26 %:
  9.2 points at x = 1.5, above the study's 5-point rule, and 3.9 points at x = 0.97.
- **The c_f error.** Against the c_f change of the x refinement, the T2 changes are 4 to 5 times larger with the
  central difference and of the wrong sign at x = 1.5 with the fitted slope, so the c_f error does not explain
  T2.
- **Reading.** T2's registered value is dominated by the noise of the slope of θ at x = 1.5. At x = 0.97 the cause
  is not decided.

**T1: reported only.** With θ to the layer edge, T1 is +2.6, +5.4, +4.8 and +6.6 % on M3 and +1.5, +2.9, +3.5 and
+5.5 % on the x-refined mesh. The post hoc diagnosis above (θ over the whole height) is unchanged, and the study
claims no other cause.

The backward-facing step is still not run: its gate, T4, is unchanged.

### First stage (2026-12-20)


The first stage used τ_m = [(2|u|/h_u)² + (4 ν_eff/h_min²)²]^(−1/2) and τ_s = [(2|u|/h_u)² + (4 ν_s/h_min²)² +
s²]^(−1/2), with h_u the element length along u and h_min the smallest altitude, and no gradient-jump penalty. The
criteria were registered before the results. The stabilization was changed once, before any judged flat-plate run
(amendment 1): the registered τ used h = sqrt(2 area) in the viscous bound of both equations and no reaction term.
With it the flat plate did not converge on any mesh: the velocity next to the wall oscillated between −12 and 15 and
ν̃ grew to ±5e2 and beyond. The verification rows were run with both forms and both are listed; the verdicts use the
amended form.

Manufactured solutions on the unit square (ν = 0.01, ρ = 1, d = y + 0.1 given as `wall_distance`; meshes n = 8, 16,
32; L2 orders on the last pair):

| Check | Registered | Registered τ (first run) | Amended τ | Verdict |
|---|---|---|---|---|
| V1a, ν̃ = ν (19 + cos πx sin(πy + 0.3)) > 0, limiter and cap of r inactive | u, v, ν̃ ≥ 2.7; p ≥ 1.8; errors fall | u 2.59, v 2.59, ν̃ 3.11, p 2.55 | u 2.96, v 3.02, ν̃ 3.37, p 2.65 | met (amended τ); registered τ: u, v not met |
| V1b, ν̃ = ν (1.5 − 3 sin πx sin πy), changes sign inside | u, v, ν̃ ≥ 1.8; p ≥ 1.5 | u 2.80, v 2.57, ν̃ 2.90, p 3.99 | u 2.90, v 2.63, ν̃ 3.06, p 4.36 | met |
| V2, wall distance to an L-shaped wall and an inclined wall | the exact distance to 2e-13 | — (τ-independent) | equal to 2e-13 | met |
| N2, two runs of V1a at n = 16 | bit-identical | — | bit-identical | met |
| I, input refusals (unknown or no wall tag, ν̃ < 0 on a boundary, ρ or μ ≤ 0, text quantities, negative or non-finite distance) | refused with the argument named | — | refused | met |

Flat plate at zero pressure gradient: x ∈ [−0.33, 2], y ∈ [0, 1], plate on y = 0 for x ≥ 0, symmetry upstream, inflow
u = (1, 0) and ν̃ = 3ν, do-nothing top and outflow. Nested meshes M1 < M2 < M3 (M3: 128 × 64 cells, first cell
2e-6 high). Fully turbulent at ν = 2e-7 (Re = 5e6 per metre); laminar limit at ν = 1e-5.

| Check | Registered | Measured (amended τ) | Verdict |
|---|---|---|---|
| V3, laminar limit on M3 | ν̃ = 0; c_f/Blasius at x = 0.25, 0.5, 1, 1.5 within 2 % | ν̃ = 0; 1.0118, 1.0118, 1.0099, 1.0049 (registered τ: 1.0119, 1.0118, 1.0099, 1.0070) | met (both forms) |
| N1, every turbulent plate solve converges | normalized residual ≤ 1e-8 on M1–M3 | M1: 77 steps, 9.0e-9. M2: converges, but to reversed near-wall flow (u down to −0.04 to −0.06 next to the wall, c_f < 0 near x = 0.7–0.95). M3: not run | registered, not met |
| T1, c_f against Coles–Fernholz at the computed Re_θ, M3 | within 5 % at x = 0.5, 0.97, 1.5, 1.9 | no valid M3 solution | registered, not met |
| T2, momentum integral dθ/dx against c_f/2, M3 | within 3 % at x = 0.5, 0.97, 1.5 | no valid M3 solution | registered, not met |
| T3a, viscous sublayer y⁺ ≤ 2, M3 (registered T3) | \|u⁺/y⁺ − 1\| ≤ 2 % at x = 0.97 | no valid M3 solution | registered, not met |
| T3b, log layer 50 ≤ y⁺ ≤ 300, M3 (registered T3) | u⁺ against (1/0.41) ln y⁺ + 5.0 within 4 % | no valid M3 solution | registered, not met |
| T4, c_f(0.97) on M1, M2, M3 | differences fall; \|c_f(M3) − c_f(M2)\| ≤ 2 % | M1 2.677e-3; M2 reversed flow; M3 not run | registered, not met |
| T5, peak of ν_t/ν at x = 0.97, M3 | between 0.1 and 0.9 δ99 | no valid M3 solution (M1: 0.38 δ99, reported only) | registered, not met |
| N2, two turbulent runs on M1 | bit-identical | bit-identical | met |

The turbulent M1 solution is recorded but not judged: c_f is 2.966e-3, 2.677e-3, 2.510e-3 and 2.380e-3 at x = 0.5,
0.97, 1.5 and 1.9, against Coles–Fernholz 2.018e-3, 1.944e-3, 2.143e-3 and 2.202e-3 at the computed Re_θ. M1 is too
coarse to resolve the layer. On M2 the stabilized coupled solution develops reversed flow and a pressure that
oscillates along x next to the wall; the same happens without SUPG on the momentum equation and without SUPG at all,
while the laminar M2 solution is correct. The defect lies in the turbulent coupling on the finer meshes and is not
resolved. The next action is a stabilization that separates the streamwise and wall-normal lengths of the thin wall
cells (anisotropic SUPG) and a fresh registration of T1–T5 and N1.

Fault injections, each caught by the fast tests: c_b1 = 0.1 and κ = 0.40 (the constants and V1a/V1b); f_v1 omitted
from μ_t, the c_b2 term dropped and μ_t left out of the momentum equation (V1a and V1b); f_n = 1 on the negative
branch (V1b); the wall distance measured to the wall nodes instead of the segments (V2). SUPG without its viscous
part, an inconsistent stabilization, is caught by V1a (orders u 1.50, v 1.60, ν̃ 1.97, p 1.75).

The second stage re-ran these checks with its method; its results are in the section above.

#### Causes of the first stage's missed checks (study after the results)

A study registered after both stages, before its own experiments, separated the causes of the first stage's
misses. `studies/rans_unmet_causes_stabilization.py` reruns it. The first-stage stabilization is rebuilt inside the
current code by overriding the SUPG parameter and the gradient-jump coefficient in the study's process; the
shipped code is unchanged. The verdicts above stand. Linux, one OpenBLAS thread: V1a gives the same digits with
the Haswell and SkylakeX kernels; the plate runs used SkylakeX only.

**V1a with the registered τ: the isotropic viscous length in τ.**
- The override reproduces the first stage: u 2.585, v 2.590, ν̃ 3.114 and p 2.553 with the registered τ, and
  2.962, 3.018, 3.368 and 2.652 with the amended τ.
- The isotropic length h = √(2 area) with the reaction term restored still gives u 2.585 and v 2.590.
- The amended lengths without the reaction term give u 2.962 and v 3.018.
- The low u and v orders come from the isotropic viscous length alone; the missing reaction term changes no
  order in the third digit.

**N1 and T1–T5: the missing gradient-jump penalty, not the SUPG length scales.**
- The override reproduces the first stage's M1, 77 steps and c_f(0.97) = 2.677e-3.
- It also reproduces the reversed M2 flow: the smallest u below y = 1e-3 is −0.057, and c_f < 0 from x = 0.72,
  over 4 wall points up to x = 1.63, where the first stage recorded 0.7–0.95.
- Four M2 solves, after M1, combined the first-stage or the metric τ with the gradient-jump penalty off or on:

  | τ | Penalty | Smallest u on the first P2 row | Wall points with c_f < 0 | Alternations on the row (0.5 ≤ x ≤ 1) |
  |---|---|---|---|---|
  | first stage | off | −0.0029 | 4 | 4 |
  | first stage | on | +0.0134 | 0 | 0 |
  | metric | off | −0.0033 | 9 | 4 |
  | metric | on | +0.0134 | 0 | 0 |

- With the penalty, the first-stage τ gives the physical M2 solution; without it, the metric τ reverses.
- The M2 backflow was therefore caused by the missing penalty, and the first stage's proposed anisotropic SUPG is
  not needed for it.
- These checks were judged again by the second stage, above.

## Limits

- **The turbulent results are not validated.** The flat plate converges on all three meshes, but c_f is not
  grid-converged within 2 % and the registered comparisons T1 and T2 fail; MS1 does not converge from ν̃ = 0
  within the default 400 steps on its finer meshes. The separated backward-facing step was compared with CFL3D on one
  grid only: x_r within 0.3 % and c_f at six stations within 1 % (the single-edge value within 3.1 %), with an inflow layer 20 % thicker; the registered
  grid-change and reference checks are not measured, because the finer grid does not fit in 15 GB (see
  [Validation](#backward-facing-step-against-cfl3d-2027-01-02)).
- **Low viscosity on the flat plate.** On its validation meshes M1–M3 (made for ν = 2e-7) the flat plate converges
  at ν = 5e-9 and 3e-9 on M1 and M2 and at 2e-9 on M1, M2 and M3 (M3 in 319 steps, each mesh started from the
  previous one's answer); 5e-9 and 3e-9 on M3 were not run. At 1e-9 M1 does not converge from a uniform start, and
  converges in 16 steps from the 2e-9 answer. These answers are not usable for the wall shear: the first vertex lies
  at y⁺ 36 to 71 and c_f more than doubles with each halving of the mesh (see the y⁺ warning under
  [Results](#results)); at 2e-9 ν̃ is negative at 138, 161 and 1,252 unknowns on M1–M3, down to −6079ν.
- The edge-alternation warning sees only a sign change from one edge to the next: a pattern that repeats every three
  edges, a run of four edges or fewer (such as the short real sawtooth right behind the flat plate's leading edge,
  0.5 to 0.9 % of the wall on the coarser meshes), and walls of fewer than 7 edges are not reported. Neither is a
  run shorter than 5 % of its wall: on a backward-facing step at Re = 2000 on a coarse mesh (1,680 triangles) the top
  wall alternates by about ±10 % from edge to edge over x = −0.15 to 0.5 (1e3 c_f 10.1, 11.0, 9.0, 10.8, 9.0, 10.1,
  8.8; measured in review), under 5 % of that wall's length of 28, and no warning is given. A closed wall is
  measured as an open chain from an arbitrary edge.
- The start matters. On MS1, the iteration from ν̃ = 0 needs about 2100 steps on n = 16, against the default 400,
  and then reaches the physical solution (see the study under the second stage). The solver starts ν̃ at the
  largest prescribed value. A start from a nearby solution (`initial_velocity`,
  `initial_spalart_allmaras_working_variable`), for example the previous mesh's solution, is more reliable.
- Planar, steady, incompressible, fully turbulent (no trip, no transition), and SA-noft2 only. There is
  no wall function, no compressibility and no rotation or curvature correction, and no simcase document type.
- Every validation case runs at ρ = 1. A change of units by powers of two gives bit-identical results; other changes
  of units agree to the stopping tolerance (velocity within 2e-8, ν̃ within 1e-7 on the flat plate; U2 above).
- Each Newton step factors the coupled system directly, so the cost grows quickly with the mesh. Systems of 12,000
  unknowns or more (7,000 after the first step), with enough cells across, are factored in the elimination order of
  [2D Stokes](stokes.md#formulation), at 27,300 unknowns in 0.8 s instead of 3.0 s; when such a solution leaves more than
  `1e-10` of the terms of a block of equations, the solve goes back to partial pivoting, and the `galerkin` logger records it at level INFO.
