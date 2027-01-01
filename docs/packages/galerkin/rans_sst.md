# 2D RANS with the k-omega SST model

**English** | [한국어](../../locales/ko/pages/packages/galerkin/rans_sst.md)

[Documentation home](../../README.md)

`galerkin.rans_sst.solve_rans_k_omega_sst_2d` solves the steady, incompressible Reynolds-averaged Navier–Stokes equations in 2D, per
metre of depth, with Menter's k-omega SST model. It shares the elements, the walls and the iteration of
[`galerkin.rans`](rans.md) (Spalart–Allmaras). There is no document type.

> **Experimental.** Use it for verification and method development only, not for turbulent engineering results. Every call issues a
> `RansExperimentalWarning`. A fully developed channel agrees with a 1D reference within 0.02 %. On a turbulent flat plate c_f agrees with the published value within 0.6 % on the finest mesh, but the iteration converges only from a suitable start. No separated flow
> is validated. See [Validation](#validation) and [Limits](#limits).

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.rans_sst import solve_rans_k_omega_sst_2d

mesh = rectangle_mesh(2.0, 0.5, 6, 6)      # m; far too coarse for an engineering answer

def rise(y):                               # 0 on the wall, 1 from an eighth of a metre on
    return np.minimum(1.0, 8 * y)

flow = solve_rans_k_omega_sst_2d(
    mesh, mass_density=998.0, dynamic_viscosity=1.0, wall_tags="bottom",
    prescribed_velocity={"left": lambda x, y: np.stack([rise(y), 0 * y], axis=-1),      # m/s
                         "top": (None, 0.0)},                                           # a line of symmetry
    prescribed_turbulent_kinetic_energy={"left": lambda x, y: 0.004 * rise(y)**2},      # m^2/s^2
    prescribed_specific_dissipation_rate={"left": 4.0},                                 # 1/s
    initial_velocity=(1.0, 0.0), characteristic_velocity=1.0)
print(flow.skin_friction_coefficient["bottom"], flow.wall_y_plus["bottom"])
```

## Equations

The model is Menter's of 1994 (*AIAA Journal* 32(8)) in the form that the NASA Turbulence Modeling Resource (TMR) calls **SSTm**. With
ν = μ/ρ, S² = 2 S_ij S_ij and Ω the vorticity:

- momentum: ρ (u·∇)u − ∇·(2 (μ + ρ ν_t) ε(u)) + ∇p = f, and ∇·u = 0;
- k: u·∇k = min(ν_t S², 20 β* k ω) − β* k ω + ∇·((ν + σ_k ν_t) ∇k);
- ω: u·∇ω = γ S² − β ω² + ∇·((ν + σ_ω ν_t) ∇ω) + 2 (1 − F₁) σ_ω2 ∇k·∇ω/ω;
- ν_t = a₁ k/max(a₁ ω, Ω F₂), with the blending functions F₁ and F₂ of the wall distance.

The constants are `galerkin.rans_sst.CONSTANTS`.

- **The pressure includes 2k/3.** SSTm leaves the term out of the momentum equation, so the returned pressure is p + (2/3) ρ k.
- **ω is not the unknown.** The solver uses g = ω^(−1/2) (`inverse_root_dissipation_rate`), which is 0 on a wall and linear beside it. Every flow
  has g = √(β₁/(6ν)) d there. No wall value depends on the mesh; `specific_dissipation_rate` is infinite on the walls.
- The published floor 1e-20 of the cross diffusion is a bare number with units. Its limit 0 is used, so the model does not depend on the units.

## Boundary conditions

- `wall_tags`: no slip, k = 0, g = 0. The wall distance is measured from them.
- `prescribed_turbulent_kinetic_energy` (≥ 0) and `prescribed_specific_dissipation_rate` (> 0): both are needed on every tag where the prescribed velocity enters;
  without them the call is refused. The TMR plate uses k = 1.125 U²/Re_L and ω = 125 U/L.
- Other boundaries are natural: the do-nothing traction and zero flux of k and ω.
- **An open boundary that the flow enters** has no given profile, and the answer is then not determined. `RansInflowWarning` says so when more than 0.1 % of the
  flow through the boundary does this. A channel strip open at both ends was 0.7 or 2.2 % off, depending on the direction of the mesh's diagonals.

## Discretization and solution

P2 velocity, k and g with P1 pressure, streamline (SUPG) stabilization and the gradient-jump penalty, as in [`galerkin.rans`](rans.md#discretization-and-solution).
Three things are particular to k and g:

- **g in the model terms** is taken as s exp(P2 interpolant of ln(g/s)), with s the linear interpolant of the wall distance. It has the
  nodal values and the accuracy of g and is positive wherever they are. The P2 field itself falls below 0 inside a triangle where g changes by more than a few times, as at a
  leading edge.
- **Capturing across the flow** (Codina 1993): a diffusivity |R| h²/(largest nodal value) with R the strong residual. It keeps k and g from overshooting at the sharp outer
  edge of a boundary layer and vanishes as h³ on smooth solutions. On a coarse mesh it is a visible
  part of the answer: on a plate of 1024 triangles c_f(0.97) is 4 to 6 % lower without it, by where turbulence sets in. Its part on the plates P2 and P3 below has not been measured.
- A negative k is allowed at points and is reported (`minimum_k_ratio`). The production and the eddy viscosity use max(k, 0).

The iteration is Newton's with pseudo-time steps, as in `galerkin.rans`, controlled by the residuals of the momentum, k and g. A step that more than doubles them is undone. It raises
`RansConvergenceError` when the normalized residual does not reach 1e-8.

## Start

**The iteration depends on its start; a poor one can fail.** Solve the Spalart–Allmaras flow on the same mesh first, and start from it:

```python
import numpy as np
from galerkin.rans import wall_distance

def start_from(flow, nu, wall_tags, k_least, omega_least):
    """Initial fields for the k-omega SST solver from a Spalart-Allmaras flow (nu: the kinematic viscosity)."""
    def at(x, y):
        return np.stack([np.ravel(x), np.ravel(y)], axis=1)

    def fields(x, y):
        nt = np.maximum(flow.evaluate(at(x, y))["spalart_allmaras_working_variable"], 0.0)
        eddy = nt * (nt / nu)**3 / ((nt / nu)**3 + 7.1**3)                    # nu_t of the Spalart-Allmaras model
        d = np.maximum(wall_distance(flow.mesh, wall_tags, at(x, y)), 1e-12)
        k = k_least + np.maximum(eddy - nu, 0.0)**2 / (0.05 * d**2)           # as in the logarithmic layer: 0.05 = 0.3 kappa^2
        omega = omega_least + (eddy / 0.05 + 80 * nu) / d**2
        return k.reshape(np.shape(x)), omega.reshape(np.shape(x))

    return {"initial_velocity": lambda x, y: flow.evaluate(at(x, y))["velocity"].reshape(*np.shape(x), 2),
            "initial_turbulent_kinetic_energy": lambda x, y: fields(x, y)[0],
            "initial_specific_dissipation_rate": lambda x, y: fields(x, y)[1]}
```

```python
turbulent = solve_rans_spalart_allmaras_2d(mesh, ..., prescribed_spalart_allmaras_working_variable={"inflow": 3 * nu})
flow = solve_rans_k_omega_sst_2d(mesh, ..., **start_from(turbulent, nu, "wall", 0.015, 100.0))
```

`k_least` and `omega_least` are the inflow's values. With this start the plates P1 and P2 below converge and so does the coarsest mesh of a backward-facing step. From uniform flow P1
converges too, in 111 steps; finer meshes have not been tried from it. On a flat plate the place where turbulence sets in can differ between starts on a coarse mesh: P1 has two solutions, whose c_f(0.97) differ by 0.05 %. P2 gave one
solution from three starts.

## Result

`RansKOmegaSstResult` has the fields of `RansSpalartAllmarasResult` with `turbulent_kinetic_energy`, `inverse_root_dissipation_rate` and `specific_dissipation_rate` in place of the
working variable, and three checks:

- `minimum_k_ratio`: the smallest k over the largest, at the quadrature points;
- `minimum_g_ratio`: the smallest value of the P2 field g over the largest of its triangle; below 0 beside a leading edge;
- `floor_active_points`: points where a safeguard floor of g was in use. It must be 0; otherwise a `RansResolutionWarning` is given.

## Validation

The criteria were registered before the solver was written, with fourteen dated supplements; the supplements changed the method, never a bound.

Measured on Linux in double precision. The plate is TMR's at Re = 5e6 per unit length: P1, P2 and P3 have 2048, 8192 and 32,768 triangles and a largest y⁺ of the first vertex of 4.5, 2.6 and 1.5.

| Check | Registered bound | Measured | Verdict |
|---|---|---|---|
| E1, the model's terms against the ω form typed in the test | 1e-12 | within 1e-12 | met |
| V1a, V1b, manufactured solutions, n = 16 → 32: L2 orders | u, v, k, g ≥ 2.7; p ≥ 1.8 | 2.94 to 3.05; p 2.35, 2.32 | met |
| V1w, the same with a wall | u, v, k, g ≥ 2.5; p ≥ 1.8 | 3.04 to 3.22; p 2.01 | met |
| C1 and C2, channel strip open at both ends, Re_τ 1000 and 5200, n = 64: bulk and centre velocity and largest k against 1D | 0.3 % | Re_τ 1000: +0.65 % or +2.20 % by the direction of the diagonals; Re_τ 5200: n = 16 did not converge | registered, not met |
| C1p, C2p, the same strip, periodic (added after C1) | 0.3 % | bulk +0.014 %, centre +0.013 %, k within 0.01 %; last change 0.10 % | met |
| U1, P1 in units × 2^±10 (length, time, mass) | same steps; 1e-10 | same steps, bit-identical (two earlier versions: 2.0e-9 and 2.3e-9) | met |
| U2, P1 in units × 10^±3 | same steps; 1e-8 | mass within 7.6e-9 in 56 steps; length and time up to 3.0e-6 in 56 to 65 steps for 56 (with the step control before the last supplement) | registered, not met |
| U3, P1 at ρ = 998 and 1.2, the same ν | 1e-8 | 5.1e-9 | met |
| N1, every plate solve converges | residual ≤ 1e-8 | 5.4e-9, 3.7e-11, 8.7e-10 in 54, 26, 26 steps, from suitable starts (see below) | met |
| N2, two runs of P1 | bit-identical | bit-identical | met |
| T1, P3: c_f(0.97) against 2.722e-3 | 2 % | 2.7067e-3, −0.56 % (P1 −5.30 %, P2 −1.51 %) | met |
| T1b, P3: c_f at 0.5, 1.5, 1.9 against CFL3D | 4 % | +0.37, +0.59, +2.13 % | met |
| T2, P3: dθ/dx against c_f/2 at 0.5, 0.97, 1.5 | 3 % | +0.61, −0.02, +0.13 % | met |
| T3, P3: u⁺ at 0.97 for 1 ≤ y⁺ ≤ 1000 against CFL3D | 3 % | at most 0.41 % | met |
| T4, c_f(0.97) from mesh to mesh | falling; last ≤ 2 % | 4.00 %, then 0.96 % | met |
| T5, P3: largest ν_t/ν at 0.97 against 221.4 | 5 % | 218.4, −1.36 % | met |
| T6, P3: no negative c_f; smallest k over the largest | ≥ −1e-3 | no negative c_f; −6.4e-3 at the outer edge of the layer (P1 −0.13, P2 −1.2e-2) | registered, not met |
| T7, P3: g > 0 at every quadrature point, floor in use at none | none | none (P2: the P2 field g is below 0 at 3 points beside the leading edge) | met |
| S0, the Spalart–Allmaras solver's results | unchanged | bit-identical in 5 cases | met |

**What the misses mean.** C1: the registered strip gives no profile where the flow enters, so its answer is not determined; the periodic strip was added and C1 stays as it is; no further step is planned. U2: the iteration takes another path in units that
are not powers of two, and the fields then agree to the tolerance of the solve only. Next step: register P1 with a residual of 1e-11. T6: the P2 field of k undershoots at the sharp outer edge of the layer (where u is within 1 % of the free stream), from x = 0.01 to the outflow, largest at x below 0.4;
not at the leading edge. The undershoot falls with the mesh and does not enter the eddy viscosity. Raising every nodal k of P2 to the inflow's value and solving the flow again with it changes c_f by less than 0.001 %. Next step: register a transport scheme for k that keeps it positive.

**The starts of these plates** are not the one of [Start](#start), which came later and has not been tried on P3. They take k = ν_t S/0.3 and ω = S/0.3 from the Spalart–Allmaras flow. With ω = S/0.3 up to the leading edge, P1 and P2
converge and P3 does not; with ω at its inflow value for x < 0.01, P2 converges to the same solution (c_f within 3e-7), P3 converges and P1 does not.

**The gradient-jump penalty is needed.** Without it the plate P2 takes 65 steps in place of 22 (both with the earlier step control) and c_f scatters about a smooth curve by 1.54 % (rms) in place of 0.29 %.

**Which variant the references are.** The solver is SSTm. T1's value, 2.722e-3, is an extrapolation, made for the registration, of the published incompressible results of three codes, given there as "SST/SST-V". T1b, T3 and T5 are
CFL3D's and FUN3D's results with SST-Vm (production ν_t Ω²), T1b compressible at Mach 0.2 and about 1.2 % low. On the plate the two variants differ by at most 1.7e-5 in c_f in the published results.
On the backward-facing step they differ by 3 % in the reattachment length (6.54 H with SSTm, 6.35 H with SST-Vm); that flow is not validated here.

## Limits

- Steady, planar, fully turbulent flow; no transition model, wall functions, roughness, heat or compressibility. The transition point on a plate is a
  numerical result and not a prediction.
- The wall is resolved: the first vertex belongs below y⁺ = 1. Above 5 a `RansResolutionWarning` is given. It is also
  given when the wall shear alternates from one wall edge to the next ([RANS](rans.md#results)).
- The backward-facing step was registered behind a gate (N1, T1 and T4 on the plate). The gate is open. Of the three registered meshes the two coarser ones converge, with the reattachment at 6.66 H and
  6.54 H. The finest does not converge to 1e-8: the iteration stops in the thin cells level with the top of the step. **The step's criteria (reattachment within 5 % on the finest mesh, last change at most 2 %) are therefore registered, not met**, and nothing is
  claimed for that flow. No further step is planned.
- Measured on Linux only. P3 took 2 hours and 10.4 GB on one core, after 3 hours for the Spalart–Allmaras flow it starts from.
