# 3D finite-strain J2 (von Mises) plasticity

[한국어](../../locales/ko/pages/packages/galerkin/finite_strain_plasticity3d.md)

`galerkin.finite_strain_plasticity3d.solve_finite_strain_j2_plasticity_3d` follows an elastoplastic
solid through large strains and rotations along a path of load factors: stretching, bending or
expanding a metal part well past yield, with unloading and reversal. It is the finite-strain
counterpart of [`solve_j2_plasticity_3d`](plasticity3d.md), with the same loads, meshes and solver
controls (no kinematic hardening; see Limits).

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.finite_strain_plasticity3d import solve_finite_strain_j2_plasticity_3d

mesh = QuadraticMesh3D(box_mesh(1.0, 1.0, 1.0, 2, 2, 2))
held = {}
for c, tag in enumerate(("x0", "y0", "z0")):                 # rollers on three faces
    held.update({(int(n), c): 0.0 for n in np.unique(mesh.tagged_faces[tag])})
held.update({(int(n), 0): 0.5 for n in np.unique(mesh.tagged_faces["x1"])})   # stretch to 1.5
result = solve_finite_strain_j2_plasticity_3d(
    mesh, youngs_modulus=200e9, poisson_ratio=0.3, yield_stress=250e6,
    isotropic_hardening_modulus=10e9, prescribed_displacement=held,
    load_factors=list(np.linspace(0.05, 1.0, 20)))
result.cauchy_stress                 # (T, 3, 3) Pa
result.equivalent_plastic_strain     # (T,) accumulated plastic strain
result.deformation_gradient          # (T, 3, 3)
```

## Model

The deformation gradient splits multiplicatively, `F = Fe Fp`, with zero plastic spin. The elastic
energy is logarithmic (Hencky) in the elastic left stretch:

    tau = lambda tr(eps_e) I + 2 mu eps_e,    eps_e = 1/2 ln(be),    be = Fe Fe^T,
    f = |dev tau| - sqrt(2/3) (sigma_y + H ep),    -1/2 L_v be = dgamma n be,    n = dev tau / |dev tau|,

with `tau` the Kirchhoff stress, `H >= 0` linear isotropic hardening (`None` or 0 is perfect
plasticity) and `ep` the accumulated plastic strain. A small deformation gives the material of
`solve_j2_plasticity_3d` without kinematic hardening.

- **Integration.** The backward exponential map (Weber and Anand 1990; Eterovic and Bathe 1990;
  Simo 1992): the trial state `be_tr = F Cp^-1 F^T` is returned in its principal logarithmic
  strains by the closed-form radial return of `plasticity3d` (without back stress), and
  `be = exp(2 eps_e)`. The flow is deviatoric, so det Cp^-1 = 1 is kept by the update itself;
  nothing rescales the determinant (F6 measures it). The state per integration point is Cp^-1 and
  `ep`; F - I and Cp^-1 - I are carried apart from the identity, with `log1p`/`expm1` on the
  eigenvalues of `be_tr - I`, so small strains keep their digits.
- **Tangent.** Total Lagrangian, `P = tau F^-T`, with the exact consistent tangent. The
  derivative of the logarithm uses its divided differences; equal or nearly equal eigenvalues take
  their limit (a series in the relative gap below 1e-4). The update has an incremental potential,
  so the tangent is its Hessian and symmetric (measured to 2e-16, F5b).
- **Elements.** Linear tetrahedra (`Mesh3D`) take one point; ten-node tetrahedra
  (`QuadraticMesh3D`, straight or with `curved_faces` spheres as in plasticity3d) take the positive
  four-point rule.
- **Mean dilatation.** On ten-node tetrahedra `mean_dilatation=True` (the default) uses
  `F_bar = (J_bar/J)^(1/3) F` at every point, with `J_bar` the element's ratio of current to
  reference volume from the same quadrature (|det J| weights on curved elements). `F_bar` enters
  the incremental potential, so the internal force is its gradient and the tangent stays
  symmetric: the nonlinear counterpart of the P2–P0 mixed element (Nagtegaal; Simo, Taylor and
  Pister). It removes the volumetric locking of isochoric plastic flow (G1, L1). On linear
  tetrahedra `J_bar = J`, so the flag changes nothing there.
- **Loads.** Dead loads in the reference configuration (prescribed displacements, a body force
  density per reference volume, tractions per reference area), all scaled by the load factor; the
  factors may rise, fall and change sign.
- **Solver.** Newton's method with the consistent tangent, the line search, the halving (at most 8
  in a row, `STEP_CUT_LIMIT`) and the acceptance rules of `solve_j2_plasticity_3d`. An increment
  whose iterate inverts an element (det F <= 0) is halved. A failure raises
  `FiniteStrainPlasticityConvergenceError` with the last converged factor and displacement, and
  `result`: the result of the converged path up to that factor (None before the first), the same as
  a solve along those converged factors.

## Result fields with the mean dilatation

| Field | Computed from |
|---|---|
| `deformation_gradient`, `jacobian` | F, the gradient of the displacement, and det F (not F_bar) |
| `kirchhoff_stress` | tau(F_bar), the constitutive Kirchhoff stress |
| `cauchy_stress`, `von_mises_stress` | tau(F_bar)/J_bar (det F_bar = J_bar); von Mises of the mean Cauchy stress |
| `first_piola_kirchhoff_stress` | tau(F_bar) F_bar^-T |
| `elastic_left_cauchy_green`, `inverse_plastic_right_cauchy_green`, `equivalent_plastic_strain` | the state of the update with F_bar |

The internal force is the integral of `P(F_bar) : dF_bar/du`, not of `P(F_bar) : dF/du`; the two
differ by the coupling through J_bar. Without the mean dilatation F_bar = F. Per-element fields
are the means of the four points (|det J|-weighted on curved elements);
`point_inverse_plastic_right_cauchy_green` (T, Q, 3, 3) and `point_equivalent_plastic_strain`
(T, Q) are the state at every point. History arrays have one row per converged factor, halved increments
included: `displacement_history`, `equivalent_plastic_strain_history`, `reaction_force_history` and
`jacobian_history` (K, T), det F as `jacobian` (its last row is `jacobian`). Homogeneous fields cannot tell these choices apart
(F_bar = F there); the assembled tangent against differences of the assembled force (F5b) and the
stress-field pressure against the reaction pressure (G1p below) can.

## Validation

Criteria F1–F7, G1 and L1 were registered before the solver existed, with an amendment before any
code (E = 200 GPa, nu = 0.3, sigma_y = 250 MPa; H = 10 GPa or 0 as stated). The references are
independent of the engine (`tests/galerkin/finite_strain_plasticity3d_references.py`): R1 a
material point integrated on Fp (polar decomposition by SVD, the matrix exponential, a scalar root
search), R2 uniaxial stress in closed form in the logarithmic strain, R3 the thick sphere as a
one-dimensional total-Lagrangian problem in the reference radius (1600 P2 elements; against Lamé at
u(a) = 1e-9 a: 1.4e-8; 400 against 1600 elements: 1.9e-8). Tests:
`tests/galerkin/test_finite_strain_plasticity3d.py`; the rows marked gated run only with
`OPENPHYSICS_FINITE_STRAIN_PLASTICITY3D_GATES=1`. "MD" is P2 with the mean dilatation, "full" P2
without it. Measured on OPENBLAS_CORETYPE=SkylakeX, one thread, unless stated.

| | Check | Criterion | Measured | |
|---|---|---|---|---|
| F1 | uniaxial stress on a 2 × 2 × 2 block, rollers, stretch 1 → 1.5 then elastic unloading, and 1 → 0.7; H = 0 and 10 GPa; P1, full, MD; against R2 | displacement, Cauchy stress, ep, Cp^-1, reaction ≤ 1e-10 | ≤ 5.0e-11 on SkylakeX; on Haswell the Cauchy stress of MD, H = 0, tension is 2.0e-10, every other value ≤ 1e-10 | **registered, not met** (one case on Haswell) |
| F2 | homogeneous simple shear γ 0 → 1 → 0.5 (150 factors) and F = I + tA (100 factors), boundary prescribed; H = 0 and 10 GPa; P1 and MD; against R1 at the same factors | tau, ep, Cp^-1 ≤ 1e-10 | ≤ 6.4e-12 | met |
| F3 | superposed rigid rotation: 20 material states; the F2 shear path on a block rotated 0 → 90° about (1, 2, 3) during the flow | ≤ 1e-12 (point), ≤ 1e-10 (block) | 1.9e-14; 3.6e-13 (P1), 7.6e-14 (MD) | met |
| F4 | small-strain limit against `solve_j2_plasticity_3d` (H = 10 GPa; full P2): uniaxial block (P1), pure shear (P2), sphere n = 4 (curved P2); amplitudes 16, 8, 4, 2 εy | d ≤ 10 × the largest strain; log₂ of each consecutive ratio in [0.8, 1.2] | bound: met for every case (largest d/strain 8.5, pure-shear stress); order: met for the displacement (uniaxial 1.01–1.08, sphere 0.90–0.95) and the sphere stress (1.03–1.10); not met for the pure-shear stress (1.73–1.87) and ep (0.69–1.85), the uniaxial stress (0.63–1.33) and ep (0.41–0.89) and the sphere ep (0.55–0.85); the pure-shear displacement is identical to rounding | **registered, not met** (order clause, 5 of 9) |
| F5a | material tangent dP/dF against central differences, 10 elastic and 10 plastic states with equal-eigenvalue states | ≤ 1e-6 | 4.3e-10 | met |
| F5b | assembled tangent against central differences on the sphere n = 4 at u(a) = 0.05a (plastic); gated | ≤ 1e-6; symmetry ≤ 1e-11 | P1 1.9e-10, full 4.7e-10, MD 7.5e-9; symmetry ≤ 2.1e-16 | met |
| F5c | Newton order estimates q on the sphere n = 4 G1 paths (P1, full, MD): triples of scaled residuals in (1.24e-10, 1e-1] | ≥ 90 % with q ≥ 1.8; ≥ 10 triples | 231 triples; q ≥ 1.8: full 98 %, P1 36 %, MD 53 % (pooled 60 %) | **registered, not met** (share) |
| F6 | det Cp^-1 after F2, F3 and G1 (n = 8, MD; gated) | \|det − 1\| ≤ 1e-12; positive definite | ≤ 1.0e-14; 2.2e-15 | met |
| F7 | patch test: 3 × 3 × 3 block, interior nodes moved up to 0.25 cell, boundary on F = I + tA, interior free; P1, full, MD | interior displacement and element state ≤ 1e-10 | displacement ≤ 2.4e-16, stress ≤ 1.4e-14 | met |
| G1 | sphere a = 0.1 m, b = 0.2 m, H = 0, inner face displaced radially to 0.2a in 40 factors; nominal inner pressure and mean outer radial displacement at u(a)/a = 0.05, 0.1, 0.2 against R3; curved MD n = 4, 6, 8; gated | n = 8 ≤ 1e-2; each falls; fitted order ≥ 1.0 | n = 8: ≤ 8.8e-3; every error falls; orders 1.2 to 6.3 | met |
| L1 | elastic sphere u(a) = 1e-4 a, nu = 0.3 and 0.4999, curved MD n = 8; gated | at 0.4999 ≤ 2 × at 0.3, and ≤ 1e-3 | 0.3: 1.8e-4, 4.2e-4; 0.4999: 2.4e-4, 7.8e-4 | met |
| B | both OpenBLAS kernels, Haswell and SkylakeX | the same verdicts | F1 differs (above) | **registered, not met** |

F1: with H = 0 the stress of a perfectly plastic state is deviatoric at yield plus the pressure
`K ln J_bar`, and K/sigma_y ≈ 1300 turns the last digits of the displacement into the stress: the
displacement agrees with R2 to 2.3e-11 (Haswell) and 5.9e-12 (SkylakeX). A tighter solver tolerance
(1e-14) does not reduce it (2.8e-10), so it is rounding, not convergence.

F4: the bound holds everywhere, but the registration assumed every difference falls at first
order. The pure-shear stress differs at second order (the first-order term vanishes by symmetry:
the finite-strain normal stresses are O(γ²)), and the ep differences near first yield do not
scale (the yield point itself moves by O(ε²) while ep ∝ ε − εy). The test asserts the bound for
every case and the order for the three pairs where it holds.

F5c: Newton converges quadratically, but the triple estimate `ln(e3/e2)/ln(e2/e1)` reaches 2 only
asymptotically; with a constant e_(k+1) ≈ C e_k², C ≈ 10, the iterates near 1e-2 give q of 0.6 to
1.7. MD adds a few line-search updates at the start of each perfectly plastic increment (10 to 12
updates per factor against 5 to 6 for full P2). Post hoc diagnostic over the pairs with e_k ≤ 1e-2 above the bound: the median of e_(k+1)/e_k² is
8.3 (P1), 3.7 (full) and 13.6 (MD), the largest 26.9, 13.2 and 136.

### Volumetric locking (G1r and G1p, reported)

Errors of the G1 outputs (nominal inner pressure, outer radial displacement) at u(a) = 0.2a:

| | n = 4 | n = 6 or 8 | n = 8 or 16 |
|---|---|---|---|
| MD (n = 4, 6, 8) | 5.4e-3, 7.0e-2 | 1.1e-3, 8.7e-3 | 6.6e-4, 5.0e-3 |
| full (n = 4, 6, 8) | 6.4e-2, 1.4e-1 | 3.2e-2, 4.3e-2 | 1.7e-2, 1.7e-2 |
| P1 (n = 4, 8, 16) | 2.3, 1.2e-2 | 0.72, 5.4e-3 | 0.20, 1.8e-3 |

Linear tetrahedra lock under the isochoric plastic flow: the inner pressure is 2.3 times too
large at n = 4 and still 20 % at n = 16 (falling at order 1.8). Full P2 is within 2 % at n = 8.
In the elastic sphere at nu = 0.4999 (L1) the pressure error is 18.4 (P1), 3.9e-2 (full) and
2.4e-4 (MD). G1p, the inner Cauchy pressure from the radial stress of the two innermost element
layers extrapolated to R = a against the pressure from the reaction over the current inner area:
MD 4.7e-2, 2.3e-2, 1.3e-2 at u(a) = 0.05a for n = 4, 6, 8 (9.4e-3 at 0.2a, n = 8); full 3.9e-1,
1.4e-1, 6.6e-2 (1.9e-1 at 0.2a, n = 8). The mismatch falls with n for both; the mean-dilatation
element-constant pressure is the better stress field.

Fault injections (each replaced one line of the engine): the logarithmic strain replaced by
½(be − I), the trial state Fᵀ Cp⁻¹ F, be left at the trial, the linearised update, the
−P F⁻ᵀ tangent term dropped, the equal-eigenvalue limit set to 0, J_bar from the first point, the
mean-dilatation tangent without its J_bar coupling, the ep increment without √(2/3), and curved
J_bar with equal weights. Each was caught by the registered criteria.

Cost (one thread): the G1 path (40 factors) at curved P2 n = 8 (7803 unknowns) takes 296 Newton
updates and 311 s with MD and 162 s without; P1 n = 16 (7803 unknowns) 168 s.

### Coarse meshes in bending

The mean dilatation replaces the volume change of each point by the element's mean, so the part that varies within the element has
no stiffness. In bending with one element through the thickness that is most of it, and a cantilever deflects 1.2 to 2.7 times too
much; with 2 elements up to 10 %, with 3 at most about 3 %
([table by Poisson's ratio](../simcase/mechanics_finite_plasticity3d.md#the-soft-element-warning)).

`discarded_volume_change(mesh, displacement=result.displacement_history)` measures it from the displacement, one value per load factor: with
e = ½ ln(FᵀF), the integral of (tr e − its element mean)²/3 over that of e : e. It is 0 in a uniform state, 0.2 to 0.8 in bending
with one element and below 0.05 with three. Above `SOFT_VOLUME_CHANGE` (0.06, chosen after the measurement) use at least 3 elements
through the thickness; `solve_finite_strain_j2_plasticity_3d` then issues one `SoftMeanDilatationWarning`, also for the converged part of a path that
stops. The result does not change. With curved faces give the result's `geometry_nodes` as `nodes`.

A bar one element thick also moves sideways when it is only pulled, by up to 0.57 of its largest displacement (alternating diagonals,
Poisson ratio 0.45), and neither this measure (at most 0.056 there) nor the warning of documents sees it. **Registered, not met:** a
warning for it was to catch 95 % of the wrong answers with at most 5 % false ones; the best of three candidates caught 80 % of 231 on bars 3
and 5 times as long as thick, so there is none.

### Too few load factors

The update is exact when a point stretches along fixed axes. Where a point turns while it yields, as in shear, twist and near the rough
plates of a pressed block, the error is of first order in the load step, with hardening as without: a block 1 × 1 × 0.7 pressed by
76 % in 5 steps came out 21 % off. An increment that the solver halves adds its own error, because the halving depends on rounding.

`step_rotation_history` of the result is, for every load factor, the largest rotation within the step of a point whose plastic strain
grows in it: |skew(ΔF F⁻¹)|/√2 with ΔF the change of F over the step and F its start, in simple shear half the shear of the step. Above
`STEP_ROTATION`, 5 degrees, or `HALVED_STEP_ROTATION`, 2 degrees, on a path with halved increments, the solver issues one `LoadStepWarning`. The result does not change, and the warning says only that the path may be
wrong: many of those told are right. The size of the plastic strain in a step says less. A block pressed between smooth plates is
exact with a plastic strain of 0.5 in one step, and a twisted one was 14 % off with 0.05.

**The 5 degrees were chosen on random paths** (237 at the time: blocks and bars pressed, pulled, sheared, bent and twisted), the 2 degrees after the first 600 that judged them,
and both were then judged, unchanged, [on 600 new ones](../simcase/mechanics_finite_plasticity3d.md#the-load-step-warning). To check a path, solve it again with every
step halved. The error falls in proportion to the step, so it is about twice the change. One case hides from that: when most of the yielding comes at
one load, both paths take it in one step and agree. The rotation of that step then does not fall either.

### A path past a bifurcation

A straight column pressed into yielding can start to bend from its tangent-modulus load on (Shanley), which can be a small part of Euler's. The
solver follows a symmetric path further, because nothing on it pushes the column to one side. After the last load factor, or the last one that converged when the path stops, the tangent stiffness for a small further step the
same way (1e-5 of the last one) is therefore factored once, and its negative eigenvalues are counted:
`bifurcation_modes`. With any, `PlasticBifurcationWarning` is given; the result does not change.

- **What it means.** The computed shape is in equilibrium. An imperfect real body can turn aside near this load: a column buckles, a sheet wrinkles, a bar necks. It does not say
  that the body collapses there. The count takes every point that yields as going on yielding, so it is the first load at which this can happen.
- **What to do.** First solve with twice as many load factors. If the answer changes, the steps are too large, and the warning may go away with smaller ones. If it stays, give the body a small imperfection, such as a load to the side it would bend to, a hundredth of the others, and solve the path again.
- **`bifurcation_modes` 0 on linear tetrahedra does not mean safe.** They are too stiff in bending and turn aside too late. In an independent review five straight columns 9 and 14 times as long as
  thick had 0 all along the path, while a bend of a thousandth of the thickness changed the answer by 12 to 81 %; ten-node tetrahedra warned for all five.
- **Only the last load factor is judged**, on this mesh. An uneven mesh is an imperfection itself: the path then turns aside on its own and
  there is nothing to tell.
- **`bifurcation_modes` is None when it is not known**, and `bifurcation_unknown` says why: `check_bifurcation=False`, no
  memory for reading the factor, or a state within rounding of a critical load.
- The tangent of the last step itself, which the solver uses, is too soft when the step is large, and showed bifurcations that smaller steps did not.

Against Shanley's stress π²E_t h²/(3L²), E_t = EH/(E + H), of a square column between clamped ends (H = 0.25 E, two ten-node cells across), the stress at which the warning
starts:

| Cells along the column | L/h = 12 | L/h = 18 |
|---|---|---|
| 10 | 1.16 | 1.13 |
| 20 | 1.10 | 1.06 |
| 40 | 1.09 | 1.04 |

Registered 2026-12-25, before the runs: 320 random blocks, columns and plates (3 to 12 times as long as thick, H from 0 to 0.05 E, 2 to 20 load factors, linear and ten-node tetrahedra,
225 to 1,200 unknowns, pressed, pulled or sheared), three quarters of them on meshes that are symmetric. 311 were solved. The reference is the same path in 8 times the steps, judged by every eigenvalue
from a dense solve. Paths whose answer moves by more than 5 % with the smaller steps are counted apart, because their steps are the error to
mend first.

| Check | Criterion | Steps right within 5 % (277) | Steps too large (34) |
|---|---|---|---|
| past a bifurcation, no warning | at most 5 % | 0 of 30 | 2 of 9 |
| not past one, warning | at most 5 % | 0 of 247 | 6 of 25 |
| the same path with the body bent by a thousandth of its thickness: more than 5 % off | reported | 23 of 30; 4 within 5 %, 3 did not reach the last load factor | – |
| past a bifurcation at earlier load factors only, not told | reported | none | 7 |
| time of the check, 10 or 20 load factors, over 600 unknowns | at most 10 % of the solve | at most 5.5 %; with 2 to 5 load factors up to 16 % | |

## Limits

- **Parts that nothing holds are refused before the solve.** Every separate part, and every part that meets the rest only
  along a line or at a point, must be held by its supports; the `ValueError` gives the number of free motions. The rule
  is that of the [linear solve](elasticity3d.md).
- Linear isotropic hardening only. No kinematic hardening: the small-strain Prager back stress has
  several non-equivalent finite-strain extensions. No saturation hardening, rate dependence,
  temperature, damage, anisotropy or plastic spin.
- Dead loads only: no follower pressure; no contact.
- Linear tetrahedra lock in isochoric plastic flow (above); use ten-node tetrahedra with the mean
  dilatation. There is no F-bar for linear tetrahedra.
- **The mean dilatation is much too soft in bending with few elements across the thickness.** It averages the
  volume change over the element, which bending varies across it. An elastic cantilever of 1 × 0.1 × 0.1 under its own
  weight deflected 72 %, 8 % and 4 % more than beam theory with one, two and three cells across the thickness at a
  Poisson ratio of 0, and 58 %, 6 % and 2 % more at 0.3; with `mean_dilatation=False` it was within 2.2 %. A
  `SoftMeanDilatationWarning` tells it ([above](#coarse-meshes-in-bending)). Use at least three elements across the thickness, or `mean_dilatation=False` where little of it yields. A bar one
  element thick also moves sideways when it is only pulled: by 49 to 76 % of its stretch, against 0 to 3 % with
  `mean_dilatation=False`.
- The stress of a perfectly plastic state carries the rounding of `K ln J_bar` (F1: up to 2.0e-10
  of the stress on one OpenBLAS kernel).
- **Large load steps give a wrong answer, with hardening too, where the body turns while it yields**
  ([Too few load factors](#too-few-load-factors)).
- With perfect plasticity the result depends most on how the load path is divided into increments,
  halved ones included: on the G1 sphere at n = 4 the inner-pressure error at u(a) = 0.2a moved by a
  factor of about 8 (5.4e-3 to 7.0e-4) when a different line-search rule changed which increments
  were halved. Compare perfectly plastic results at a stated sequence of load factors, and check
  `load_factor` of the result for the halved ones.
- Under perfect plasticity the mean-dilatation Newton iteration needs several line-search
  updates before its quadratic phase (F5c).
- One sparse LU per Newton update, as in plasticity3d. JAX and PyTorch values are refused
  (TypeError).
