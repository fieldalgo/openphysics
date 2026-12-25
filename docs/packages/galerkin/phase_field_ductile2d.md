# Phase-field brittle–ductile fracture of planar bodies

**English** | [한국어](../../locales/ko/pages/packages/galerkin/phase_field_ductile2d.md)

`galerkin.phase_field_ductile2d.solve_phase_field_ductile_2d` follows quasi-static fracture of a planar P1 body in
plane strain where a crack may start after plastic flow: the phase-field damage of the
[brittle engine](phase_field_fracture2d.md) coupled variationally to J2 (von Mises) plasticity with linear isotropic
hardening. A ligament can yield and flow before it breaks, and plastic dissipation delays the onset of a crack.
Small strain, one isotropic material, rate independent. There is no document kind yet (a later piece).

```python
import numpy as np
from galerkin.mesh import rectangle_mesh
from galerkin.phase_field_ductile2d import solve_phase_field_ductile_2d

mesh = rectangle_mesh(1e-3, 1e-3, 31, 31)                    # a 1 mm steel square, pulled upwards
x, y = mesh.nodes.T
notch_nodes = np.flatnonzero((x < 0.5e-3) & (np.abs(y - 0.5e-3) < 17e-6))   # a row of elements, half way in

result = solve_phase_field_ductile_2d(
    mesh, youngs_modulus=210e9, poisson_ratio=0.3, critical_energy_release_rate=2.7e3, length_scale=100e-6,
    yield_stress=600e6, isotropic_hardening_modulus=2.1e9, model="AT1",
    prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 0): 0.0, ("top", 1): 8e-6},
    load_factors=[0.2, 0.4, 0.5, 0.6],
    prescribed_damage={n: 1.0 for n in notch_nodes})         # an initial crack: one broken element row
result.accumulated_plastic_strain_history     # (K, T) p per triangle and load factor
result.plastic_strain                          # (T, 3, 3) the last step's plastic strain (deviatoric)
result.plastic_energy_per_depth, result.plastic_dissipation_per_depth   # (K,) J/m
```

## Functional

    E(u, ε_p, p, d) = ∫ [ a(d) ψ⁺(ε − ε_p) + ψ⁻(ε − ε_p) + b(d) (σ_y p + ½ H p²) ] dA
                      + (Gc / c_w) ∫ [ w(d) / l + l |∇d|² ] dA − W(u),
    a(d) = (1 − d)² + k,   b(d) = (1 − d)²

after Alessi, Marigo and Vidoli (Arch. Ration. Mech. Anal. 214 (2014) 575). The unknowns are the displacement u
(P1), the damage d (P1) and, per triangle, the plastic strain ε_p (a deviatoric 3D tensor with ε_p,xz = ε_p,yz = 0)
and the accumulated plastic strain p. The plastic dissipation σ_y p and the hardening energy ½ H p² are degraded
with the damage by b(d): this is the coupling of the model. With k = 0, a(d) = b(d) and the plastic path of a point
does not depend on its damage; the damage is driven by ψ⁺ + σ_y p + ½ H p², so plastic work brings a crack closer.

- `model` "AT1" or "AT2" and `residual_stiffness` k as in the brittle engine.
- `split` "none" (all of ψ degraded) or "volumetric-deviatoric" (ψ⁺ = K ⟨tr ε⟩₊² / 2 + μ |dev(ε − ε_p)|², the
  trace of the elastic strain that of the total strain). Both degrade the whole deviatoric energy, so the return
  map is the same for both. "spectral" is refused: its positive part does not separate from a deviatoric ε_p in
  closed form.
- Plane strain only (ε_zz = 0): the out-of-plane plastic strain ε_p,zz and the out-of-plane stress σ_zz are kept in
  the 3D state. `plane="stress"` is refused by name.
- Irreversibility: d_n ≥ d_(n−1) (the brittle engine's bound) and p_n ≥ p_(n−1) (the return map flows only
  outward).

A comparison only: Ambati, Gerasimov and De Lorenzis (Comput. Mech. 55 (2015) 1017) couple through a degradation
a(d)^(p/p_crit) driven by a critical plastic strain; that model is not variational and is not offered here.

## Algorithm

Per load factor, alternate minimisation of E, the brittle engine's staggered loop (shared code: the same schemes,
stopping rule, energy checks, warnings and refusals):

1. (u, ε_p, p) at fixed d: Newton's method on the condensed incremental energy with the brittle engine's energy
   backtracking and stopping test, at most 200 iterations (`NEWTON_LIMIT`; the brittle engine's 50 is for its
   piecewise quadratic energy, and a plastic step of D5's path took 55). Each triangle is updated by the backward Euler radial return from the last
   converged step, as `galerkin.plasticity3d` (its active-point rule, 64 eps): the degraded trial deviator
   a(d) 2μ (dev ε − ε_p,n) against the degraded yield radius √(2/3) b(d) (σ_y + H p_n); the plastic multiplier
   f / (2μ a(d) + (2/3) b(d) H); the consistent tangent. a(d) and b(d) are the triangle means of the P1 damage
   (exact for (1 − d)²). When the prescribed values of a step change and moving them alone would yield a triangle,
   the Newton solve starts from a predictor: the free displacements follow the boundary increment through the
   tangent at the start (as `galerkin.plasticity3d`), so the increment is not put into one row of triangles.
2. d at fixed (u, ε_p, p): the brittle engine's bound-constrained QP (primal–dual active set, interior-point
   fallback, KKT residual 1e-10, the active-set band) with the driving ψ⁺ + σ_y p + ½ H p² in place of ψ⁺.
3. The brittle engine's stopping rule and energy checks, with the plastic term b(d)(σ_y p + ½ H p²) in E. Both
   staggered schemes; the default as the brittle engine ("over-relaxed").

The plastic state of a step is accepted with the step. Outputs: those of the brittle result (strain energy: the
elastic part alone), plastic_strain (T, 3, 3), out_of_plane_stress (T,) and its history (K, T),
accumulated_plastic_strain (T,) and its history (K, T), plastic_energy_per_depth (K,) = ∫ b(d)(σ_y p + ½ H p²)
and plastic_dissipation_per_depth (K,) = ∫ b(d) σ_y (p_n − p_(n−1)) of each step.

## Inputs and refusals

- The inputs of `solve_phase_field_fracture_2d`, with its meanings, defaults, checks, warnings
  (`PhaseFieldResolutionWarning`, `PhaseFieldLoadStepWarning`, the length-scale warning, once per run) and
  refusals (the coarse mesh, rigid motions, the separation and cut-off checks, `PhaseFieldConvergenceError`).
- `yield_stress` σ_y (Pa, > 0); `None` is σ_y → ∞, no plastic flow: the brittle engine's arrays (D1).
- `isotropic_hardening_modulus` H (Pa, ≥ 0; `None` is 0, perfect plasticity).
- `initial_plastic_strain` (T, 3, 3), `initial_equivalent_plastic_strain` (T,; the earlier result's p) and `initial_displacement` (N, 2)
  continue a run from an earlier result (with `initial_damage` its damage): the plastic state to start from (ε_p
  deviatoric with xz = yz = 0, p ≥ 0, given together) and the first displacement iterate. The external work counts
  from the start of the call.
- ValueError: `plane="stress"` (plane stress is not in this engine), `split="spectral"`, σ_y ≤ 0, H < 0 or not
  finite, and the brittle engine's refusals. TypeError: text quantities, JAX and PyTorch values.
- `PhaseFieldLargePlasticStrainWarning` once per run when p passes 0.1 (`LARGE_PLASTIC_STRAIN`) in a triangle with
  damage below 0.5 at its nodes: small strain no longer holds there. Inside the crack band (b(d) → 0) the yield
  radius vanishes and p grows without meaning; that band is not counted.
- The brittle engine's band checks (`PhaseFieldCrackClosureWarning`, `PhaseFieldBandLockingWarning`) read the
  elastic strain of the broken band. Where the band has flowed, a piece is judged instead by its net opening from the
  total strain: pressed shut when it is negative (it warns closing, "has yielded and is pressed shut", and is not
  compared with split "none"), open otherwise. See [the band checks of a yielded band](#the-band-checks-of-a-yielded-band).

## Validation

Gates registered before the code (2026-12-23, with amendment 1). Thresholds as registered; a missed gate is
reported with its numbers. CI: `tests/galerkin/test_phase_field_ductile2d.py`; by hand (one thread):
`studies/phase_field_ductile2d_gates.py`.

E = 210 GPa, ν = 0.3, Gc = 2.7 kN/m, H = E/100 unless stated. "Post hoc" marks what was decided after
registration.

| | Check | Criterion | Measured | |
|---|---|---|---|---|
| D1 | the brittle limit: `yield_stress=None` and σ_y = 1e6 E against `solve_phase_field_fracture_2d` on the G1 bar (plane strain, ν = 0, AT1 and AT2, splits none and volumetric–deviatoric, 70 steps loading, unloading and reloading) and the G2b opening bar (c = l/4, AT1 and AT2, 200 steps) | every array SHA-256 equal; the plastic fields zero | all arrays equal in all 12 runs; p, ε_p, the plastic energy and dissipation exactly 0 (σ_y = 1e6 E never yields in these runs) | met |
| D2a | cross-check, not an independent reference (an engine of this repository): a quarter plate 8 a × 8 a with a hole of radius a (384 triangles), σ_y = 250 MPa, 10 steps to 2 times first yield, against `galerkin.plasticity3d` on the plane mesh extruded one layer (three tetrahedra per prism, u_z = 0 on both faces) | reaction and p field ≤ 1e-6 relative | reaction 9.9e-10, p 3.8e-7 (42 of 384 triangles yielded, p up to 2.4e-3). The prism is 1e-4 a thick: one layer of tetrahedra is not the plane P1 discretisation, and its gap falls with the thickness squared (elastic reaction 4.5e-4 at 0.2 a, 1.8e-6 at 1e-2 a, 1.8e-8 at 1e-3 a, 6e-9 at 1e-4 a; post hoc, measured before the gate), `plasticity3d` at `relative_tolerance` 1e-11 | met |
| D2b | independent reference: the test's own material-point integration (3D radial return, ε_zz = 0, σ_yy = 0 by a scalar Newton iteration per increment) along a uniaxial plane-strain path to 5 times first yield and elastic unloading to zero stress, against the engine on a two-triangle patch (Gc = 1e12 N/m, AT1: d = 0) | first yield at σ_y/√(1 − ν + ν²) within 1e-10; σ_xx, σ_zz and p at every increment within 1e-8 | no flow at (1 − 1e-10) and flow at (1 + 1e-10) of the closed form; σ_xx 2.4e-15, σ_zz 1.8e-15 (of the peak σ_xx), p 4.8e-16 (of the largest p); d exactly 0 | met |
| D3 | homogeneous bar (plane strain, uniaxial stress, ν = 0.3, k = 0, L = l/2) with plasticity and damage, loading, unloading and reloading, against the uniform state of the same energy (the test's own: the material-point path, which k = 0 makes independent of d, and d = max(d_prev, D(ψ + σ_y p + ½ H p²))); AT1, AT2; σ_y with first yield at 0.5 and 0.8 σ_c | stress ≤ 1e-8 relative; p and d ≤ 1e-8 | stress at most 1.1e-12, p 1.4e-15, d 1.7e-14; the paths reach d = 0.66 (AT2), 0.95 (AT1) and p = 0.013 to 0.036 | met |
| D4 | ductile delay of initiation: the G4 plate (a = 0.3, l/a = 0.05, c = l/4, 49,662 triangles), AT1, no split, σ_y from the plane-strain Irwin zone r_p = (K/σ_y)²/(6π) = a/10 at the brittle onset, H = E/100 | initiation (tip 2 l past a, bisected to 1e-3) strictly later than the brittle engine's; energy balance \|E_el + E_pl + E_frac − E_frac(0) − W\| ≤ 0.02 W before initiation; reported: the delay ratio and the plastic zone at the brittle onset | AT1 (the registered case): σ_y = 33.8 MPa (K = 2.54e7 Pa√m at the brittle onset 0.968 U_c, the G4 value of the [brittle engine](phase_field_fracture2d.md#validation) on the same mesh, scheme and tolerance, not rerun here); initiation at **1.305 U_c**, delay ratio **1.348**; balance at most 2.1e-4 W below it; the plastic zone at the brittle onset reaches 0.054 ahead of the tip along the crack line (1.8 times Irwin's a/10); 39 solves, 549 staggered iterations, 683 s. Also run, AT2 (σ_y = 34.2 MPa, brittle onset 0.966 U_c): no initiation by the criterion up to the search's end at 3.98 U_c (ratio above 4.12), balance at most 4.8e-4 W, the zone 0.073 ahead of the tip; 168 solves, 2,432 iterations, 3,736 s | met (AT1); AT2 not decided (no initiation in the search) |
| D5 | ductile versus brittle failure of a double-edge-notched plate (plane strain, W/b = 6, b = 40 l, a crossed-triangle mesh, l/4 at the notch tips, graded; a quarter by symmetry, 25,908 triangles); limit load P_L = (2/√3)(1 + π/2) σ_y b | before the gate: the same mesh without damage (Gc = 1e12 N/m) reaches P_L within 2 %, else D5 is not decidable; then: ductile branch (P_L < 0.7 brittle peak) peak within 5 % of P_L and the crack runs after it; brittle branch (P_L > 1.5 brittle peak) peak within 5 % of the brittle engine's; AT1 and AT2 | the precheck (perfectly plastic, σ_y = 100 MPa, 240 steps to 60 σ_y H/E′, 739 s): the reaction rises to 0.80 P_L at 7.5 σ_y H/E′, 0.845 at 13, 0.850 at 25, **0.855 P_L** at 60 (still rising by about 1e-5 of P_L per step); P_L is not reached within 2 % | **not decidable** (the precheck misses 2 % by 14.5 %); the branches were not run. Cause, post hoc: P_L does not apply at W/b = 6 (see the notes below) |
| D5a | amendment 3 and 3a (before any run): the same plate at W/b = 12 (30,016 triangles), the references of the same mesh: P_h without damage, P_f with Gc = 1e12 N/m and the notch held, per model, the brittle engine's peak P_b per model on its own path; ductile branch σ_y with P_h/P_b = 0.25 on steps of 0.02 u_p to 2.5 u_p, brittle branch P_h/P_b = 10 (and 2, reported) on the brittle path | ductile: peak within 5 % of P_f and not above it by more than 1e-3, and the reaction below 0.5 P_f by the path's end; brittle: peak within 5 % of P_b | P_f = 0.940 P_h (AT1), 0.903 P_h (AT2); P_b = 6.318e6 (AT1), 6.123e6 N/m (AT2), both at 5.1e-5 m. Ductile: AT1 peak **−4.29 %** of P_f at 0.20 u_p, below 0.5 P_f from 0.74 u_p; AT2 peak **−6.67 %** at 0.16 u_p, below 0.5 P_f from 0.54 u_p (the run stopped there by the early stop registered before it). The reaction falls before the no-damage plateau in both (0.957 and 0.933 P_f): at the peak's displacement the held plate without growth has reached only 0.980 P_f (AT1) and 0.973 P_f (AT2), and the coupled run lies 2.3 % and 4.1 % below that; about 2.7 of AT2's 6.7 points are the plateau not yet reached and 4.1 are damage growth; a ratio below 0.25 would delay the crack; a run with one would be a new registered run and would not replace this miss. Brittle r = 10: AT1 **−0.65 %**, AT2 **−0.29 %**. r = 2: 1.065 P_b (AT1), 0.949 P_b and no through crack at 1.5 u_b (AT2) | ductile AT1 met; the limit load is approached, not reached; ductile AT2: peak **registered, not met**, crack part met; brittle AT1 and AT2 met |
| D5b | the same plate's P_h against the Prandtl P_L (grading fixed before the run) | within 2 % | P_h = **1.0269 P_L** (the last 10 % of the path raised it by 7.1e-4); above P_L, as an upper bound converging from above; a finer grading at the notch tips with its convergence shown is proposed, not run | **registered, not met** |
| D6 | convergence: the load–displacement curve of D4 at c = l/2, l/4, l/8 | the peak reaction converges: successive differences decreasing, ratio ≥ 1.5 | as registered, stopped before its run: the engine refuses c = l/2 on the D4 mesh (right triangles, longest edge √2 c = 0.707 l, above the brittle engine's l/2 `RESOLUTION_LIMIT`). Amendment 2 (post hoc, approved and written before the run): c = l/4, l/8, l/16 on a smaller specimen in units of l, D4's plate with l = 0.06 (l/a = 0.2; 10,184, 33,782 and 120,150 triangles), AT1, σ_y = 34.9 MPa (Irwin a/10 at K_c), H = E/100, s U_c with s = 0.1 to 0.8 by 0.1, then by 0.05. Peak reactions 1.8733e7, 1.8507e7 and 1.8602e7 N/m, all at 0.90 U_c (the crack runs in the step to 0.95 U_c on every mesh); differences 2.26e5 and 0.95e5 N/m, decreasing, ratio **2.37** (the sign changes). The path resolves the peak to 0.05 U_c, so what converges is the reaction at 0.90 U_c, the last step before the run. 11 solves per mesh; 815, 626 and 819 staggered iterations; 176 s, 763 s and 4,833 s | met under amendment 2 (as registered, not decidable) |
| D7 | energy and irreversibility: a notched plate (24 × 24 cells, AT1, l = 1.2 mm, σ_y = 0.35 σ_c), loading, unloading and reloading through a crack | every staggered half-step lowers E (≤ 1e-12 increase); d and p never decrease; the plastic dissipation of every step ≥ 0 | no increase (it would raise); d and p never decrease (smallest step change 0); dissipation ≥ 2.1e-3 J/m per step; d reaches 1 and p 0.21; also in D1, D3 and D4 | met |
| D8 | six injections | each makes a test fail | b(d) = 1 (no coupling; with b′ = 0 in the driving): D3 (stress error 7.6); a(d) applied to the yield stress twice: D3 (the displacement Newton iteration does not converge: the yield radius no longer belongs to E); p allowed to decrease: D7 (no convergence in the first step); the out-of-plane strain dropped: D2b (no convergence); the hardening term left out of the damage driving: D3 (the energy rises in the damage half-step); the flow direction not deviatoric: D2b (σ_xx error 8 %, p 21 %) | met |
| D9 | BLAS and test budget | the CI tests pass on OpenBLAS Haswell, SkylakeX and Haswell with AVX-512 off, one thread; the pull-request selection adds ≤ 60 s; tests over 30 s are slow; no test opens `studies/` or `packages/` | this file's 31 tests pass under each (2026-12-23, one thread); the pull-request selection (29 tests) took 17.8 s (Haswell), 13.8 s (SkylakeX) and 16.5 s (Haswell, AVX-512 off) of wall time; the two D1 runs on the G2b bar (about 60 s each) are marked slow; the brittle engine's 2D tests (103) pass unchanged under each; no test opens `studies/` or `packages/` | met |
| cost | §6: one step of D4 at about 50,000 triangles with and without plasticity | expected 1.2 to 2 times the brittle engine per staggered iteration | 1.91 s against 0.62 s per iteration, **3.1 times** (profiled: 3.2 times; the plastic displacement half-step takes 3.3 Newton factorisations where the brittle one takes one; see [Cost](#cost)) | **registered, not met** |

Ewing and Hill (1967) and Miller's review of limit loads (1988) are where the registration takes P_L from; the
formula above is stated here from the plane-strain Prandtl field of deep sharp notches (applicable for
W/b ≥ exp(π/2)), and the citations' volume and page were not verified for this page.

Post hoc notes:

- D5's precheck, its cause (post hoc, 2026-12-23): the reference, not the engine or the mesh. The quarter plate with
  the fine cell b/n at the notch tips (crossed triangles, σ_y = 100 MPa, H = 0, no damage), the reaction at
  30 σ_y H/E′ over P_L:
  - `galerkin.plasticity3d` on the one-layer prism of D2a agrees with this engine on the precheck geometry (n = 20):
    0.8605 both, at most 3.5e-7 P_L apart along the path. The plasticity of this engine is not the cause.
  - Refining lowers the load, as for an upper bound: 0.861 (n = 20), 0.854 (n = 40), 0.855 (n = 160, the precheck);
    locking would raise it.
  - The notch depth decides: W/b = 8 gives 0.987, W/b = 10, 12 and 24 give 1.0355 (n = 20; W/b = 12 at n = 40:
    1.0195), above P_L and falling towards it with refinement, the Prandtl value. At W/b = 6 a plate twice to eight
    times as tall gives 0.905 (0.898 at n = 40), and clamping the top 0.907. Two engines' upper-bound solutions below
    P_L mean that the limit load of a W/b = 6 plate is below P_L: the Prandtl field does not fit at W/b = 6, against
    the applicability W/b ≥ exp(π/2) taken in the registration. A D5 at W/b = 12 is proposed, not run.
- D4 with AT2 (post hoc): what would decide it. The search met no tip advance of 2 l on the crack rows up to
  3.98 U_c. A decision needs the same chained search continued in steps of 0.02 U_c until the criterion is met, with
  the damage field kept at the last steps, to see whether the damage leaves the crack rows (a kink, or damage spread
  through the plastic zone), which the criterion on those rows cannot see. Cost: the solves took 18 s on average up to
  3 U_c and 31 s from 3 to 4 U_c (19 staggered iterations, up to 155 s), growing; continuing to 8 U_c is about 200
  solves, 2 to 4 hours, with no bound on where the criterion is met. Over two hours, so it is left open.
- The predictor of the displacement solve (the free displacements follow the boundary increment through the tangent
  at the start) was added after registration, when D5's precheck stalled in its first steps: from the previous
  displacement with only the prescribed values moved, the first iterate put the whole increment into one row of
  triangles, and perfectly plastic Newton iterations stalled at α ≈ 1/16. It changes no D1 bit: it is used only when
  moving the prescribed values alone would yield a triangle.

### The band checks of a yielded band

Post hoc (2026-12-24), after independent checks. In a fully broken band b(d) = 0: the yield radius is 0 and the
whole deviator flows into ε_p. The brittle engine's closing, locking and open-crack checks read the elastic strain, so
the contact a pressed band carries is mostly gone from what they read: the loss share falls from 0.33 (the brittle
engine) to about 1e-4 and the contact share to 0.006–0.019, around its limit 0.01, below which the crack counts as
open and is compared with split "none". On the plate below, an edge crack pressed shut carried 275 and 314 kN/m at
factors 2 and 4 (the uncracked plate 458 and 490) and was reported open ("the reaction is too large", 39 %); a
through crack carried 157 and 208 kN/m with no warning at those factors. Reading the total strain in the contact
check does not cure it: it warns of closing on an edge crack opened and partly unloaded (8 µm × 0.5, 1, 0.2: at 0.2).
A first rule (the strain trace over the triangles whose three nodes reach d ≥ 0.99) missed a crack held on one node
row, the usual way to hold one: no triangle there has three broken nodes.

The rule (`pressed_piece` of the ductile body; the brittle body returns nothing, so the brittle engine never uses
it). A piece is a connected set of broken triangles (mean nodal d ≥ 0.9, as the brittle checks); a crack held on one
node row gives the triangles with two nodes on the row. It has flowed when p > 0 over more than half its area
(`FLOWED_SHARE` 0.5). A flowed piece is judged by its net opening from the total strain, which plastic flow does not
enter,

    S = Σ A (n·ε·n) / Σ A |n·ε·n|

over its triangles with a band normal n (the principal direction of the damage-gradient structure tensor within 2 l,
as the brittle checks): pressed shut when S < 0, open when S ≥ 0. A pressed piece warns
`PhaseFieldCrackClosureWarning` (W-CRACK-CLOSING: "has yielded and is pressed shut") and the comparison with split
"none" is not made; an open one is compared with split "none". The contact share is not read for a flowed piece; a
piece that has not flowed (the first step, at most half its area yielded) is judged by it as before, and so is a
piece whose damage does not vary across it (|∇d| l below 0.1 everywhere, `BAND_GRADIENT`; a uniform damage field, as
in D3's homogeneous bar, has no band normal; across the held bands here |∇d| l reaches 0.9 to 1.7). The arrays do not
change (the checks only warn). The closing text of this engine does not advise split "spectral", which it refuses.

The limit check, before the rule was fixed: a 1 × 1 mm plate, 32 × 32 cells unless stated, σ_y = 400 MPa unless
stated, H = 2 GPa, Gc = 1e8 N/m (no growth), AT2, l = 0.1 mm, split "volumetric-deviatoric" unless stated; the
bottom held, the top moved vertically with no sideways motion; damage held at 1 on node rows 16 and 17 (two rows) or
on the middle row (one row); edge: the left half; inner: 0.25 to 0.75 mm; slanted: the nodes within 0.75 h of a line
through the centre. S over the steps of each case; warnings before (the trace rule) → after:

| Case | Top motion × load factors | S | Warnings before → after |
|---|---|---|---|
| two rows: edge, through (32 and 48 cells), inner, pressed; edge pressed and slid 2 µm × the factor; edge, split "none" | −1 µm × 0.5, 1, 2, 4 | −1.00 to −0.98 | closing at all four (unchanged) |
| two rows, slanted edge (slope 0.3); slanted through, slope 0.3; slope 0.6, pressed | −1 µm × 0.5, 1, 2, 4 | −0.94 to −0.89; −0.92 to −0.85; −0.59 to −0.50 | closing at all four (unchanged) |
| one row, edge and through, 32, 48 and 64 cells, σ_y 400 and 250 MPa, pressed | −1 µm × 0.5, 1, 2, 4, 8 | −1.00 to −0.95 | 48 cells, edge: closing at 0.5, 1 and "open" (36 %) at 2, 4, 8 (400 MPa); closing at 0.5 and "open" at 1 to 8 (250 MPa); through, 250 MPa: "open" (203 %) at 8; 32 cells, edge: "open" (39 %) at 8, and no warning at 4 with 250 MPa → closing at every step, none open; 64 cells: closing at every step (unchanged) |
| one row, edge, pressed and slid 2 µm × the factor, 32 and 48 cells | −1 µm × 0.5, 1, 2, 4, 8 | −1.00 to −0.97 | "open" at 8 and no warning at 4 (32 cells), "open" at 4 and 8 (48) → closing at every step |
| pressed then opened: two rows edge, through, slanted; one row through (250 MPa, 32 and 48 cells) | 1 µm × −2, −4, −2, 0, 2, 4(, 8) | pressed −0.99 to −0.89; back at −2: −0.82, −0.82, −0.56, −0.50, −0.06; from 0: +0.62 to +1.00 | at the step back to −2: "open" (8.9 to 29.8 %) → closing; the two-row through crack keeps "open" (29.8 % of a reaction below 1 kN/m) from 0 |
| two rows, edge pulled and unloaded | 8 µm × 0.5, 1, 0.8; 8 µm × 0.5, 1, 0.2, 0 | +0.84 to +0.99 | none (unchanged) |
| two rows, inner pulled and unloaded | 8 µm × 0.5, 1, 0.2, 0 | +0.88 to +1.00 | "open" (6.05 %) at 0.2 and 0 (unchanged) |
| two rows, slanted edge, slope 0.3; slope 0.6, pulled and unloaded | 8 µm × 0.5, 1, 0.2, 0 | +0.70 to +1.00; +0.66 to +0.99 | closing at 0.2 and 0 (by the contact share) → "open" at 0 (10.2 %; 7.7 %) |
| two rows, edge, split "none", pulled and unloaded | 8 µm × 0.5, 1, 0.2, 0 | +0.68 to +0.99 | closing at 0 (by the contact share) → none |
| one row, edge pulled and unloaded, 32 and 48 cells, 400 and 250 MPa | 8 µm × 0.5, 1, 0.4, 0.2, 0 | +0.56 to +1.00 | closing at 0.4, 0.2 and 0 (by the contact share 0.017 to 0.055) → "open" at 0.4 (or 0.2) to 0 (5.9 to 18 %) |

S is −0.50 or below on every crack pressed while loaded (−0.85 or below except the slanted through crack of slope
0.6) and +0.56 or above on every crack opened, unloaded from opening or pushed back into tension: the limit 0 lies in
the gap from −0.50 to +0.56. A crack pressed and then partly unloaded (back from −4 to −2) reads −0.82 to −0.06: its
faces are still nearer than at the start, so a sharp crack there would still touch, while the yielded band carries
almost nothing (16 kN/m against 314 at −4 on the edge crack); it now warns closing. Two variants have no gap: the
trace tr ε in place of n·ε·n (the band is squeezed out sideways, and the share of the trace over all of a piece is
0.50 on a pressed crack and 0.58 on an unloaded one), and the total strain in the contact energy (a false closing on
the unloaded edge crack). The contact-share warnings the rule removes, on cracks pulled and unloaded, all have S of
+0.56 or more: their faces are apart, and the closing they reported came from the residual compression in the
band's elastic strain. So does D7's notched plate (a crack grown from the notch in tension, AT1, split "none"): S is
+1.00 at every step with a crack, and its contact share (0.004 to 9.7) had warned closing from factor 0.5 on; that
warning is gone. The reactions are unchanged. Tests, in the default run:
`test_a_crack_pressed_shut_in_a_yielded_band_warns_closing`, `test_a_crack_held_on_one_node_row_pressed_shut_in_a_yielded_band_warns_closing`
(each fails before its rule), `test_a_crack_pulled_open_and_unloaded_in_a_yielded_band_is_silent` (fails with `adopt`
doing nothing: a false locking warning at 0.8 and 0.2) and `test_the_band_checks_read_the_elastic_strain_of_the_plastic_state`
(fails when the total strain is read in place of the elastic strain).

## Cost

The registered cost check (§6): one step of the D4 plate from zero to 0.9 U_c, with and without plasticity (one thread,
OpenBLAS, Linux, a four-core machine shared with other runs): 1.91 s per staggered iteration against 0.62 s for the
brittle engine, **3.1 times** (registered expectation 1.2 to 2 times). The displacement half-step is a Newton iteration
on the plastic state (several factorisations where the brittle `split="none"` needs one, the tangent changing at
every iteration), with the return map and the tangent assembled per triangle (vectorised).

Where the time goes (cProfile of the same step, `studies/phase_field_ductile2d_gates.py cost --factor 0.9 --profile`,
2026-12-23; the wall times of the shared machine vary between runs: 26.6 s here, 32.4 s in the row below):

| part | ductile (17 staggered iterations, 26.6 s) | brittle (20 iterations, 9.7 s) |
|---|---|---|
| displacement solves: sparse LU factorisation and solve | 59 factorisations (3.3 per displacement half-step), 16.8 s, 63 % | 21 (one per half-step), 5.4 s, 56 % |
| assembly: energy, force and tangent evaluations | 137 evaluations (Newton and line search), 7.0 s, 26 %, of which the return map 0.59 s and the sparse matrix construction 2.1 s | 63, 2.0 s, 21 % |
| damage QP (active set, interior-point start) | 1.7 s, 6 % | 1.7 s, 18 % |
| displacement predictor | 0.25 s, 1 % | – |

Per staggered iteration 1.56 s against 0.49 s (3.2 times). The ratio is the iteration count of the plastic
displacement half-step: 3.3 Newton factorisations where the brittle `split="none"` needs one, each about as costly
(0.28 s against 0.26 s), and about twice as many evaluations; the return map itself is 2 % of the time. A cheaper
half-step would need fewer factorisations per half-step (for example reusing a factorisation across Newton
iterations), not a faster return map.

### Measured runs

| Case | Triangles | Steps (solves) | Staggered iterations | Wall time | Per iteration |
|---|---|---|---|---|---|
| D4 plate (l/a = 0.05), one step to 0.9 U_c, brittle engine | 49,662 | 1 | 20 | 12.3 s | 0.62 s |
| the same, ductile (σ_y = 33.8 MPa, H = E/100) | 49,662 | 1 | 17 | 32.4 s | 1.91 s |
| D4, AT1: the initiation search (0.1 to 1.32 U_c, then bisection) | 49,662 | 39 | 549 | 683 s | 1.24 s |
| D4, AT2: the search to 3.98 U_c (no initiation) | 49,662 | 168 | 2,432 | 3,736 s | 1.54 s |
| D6 (post hoc), the c = l/4 curve to the crack's run, AT1 | 49,662 | 17 | 630 | 1,362 s | 2.16 s |
| D6 under amendment 2, AT1, l/a = 0.2: c = l/4; l/8; l/16 | 10,184; 33,782; 120,150 | 11 each | 815; 626; 819 | 176 s; 763 s; 4,833 s | 0.22 s; 1.22 s; 5.90 s |
| D5 precheck, perfectly plastic, Gc = 1e12 N/m, 240 steps | 25,908 | 1 per 5 steps | 240 | 739 s | 3.1 s |
| D1 on the G2b bar (c = l/4, 200 steps), brittle; ductile with σ_y = 1e6 E | 5,120 | 200 | as the brittle run | 17.6 s; 23.3 s | – |

## Limits

- Small strain, rate independent, linear isotropic hardening only; no kinematic hardening, temperature, finite
  strain, triaxiality-dependent fracture (Gurson, Johnson–Cook), 3D or cyclic fatigue.
- Plane strain only. P1 triangles lock under isochoric flow in plane strain: limit loads come out high on an
  ordinary mesh; use a crossed-triangle mesh (four triangles per quadrilateral) where the plastic flow is
  constrained.
- Inside a fully broken band b(d) → 0: the yield radius vanishes and the triangles flow freely; their p is not a
  material quantity (the warning above leaves them out).
- The band checks in a yielded band: the net-opening rule ([above](#the-band-checks-of-a-yielded-band)) was measured
  on held damage bands of one and two node rows, 32 to 64 cells, and on D7's crack grown in tension; not on a grown
  crack pressed shut. Grown cracks that were pressed after growing were tried in six runs by an independent check
  (straight cracks only): a plate seeded with one node row on its left half, pulled to 8 µm, then to 4, 0, −2, −4
  and −8 µm, with three material sets (Gc 3,000 N/m with a yield stress of 1,500 MPa, 2,700 N/m with 1,200 MPa,
  10,000 N/m with 400 MPa) and both splits. The closing warning came at −2, −4 and −8 µm in all six runs and never
  at 4 µm; at 0 the volumetric–deviatoric runs read open, closing and open, and split "none" closing; both can be
  right there. S is one number per
  piece: a crack closed over part of its length and open over more reads open, and is compared with split "none".
  A crack pressed and then partly unloaded warns closing (its faces are still nearer than at the start) although the
  band carries almost nothing. A piece that has not flowed is judged by the contact share, as in the brittle engine.
- The plastic state is per triangle (one point); its accuracy is that of constant-strain triangles.
- A stationary point of E, reached by alternate minimisation, as the brittle engine; the same limits on load
  steps, resolution and iteration counts near a crack's onset apply.
