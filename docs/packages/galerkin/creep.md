# Garofalo creep at a material point (first step, private)

[한국어](../../locales/ko/pages/packages/galerkin/creep.md)

`galerkin._creep` is the first step of material nonlinearity in galerkin: a
small-strain, isotropic, steady-state creep law with a backward Euler material-point
update and its consistent tangent. It is **private**: no public solver calls it yet,
and it may change without notice. The physmat registry already holds the names of
its constants (`creep_coefficient`, `creep_stress_scale`, `creep_stress_exponent`,
`activation_energy`). Below, [Anand viscoplasticity](#anand-viscoplasticity-galerkin_anand-private)
adds a second law, and [3D creep](#3d-creep-on-linear-tetrahedra-galerkin_creep3d-private)
joins both to linear tetrahedra.

> **Bent parts are far too stiff here unless the cells are small in both directions.** [3D creep](#3d-creep-on-linear-tetrahedra-galerkin_creep3d-private) uses linear tetrahedra only. A clamped bar ten times as
> long as thick deflects about `1/(1 + 2.4 h^1.7 + 1.15 l^2)` of beam theory, with `h` the cell size through the thickness and `l` along the bar, both over
> the thickness (fitted to 32 meshes, within 0.03). Measured:
>
> | cells through the thickness | cells t/8 long | t/4 | t/2 | t | 5 t |
> |---|---|---|---|---|---|
> | 1 | 0.29 | 0.29 | 0.27 | 0.22 | 0.04 |
> | 2 | 0.59 | 0.57 | 0.50 | 0.35 | 0.04 |
> | 4 | 0.82 | 0.79 | 0.67 | 0.43 | 0.04 |
> | 8 | 0.92 | 0.88 | 0.74 | 0.45 | 0.04 |
>
> Use at least 8 cells through the thickness, no longer than a quarter of it (about 12 % remains), and compare two meshes.
> `CreepLayerWarning` names the part, its cells and the deflection to expect below 0.86; it does not change the result. It judges every connected
> body that bends and is at least twice as long as thick (shorter ones deflect mostly in shear), measured along the normals of its own
> faces, so a turned part counts too. In a bonded stack the whole is judged, and by itself only the layer that holds at least 80 % of the sum of E t³, so a
> film of one cell on a well-meshed substrate is rightly silent. A part that is not one straight bar or plate, a ring or
> a bracket, is reported without numbers when it bends across its smallest extent, and not judged when it bends in its own
> plane. Not judged either: a stiff layer between softer ones that holds less than that share. Uniform stretching and shear
> are not affected.

## Constitutive law

Small strain, isotropic, SI units:

- total strain ε = ε_el + ε_cr + ε_th, where ε_th = α_th (T − T_ref) I;
- stress σ = λ tr(ε_el) I + 2G ε_el, with constant E and ν;
- creep flow dε_cr/dt = (3/2) ε̇(q, T) s/q, where s = dev σ and q = √(3/2 s:s) is the von Mises stress;
- Garofalo rate ε̇(q, T) = A [sinh(α q)]^n exp(−Q/(R T)).

| Symbol | Field | Unit | Range |
|---|---|---|---|
| A | `coefficient` | 1/s | > 0 |
| α | `stress_scale` | 1/Pa | > 0 |
| n | `exponent` | 1 | ≥ 1 |
| Q | `activation_energy` | J/mol | ≥ 0 |
| R | `GAS_CONSTANT` | J/(mol K) | 8.314462618 |
| T | temperature | K | > 0 |

Creep is deviatoric, so ε_cr stays traceless. Requiring n ≥ 1 keeps the rate convex
in q and its slope finite at q = 0. The rate is evaluated in logarithms, so sinh
does not overflow. Literature tables usually give α in 1/MPa: divide by 10⁶ to get 1/Pa.

The temperature history is prescribed. Each step evaluates the rate at the
end-of-step temperature, and each element of a P1 mesh takes the mean of its four
nodal temperatures.

## Update and tangent

The update is a backward Euler radial return. The trial deviator s_tr = 2G
dev(ε − ε_cr,old − ε_th) keeps its direction. The equivalent stress q solves
q + 3G Δt ε̇(q) = q_tr on [0, q_tr], using Newton from an upper bound with a
bisection guard. The equivalent creep increment is Δp = Δt ε̇(q).

The consistent tangent, in Mandel notation (orthonormal 6-vectors
[xx, yy, zz, √2 yz, √2 xz, √2 xy]), is

C = K 1⊗1 + 2G [ r P_dev + (h − r) N⊗N ], where r = q/q_tr, h = 1/(1 + 3G Δt ε̇′(q)) and N = s_tr/|s_tr|.

With `creep=None` the point is linear thermoelastic and returns the elastic stiffness.

## Outputs

Per step the update returns the stress, the creep strain, the equivalent stress q,
the equivalent creep increment Δp and the creep dissipation density q Δp (J/m³).
The histories (`integrate_strain_history`, `integrate_stress_history`) accumulate
p and the dissipation density. The module computes strains and energy densities
only. It does **not** compute a fatigue life: a life model and its constants are
a separate, unvalidated choice.

`solve_step_p1` runs one load step on linear tetrahedra by full Newton with the
consistent tangent. It is test-grade and has its own assembly. Without
convergence it raises `CreepConvergenceError`, which carries `reason`,
`history` (the residual norms) and a read-only copy of the state where it stopped,
`last_displacement`. It follows the shape of `JouleConvergenceError`. The scalar
return mapping (`last_equivalent_stress`) and the stress-control iteration
(`last_strain`) raise the same error.

## Validation

`tests/galerkin/test_creep.py` checks the following. The tolerances were
registered before the code was written.

| Check | Reference | Threshold |
|---|---|---|
| Uniaxial creep at constant stress | ε_xx = σ/E + α_th ΔT + ε̇(σ) t (exact for backward Euler) | ≤ 1e-12 relative |
| Stress relaxation at held strain, n = 1 | tanh(αq/2) = tanh(αq₀/2) exp(−3G A′ α t) | ≤ 1e-4 at the finest step; order 1 ± 0.05 over four halvings |
| Stress relaxation, n = 6 | t(q) = ∫ dq / (3G ε̇) by adaptive quadrature (relative 1e-13) | as above |
| Two triangle-wave cycles of strain and temperature | separate Radau solve of the creep-strain ODE, rtol 1e-12, split at the kinks | ≤ 1e-3 at the finest step; order 1 ± 0.05 |
| Proportional multiaxial stress | uniaxial history at equal von Mises stress; flow direction (3/2) s/q | ≤ 1e-12 relative |
| Consistent tangent | central differences, best step size (the test prints the sweep) | ≤ 1e-7 relative (Frobenius), Δt = 1e-6, 10 and 1e7 s |
| Dissipation density | every step, cycle and relaxation histories | ≥ 0 and nondecreasing |
| Units of the published table | NIST Eq. 38 in 1/MPa and kJ/mol against the SI constants used; the rate in both unit sets | equal; ≤ 1e-13 relative |
| Global Newton (one tetrahedron; six-tetrahedron cube below) | observed order of the residual | last two orders ≥ 1.8 |
| No creep, material point | λ tr(ε_el) I + 2G ε_el | bit-identical |
| No creep, P1 step on a 2×2×2 box | `solve_thermoelasticity_3d` | ≤ 1e-12 relative |
| Refusals | negative or zero constants, n < 1, T ≤ 0, Δt ≤ 0, text, complex, bool, NaN/inf, PyTorch arrays | named exception |

Two changes were made after results were seen, and are recorded as such. The
relaxation sweep starts at 800 steps: the pre-registration fixed no step count, and
a start at 400 steps gave a finest error of 1.096e-4, above the threshold. The
exponent range was narrowed from n > 0 to n ≥ 1, the stricter of the two.

**Global Newton on the six-tetrahedron cube: registered, not met.** One step (Δt = 600 s)
gives residuals 226, 4.52, 1.81e-2, 2.82e-5 and 3.74e-11 N, so the last two observed orders are
1.17 and 2.09 against ≥ 1.8: 1.17 < 1.8. The case is measured and reported, not asserted, and the
criterion is unchanged. After the result was seen, the assembled tangent was compared with central
differences of the residual and agreed to 3.9e-11 relative, which points to a pre-asymptotic
iterate. That diagnosis does not replace the criterion.

## Material constants

The tests use the bulk SAC fit of the [NIST solder database (Clech), Eq. 38][nist]:
A = 7.925×10⁵ 1/s, α = 0.0356 1/MPa, n = 6, Q = 67.9 kJ/mol. The fit covers
Sn 95.5–96.5, Ag 2.5–3.9 and Cu 0.5–0.8 (SAC305 included). It rests on 37 points
from ten bulk tensile datasets, at −55 to 150 °C and 2–100 MPa, with a scatter
band of a factor of √10 either side. The tests' elastic constants (E = 50 GPa,
ν = 0.35, α_th = 22×10⁻⁶ 1/K) are illustrative round numbers, not material data.

Other constant sets for SAC alloys circulate in the literature, often
copied between papers with inconsistent attribution, stress measures (uniaxial or
shear) and units of α. They are not reproduced here. Before using any set, check its
original table, its stress measure and the units of α and Q.

## Anand viscoplasticity (`galerkin._anand`, private)

The same elastic part, thermal strain and radial return carry Anand's law with one
internal variable, the deformation resistance s (Pa):

- dp/dt = A′ [sinh(ξ q / s)]^(1/m), where A′ = A exp(−Q/(R T)), with flow (3/2) dp/dt s_dev/q;
- ds/dt = h0 |1 − s/s*|^a sign(1 − s/s*) dp/dt, where s* = ŝ (dp/dt / A′)^N.

The ranges are A > 0 (1/s), Q ≥ 0 (J/mol), ξ > 0, 0 < m ≤ 1, h0 ≥ 0 (Pa),
a ≥ 1, ŝ > 0 (Pa), N ≥ 0 and s0 > 0 (Pa). For a < 1 the slope of the resistance
law is infinite at s = s*, so those values are refused.

Each backward Euler step solves for (q, s) together by a damped 2×2 Newton, with
q in (0, q_tr] and s > 0. The consistent tangent has the Garofalo form, with h
taken from the 2×2 linearization. Non-convergence raises `CreepConvergenceError`,
which carries `last_iterate` = (q, s). `integrate_history` drives mixed strain and
stress control. With h0 = 0 the resistance stays s0, and the law is Garofalo's
with α = ξ/s0 and n = 1/m.

The tests use synthetic constants only. No published Anand set for a solder has
been checked against its original table, so none is given here.

Criteria A1–A10 were registered before the code. `tests/galerkin/test_creep_anand.py`
checks them:

| Check | Reference | Threshold | Result |
|---|---|---|---|
| A1 (i) steady saturation, Δt = 1, 2, 4 s, a = 1 | σ* = (s*/ξ) asinh((ε̇/A′)^m), s* = ŝ (ε̇/A′)^N | ≤ 1e-10 | met |
| A1 (ii) transient stress | Radau on a separate uniaxial ODE | order 1 ± 0.05, ≤ 1e-3 | met |
| A2 (i) resistance recursion, a = 1 and 1.4 | discrete closed form; 50-digit mpmath roots | ≤ 1e-10 | met |
| A2 (ii) resistance at p = 0.02 | continuous closed form | order 1 ± 0.05, ≤ 1e-6 | met |
| A3 two cycles of strain and temperature | Radau, split at the kinks | order 1 ± 0.05, ≤ 1e-3 | **registered, not met**: orders 0.78, 0.87, 0.92, 0.95 outside 1 ± 0.05; finest 9.70e-5 meets 1e-3 |
| A4 proportional multiaxial | uniaxial at equal q | ≤ 1e-12 | met |
| A5 consistent tangent | central differences (the sweep is printed) | ≤ 1e-7 | met (about 1e-11) |
| A6 h0 = 0 | `_creep` Garofalo with α = ξ/s0, n = 1/m | ≤ 1e-12 | met |
| A7 dissipation, resistance | — | ≥ 0 and nondecreasing; s > 0 | met |
| A8, A10 refusals; forced non-convergence | — | named exceptions | met |

A1 (i) uses a = 1 because with a > 1 the resistance approaches s* only
algebraically, as s* − s ~ p^(−1/(a−1)).

Three test settings were changed after results were seen:

- The prescribed axial strain of A1 now starts at free expansion. The first run
  started from zero strain at 348 K, a −55 MPa jump at t = 0 that hid the order.
- The A3 cycle now starts stress-free: 4e-3 of strain at T_ref + 100 K.
- A2 (ii) now starts at 12 800 steps. At 400 steps the finest error was 2.2e-5,
  with the order already 1.

A3 is registered, not met; it is measured and reported, not asserted, and the criterion is
unchanged. Its orders rise toward 1 with refinement, which
points to a pre-asymptotic range, but that diagnosis does not replace the criterion.

## 3D creep on linear tetrahedra (`galerkin._creep3d`, private)

`solve_creep_history_3d` joins the Garofalo and Anand points to a `Mesh3D` of linear
tetrahedra. It is private, and it changes no elastic-solver file: from `_elasticity3d`
it only reads `element_geometry` and `applied_load`.

- **State.** Each element keeps one state, because P1 strain is constant, and takes
  the mean of its four nodal temperatures. The temperature history is prescribed
  per node and instant.
- **Equilibrium.** Each step solves equilibrium by full Newton with the consistent
  tangent and a sparse direct solve. A step converges when the residual norm on the
  unknowns is ≤ 1e-10 times the norm of the internal force (`relative_tolerance`), or
  ≤ 16 eps · max(‖r₀‖, ‖f_ε‖). Here r₀ is the residual at the step's first iteration
  and f_ε = Σ Bᵀ C ε V is the internal force of the total strain through the elastic
  stiffness. The second test is a rounding floor. The rounding in the internal force
  Bᵀ C (ε − ε_th − ε_in) V scales with ‖C ε‖, which does not vanish at a stress-free
  state. At a stress-free solution, for example a bar whose prescribed end follows its
  free thermal expansion, the internal force is itself rounding noise, so the relative
  test cannot be met. Without the floor such a step stopped only if rounding happened
  to give an exact zero residual: it did on Linux with OpenBLAS but not on macOS with
  Accelerate, where the step ran to `max_iterations`.
  The floor can also end a step earlier than the relative test when
  `relative_tolerance` is set below rounding. The B5 check asks for 1e-14: the floor
  ends 4 of its 5 steps. The result changes by 9.9e-16 relative in displacement and
  3.5e-15 in stress, within B5's 1e-12. ‖f_ε‖ counts up to the largest of its values
  for the strains known at the start of the step: those of the last step, those with the
  new prescribed displacements, and the thermal ones. Without that bound a diverging
  iteration passed by its own size and returned inelastic strains of 1e12. A step
  that meets neither test within `max_iterations` is solved once more, each correction
  halved until it lowers the residual, in up to three times as many iterations. If that
  fails too, it raises `CreepConvergenceError` with `last_displacement`; with a strain above
  10 %, as under a force that creeps the body without bound, the message says so. A history that
  converges past that strain gets one `CreepStrainWarning` with the instant; the result does not change. There is no
  automatic step cutting. Of 48 random blocks strained by 0.1 to 0.9 %, seven had steps
  that needed the second solve; their stress and dissipation are within 1.9 % of those
  with 8 times as many steps, and the other 41 are the same bit for bit.
- **Constraints.** Prescribed displacement components take a value per instant.
  `tied` groups share one unknown for one Cartesian component. This keeps a face
  plane, and the face's equation is a zero resultant.
- **Loads.** Body force and traction are scaled per instant.
- **Not supported.** Bonds, interfaces, quadratic elements and region tables are
  not supported. The material points run as one elementwise batch, and a single
  point runs through the same path.

Criteria B1–B7 were registered before the code, with meshes, step counts and the
slow mark fixed in advance. `tests/galerkin/test_creep3d.py` checks them;
`tests/galerkin/creep3d_cylinder_cases.py` holds the B2 cylinder runs, which assert nothing. Criteria marked "registered, not met" are
measured and reported, not asserted, and stay as registered:

| Check | Reference | Threshold | Result |
|---|---|---|---|
| B1 bar under uniaxial stress, 12 tetrahedra, both laws | material-point history; Garofalo closed form under constant traction | ≤ 1e-10 | met |
| B2 (a) elastic 1D reference | Timoshenko, generalized plane strain | ≤ 1e-8 | **registered, not met**: 3.3e-6 > 1e-8 (diagnosis after the result: the P2 reference error is O(h²), so 1e-8 was out of reach at 400 elements) |
| B2 1D reference, 200 vs 400 elements | — | ≤ 1e-6 | **registered, not met**: 2.5e-5 (Garofalo), 7.1e-5 (Anand) > 1e-6 |
| B2 (b) quarter cylinder, nr = 8, 16, 32, thermal cycling | 1D axisymmetric reference on the same time grid | order ≥ 0.9, ≤ 2e-2 at nr = 32 | **registered, not met**: 0.239, 0.155, 0.0908 (orders 0.62, 0.77) Garofalo; 0.596, 0.420, 0.275 (orders 0.51, 0.61) Anand |
| B3 (a) assembled tangent, 96 tetrahedra | central differences of the internal force | ≤ 1e-8 | met (both laws) |
| B3 (b, c) global Newton | last observed order; e_{k+1}/e_k² | ≥ 1.8; ≤ 1e3 | Garofalo met; **Anand registered, not met**: last order 1.783 < 1.8 |
| B4 step halving, bar and block | self-convergence of displacements | order 1 ± 0.05 | met (both laws) |
| B5 no creep | `solve_thermoelasticity_3d` at 5 instants; batch vs single points | ≤ 1e-12; bit-identical | met |
| B6 refusals; forced non-convergence | — | named exceptions | met |
| B7 dissipation; energy balance under halving | work − elastic energy − dissipation | ≥ 0 and nondecreasing; order 1 ± 0.1 | dissipation met; **order registered, not met**: 1.79, 1.42, 1.31, 1.20 (Garofalo), 1.12, 1.19, 1.31, 1.37 (Anand) |

The B2 reference is a separate 1D code with P2 radial elements and Newton on
(u_r, ε_zz). Its independence is limited, because it calls the same material-point
update. That update's integration is checked independently by the point tests.

Diagnosis after the B2(b) result, which does not replace the criterion: without
creep, the 3D elastic solution on the same meshes differs from Timoshenko's by
6.0e-2 / 3.6e-2 (σ_zz) and 1.02e-1 / 5.5e-2 (hoop) at nr = 8 / 16, orders 0.75 and
0.88. So the P1 discretization on these meshes, not the creep coupling, sets the
slow pre-asymptotic rate.

The criteria not met keep their registered thresholds; they are measured and reported, not asserted.

Two test settings were fixed before any judged result. The B5 supports were
refused for rigid modes, and the 1D reference Newton now stops on a correction at
rounding level. One implementation fix was also needed: the equivalent-stress
Newton could cycle between neighbouring floats, so it now stops within 16 eps.

### Causes of three B misses (study after the results)

A study registered after these results, before its own experiments, looked for the cause of three misses
above whose cause was not recorded. `studies/creep3d_unmet_causes.py` reruns it. Each experiment decides a
cause only when its predicted signature appears and the competing one does not. The verdicts and
thresholds above are unchanged. Measurements on Linux, one OpenBLAS thread, Haswell and SkylakeX kernels:
both give the same verdicts and, except where stated, the same digits.

**B2, the 1D reference at 200 against 400 elements: consistent with a limit of the reference, not formally confirmed.**
- The reference itself converges at order 2 in the compared stress. Successive differences at
  100/200/400/800/1600 elements are:
  - Garofalo: 1.01e-4, 2.51e-5, 6.39e-6, 1.59e-6 (orders 2.02, 1.97, 2.01);
  - Anand: 2.83e-4, 7.08e-5, 1.77e-5 (orders 2.00, 2.00);
  - elastic B2 (a) case: 4.06e-5, 1.02e-5, 2.54e-6, 6.33e-7.
- Four times the 400-against-800 difference predicts the registered 200-against-400 difference within
  2 % for all three laws.
- 1e-6 between two halvings needs about 800 elements without creep and more than 1600 with it. At 400
  elements the threshold is below the reference's own discretization error.
- The reference's Newton did not converge for Anand at 1600 elements (Haswell) and 800 (SkylakeX), so the
  Anand sequence stops there.
- An exactness check: with a temperature linear in r (exact u_r quadratic, which P2 represents), the
  reference at 100, 200 and 400 elements agrees to 1.74e-12 and 2.95e-12 (Haswell), 1.22e-12 and
  4.93e-13 (SkylakeX). That check's registered bound, ≤ 1e-12, is registered, not met, by up to a factor of 3
  at rounding level. Its values change with the BLAS kernel.
- Post hoc, with its rule fixed before the run: against the exact stress of that temperature, the reference
  is within 1.22e-12, 2.95e-12 and 3.2e-13 to 5.3e-13 at 100, 200 and 400 elements (Haswell; the last varies
  between runs) and 1.22e-12, 2.01e-13 and 5.63e-13 (SkylakeX). The rule needed the error to grow with the
  element count, and it does not, so the miss is not attributed by it.
- So the measured order and the Richardson prediction agree with the 200-against-400 difference, but with
  the exactness check missed, the cause is not formally confirmed by the study's own rule.

**B3 (b), the Anand Newton order 1.783: cause not established.**
- Ruled out: the tangent (B3 (a), central differences within 1e-8). Also the material-point stopping
  tolerance: scaling it from 2 eps to 1e-10 relative leaves every residual and order unchanged.
- Observed: along the iteration the orders rise 0.68, 1.20, 1.78, 1.98. The last of these uses a residual
  at 2.2e-15 of the first, below the 1e-13 cut of the criterion.
- Larger load steps raise the last order above the cut to 1.798, 1.832 and 1.863 (stretch increment ×2,
  ×4, ×8).
- The quadratic constants e_{k+1}/e_k² (70, 168, then 197 at the rounding floor) do not settle above the
  cut. So the registered signature of a pre-asymptotic range did not appear.

**B7, the energy-balance order: the backward-Euler energy defect, in its pre-asymptotic range for Garofalo.**
- The original measurement judges the balance accumulated over the history at the last instant. The
  registered text words it per step. Both readings were measured.
- Per step, the residual of the balance is −½ Δσ:Δε_c V, the energy defect of backward Euler, within
  8.2e-11 of the largest step residual.
- Garofalo: halving further gives orders 1.113 and 1.061. A fit c₁ Δt + c₂ Δt² to the five finest levels
  predicts every measured order's excess over 1 within 19 %.
- Anand: the orders peak at 1.37 and fall to 1.216 and 1.126. The two-term fit does not describe them
  (excess ratios 0.54 to 5.6), so for Anand the cause of the order pattern is not established. The
  per-step identity rules out an accounting error.
- Per step, max |r_n| / ΔW_n falls at orders 0.94, 1.07, 1.00 and 1.01 for Garofalo, and 0.84 and 0.99
  at the two finest levels for Anand.

### Why B2(b) converges slowly (registered study C1–C3)

A separate study was registered before its results to answer one question. Is the
slow B2(b) rate the pre-asymptotic range of P1's first-order stress convergence, or a
difference between the compared models? The analysis before the results found that,
with the B2 supports, Timoshenko's field is an exact 3D solution. Only the polygonal
face and the element-mean temperature differ, and both are O(h²) effects.
`tests/galerkin/test_creep3d_b2_cause.py` checks it; C3 is registered, not met (measured and reported, not
asserted):

| Check | Threshold | Result |
|---|---|---|
| C1 (a) P1 elastic cylinder, nr = 8–64 | stress order ≥ 0.9, displacement order ≥ 1.8 at 32 → 64 | met: stress 0.88, 0.92, 0.96; displacement 2.16 |
| C1 (b) P2 elastic cylinder, nr = 8–32 | stress order ≥ 1.8 at 16 → 32 | met: 2.03, 2.01 |
| C2 (a) P2 Saint-Venant pure bending, nr = 8 | ≤ 1e-9 | met: 3.7e-15 |
| C2 (b) P1 pure bending, nr = 8–32 | order 1 ± 0.1 at 16 → 32 | met: 1.00, 1.00 |
| C3 B2 with Garofalo, nr = 8–64 | order ≥ 0.9 at 32 → 64 | **registered, not met**: errors 0.239, 0.155, 0.0908, 0.0492; orders 0.62, 0.77, 0.885 |

By the reading registered with the criteria, C1 (a) and (b) both met means the cause
is (i): P1's pre-asymptotic range, not a model difference. C3 stays registered, not met.
Observation after the result, which does not replace the criterion: C3's orders
rise toward 1 (0.62, 0.77, 0.885). The half cylinder of C2 is the half x ≥ 0
(−90 to 90°). The registration's "0–180°, symmetry x = 0" was inconsistent and was
corrected before the results; the two are equivalent by a rotation.

A public entry point, with registry names and a units-scan entry, is the next
piece. So are region tables, bonds and interfaces, and P2.

## Registered, not met (summary)

Each criterion below was registered before its results and is not met. It is measured and
reported here with its number, and it is not asserted by any test; the thresholds are unchanged.

| Criterion | Registered | Measured |
|---|---|---|
| 6, global Newton on the six-tetrahedron cube (Garofalo) | last two observed orders ≥ 1.8 | 1.17, 2.09 (1.17 < 1.8) |
| A3, Anand, two cycles against Radau | order 1 ± 0.05 | 0.78, 0.87, 0.92, 0.95 |
| B2 (a), elastic 1D reference against Timoshenko | ≤ 1e-8 | 3.3e-6 |
| B2, 1D reference, 200 against 400 elements | ≤ 1e-6 | 2.5e-5 (Garofalo), 7.1e-5 (Anand) |
| B2 (b), 3D cylinder, nr = 8, 16, 32 | order ≥ 0.9, ≤ 2e-2 at nr = 32 | 0.239, 0.155, 0.0908, orders 0.62, 0.77 (Garofalo); 0.596, 0.420, 0.275, orders 0.51, 0.61 (Anand) |
| B3 (b), global Newton, Anand | last observed order ≥ 1.8 | 1.783 |
| B7, energy balance under halving | order 1 ± 0.1 | 1.79, 1.42, 1.31, 1.20 (Garofalo); 1.12, 1.19, 1.31, 1.37 (Anand) |
| C3, B2 with Garofalo to nr = 64 | order ≥ 0.9 at 32 → 64 | 0.62, 0.77, 0.885 |
| Study after the results: the 1D reference with a temperature linear in r, 100/200/400 elements | ≤ 1e-12 | 1.74e-12, 2.95e-12 (Haswell); 1.22e-12, 4.93e-13 (SkylakeX) |

## Limits

- The model covers small strain only, with isotropic elasticity that does not
  depend on temperature.
- It covers steady-state (secondary) creep only. It has no primary creep, no
  hardening other than Anand's resistance, and no damage.
- Backward Euler is first order in time. Accuracy follows the step, as the
  relaxation and cycle tests show.
- Linear tetrahedra only in 3D: bent parts need at least 8 cells through their thickness, no longer than a quarter of it (top of the page).
- Each element's temperature is its nodal mean.

[nist]: https://www.metallurgy.nist.gov/solder/clech/Sn-Ag-Cu_SACAnalysis.htm
