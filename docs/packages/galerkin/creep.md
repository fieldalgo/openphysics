# Garofalo creep at a material point (first step, private)

[한국어](../../locales/ko/pages/packages/galerkin/creep.md)

`galerkin._creep` is the first step of material nonlinearity in galerkin: a
small-strain, isotropic, steady-state creep law with a backward Euler material-point
update and its consistent tangent. It is **private**. No public solver calls it yet,
its names are not part of the units registry, and it may change without notice.
The [connection design](#connection-to-the-3d-elastic-solver-not-done) below
describes how it would join the 3D elastic solver.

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
| Global Newton (one tetrahedron) | observed order of the residual | last two orders ≥ 1.8 |
| No creep, material point | λ tr(ε_el) I + 2G ε_el | bit-identical |
| No creep, P1 step on a 2×2×2 box | `solve_thermoelasticity_3d` | ≤ 1e-12 relative |
| Refusals | negative or zero constants, n < 1, T ≤ 0, Δt ≤ 0, text, complex, bool, NaN/inf, PyTorch arrays | named exception |

The relaxation sweep starts at 800 steps. The pre-registration did not fix a step
count, and at 400 steps the finest error was 1.096e-4, above the threshold.

On the six-tetrahedron cube, the global Newton residuals for one step (Δt = 600 s)
are 226, 4.52, 1.81e-2, 2.82e-5 and 3.74e-11 N. The registered criterion, the last
two observed orders ≥ 1.8, gives 1.17 and 2.09. The assembled tangent agrees with
central differences of the residual to 3.9e-11 relative, so the 1.17 comes from
the pre-asymptotic iterate. Registered, not met: 1.17 < 1.8 (2.09 meets it); the
cube case is measured and reported, not asserted, and the criterion is unchanged.

## Material constants

The tests use the bulk SAC fit of the [NIST solder database (Clech), Eq. 38][nist]:
A = 7.925×10⁵ 1/s, α = 0.0356 1/MPa, n = 6, Q = 67.9 kJ/mol. The fit covers
Sn 95.5–96.5, Ag 2.5–3.9 and Cu 0.5–0.8 (SAC305 included). It rests on 37 points
from ten bulk tensile datasets, at −55 to 150 °C and 2–100 MPa, with a scatter
band of a factor of √10 either side. The tests' elastic constants (E = 50 GPa,
ν = 0.35, α_th = 22×10⁻⁶ 1/K) are illustrative round numbers, not material data.

Other sets are often quoted. A primary source was checked only for the Sandia report:

- Vianco, Rejent, Kilgo and Martin, [SAND2006-7358C][sandia]: bulk compression
  fits for Sn-4.3Ag-0.2Cu, Sn-3.9Ag-0.6Cu (A = 4.41×10⁵ 1/s, α = 0.0050 1/MPa,
  n = 4.18 ± 0.63, Q = 45 ± 7 kJ/mol) and Sn-3.8Ag-0.7Cu. The ± values are 63 %
  confidence intervals.
- Schubert et al., ECTC 2003 (doi:10.1109/ECTC.2003.1216343), Pang et al., ECTC 2004,
  and a "SAC305" set credited to Vianco (ASM, 2005) appear only in citing papers.
  The originals were not read, so those values are not used here.

Citing papers disagree on attribution. One set credited to Lau (2003) equals
the Sandia Sn-3.9Ag-0.6Cu fit. A "65.3 kJ/mol" attributed to Wiese (2001) appears
to be Pang's Q/R = 6524.7 K misread; that Q/R is about 54.2 kJ/mol. Some papers
fit shear stress rather than uniaxial stress. Check the stress measure and the
units of α before using any set.

## Connection to the 3D elastic solver (not done)

This step does not change `_elasticity3d.py` or `elasticity3d.py`. A later
connection would do the following:

1. Add a public quasistatic history entry point, for example in
   `transient_thermoelasticity3d`, that takes a `creep` law per region beside E, ν
   and α_th. Its names go through the physmat units registry.
2. Keep one creep strain (T, 6) per element for P1, or per Gauss point for P2.
   Assemble the internal force and the consistent tangent each Newton iteration
   through the existing element loops, bonds and interfaces. The linear solve reuses
   the sparse factorization path with the tangent in place of the elastic stiffness.
3. Report the residual history and raise the shared named non-convergence error.
   Align its fields and criteria with the radiation Newton solver.
4. Return the creep strain, the equivalent creep strain and the dissipation density
   per element beside the existing strain and stress.

## Limits

- The model covers small strain only, with isotropic elasticity that does not
  depend on temperature.
- It covers steady-state (secondary) creep only. It has no primary creep, no
  hardening and no damage, and Anand's model is not implemented.
- Backward Euler is first order in time. Accuracy follows the step, as the
  relaxation and cycle tests show.
- Each element's temperature is its nodal mean.

[nist]: https://www.metallurgy.nist.gov/solder/clech/Sn-Ag-Cu_SACAnalysis.htm
[sandia]: https://www.osti.gov/servlets/purl/1264073
