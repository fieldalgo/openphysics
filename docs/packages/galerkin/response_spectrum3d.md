# Response spectrum analysis of a supported 3D solid

[한국어](../../locales/ko/pages/packages/galerkin/response_spectrum3d.md)

Use `galerkin.response_spectrum3d.solve_response_spectrum_3d` to estimate the peak response of a solid
when its supports are shaken by an earthquake or a shock that is given as a design response spectrum. The
lowest modes of the solid each respond with the spectrum value at their natural frequency. The modal peaks
of displacement, stress, support reaction and base shear are then combined by SRSS or CQC. The function
also reports each mode's effective mass and the share of the total mass the modes capture. An optional
missing-mass correction adds the mass the modes leave out.

```python
import numpy as np
from galerkin.mesh3d import box_mesh
from galerkin.response_spectrum3d import DesignSpectrum, solve_response_spectrum_3d

mesh = box_mesh(1.0, 0.05, 0.1, 40, 4, 8)                       # a steel cantilever, m
fixed = {(int(node), axis): 0.0 for node in mesh.boundary["x0"] for axis in range(3)}
spectrum = DesignSpectrum(modal_damping_ratio=0.05,             # the damping of the spectrum
                          period=[0.0005, 0.03, 0.1, 0.5, 4.0],  # s
                          spectral_acceleration=[3.0, 3.0, 7.5, 7.5, 0.9])   # m/s^2
result = solve_response_spectrum_3d(
    mesh, youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7800.0, prescribed_displacement=fixed,
    excitation_direction=[0.0, 1.0, 0.0], spectrum=spectrum, mode_count=8, combination="cqc",
    zero_period_acceleration=3.0)
print(result.cumulative_effective_mass_ratio[-1])               # mass captured by the 8 modes
print(np.abs(result.displacement).max(), result.base_shear)     # m, N
```

All inputs are SI numbers. The spectrum values above are for illustration only.

Four-node tetrahedra are too stiff for a slender or thin solid: with fewer than 6 across the thickness, deflections come out
too small and frequencies too high, and the solver [warns](slender_solid3d.md).

## Design spectrum

`DesignSpectrum(*, modal_damping_ratio, frequency=None, period=None, spectral_acceleration=None,
spectral_displacement=None)` holds one spectrum:

- Give exactly one abscissa: `frequency` (Hz) or `period` (s). It needs at least two strictly increasing,
  positive breakpoints.
- Give exactly one ordinate of the same length: the pseudo-acceleration Sa (m/s²) or the spectral
  displacement Sd (m), positive. They are related by Sa = ω² Sd.
- Between breakpoints the ordinate is a straight line on log-log axes, and it is exact at the
  breakpoints. A frequency outside the breakpoints is refused, so the spectrum must cover every mode
  that is used.
- `modal_damping_ratio` (0 < ζ < 1) is the damping the spectrum was made for. Every mode is taken at
  that damping. The spectrum is not corrected to other damping values.

`spectrum.spectral_acceleration_at(frequency=...)` returns Sa at given frequencies.

## Method

Every prescribed (zero) displacement component moves with the base: a rigid translation along
`excitation_direction`, as in [random vibration](random_vibration3d.md). The lowest `mode_count` modes
φᵢ of the tetrahedral model (linear, or ten-node on a `QuadraticMesh3D`) are mass-normalized under consistent mass. Each mode is used as follows:

- participation factor Γᵢ = φᵢᵀ (M r), and effective mass Γᵢ²;
- peak modal coordinate qᵢ = Γᵢ Sa(fᵢ) / ωᵢ² = Γᵢ Sd(fᵢ), signed by Γᵢ;
- displacement φᵢ qᵢ, relative to the base;
- element stress σ(φᵢ) qᵢ;
- support reaction, the force the supports exert on the body: (K φᵢ qᵢ) on the supported components;
- base shear Γᵢ Sa(fᵢ) Σ M φᵢ per axis. Its component along the excitation is the effective mass times
  Sa.

**Combination.** `"srss"` gives √(Σ Rᵢ²). `"cqc"` gives √(Σᵢ Σⱼ ρᵢⱼ Rᵢ Rⱼ), with the correlation
coefficients of E.L. Wilson, A. Der Kiureghian and E.P. Bayo, *A Replacement for the SRSS Method in Seismic
Analysis*, Earthquake Engineering and Structural Dynamics 9 (1981) 187–192, eq. (13). With r = ωⱼ/ωᵢ:

ρᵢⱼ = 8 √(ζᵢζⱼ) (ζᵢ + r ζⱼ) r^{3/2} / ((1 − r²)² + 4 ζᵢζⱼ r (1 + r²) + 4 (ζᵢ² + ζⱼ²) r²)

The signs of the modal peaks matter for CQC. Displacement, stress (each tensor component on its own),
reaction and base shear are combined component by component. A von Mises stress formed from the combined
components is not a peak, so none is given.

`cqc_correlation(frequency=..., modal_damping_ratio=...)` and
`combine_modal_responses(values, frequency=..., modal_damping_ratio=..., combination=...)` apply the same
rules to modal results from anywhere. These two accept one damping ratio per mode.

**Mass captured.** The result reports:

- `effective_mass` and `effective_mass_ratio`, the ratio to the total mass rᵀ M r;
- `cumulative_effective_mass_ratio`;
- `all_mode_effective_mass`, which every mode together would capture;
- `missing_mass`, the part of it the included modes leave out.

The total mass also counts the mass at the supports, which moves with the base. That mass is not part of
`all_mode_effective_mass`.

**Missing mass.** With `zero_period_acceleration` a₀, the static response of the leftover mass is
u_r = (K⁻¹ M r − Σ φᵢ Γᵢ / ωᵢ²) a₀. Its stress, reaction and base shear (the resultant of K u_r) are
reported, and each is added to the modal combination by SRSS as a rigid response.

**Checks of these choices.** `combination_checks(result, spectrum=spectrum)` gives relative changes of the largest
displacement and base shear per direction and of the largest stress, and changes nothing:

- `missing_mass_change`: the missing mass at the highest Sa above the highest mode found, instead of a₀. An upper bound; None
  without a positive a₀. With `frequency=next_natural_frequency(mesh, …)`, one more eigenvalue solve, the highest Sa from the next
  mode on; 0 where that is within 5 % of a₀, because the modes left out then move with the base.
- `close_modes_change`: CQC of the same modes instead of SRSS. None for a CQC result.
- `rigid_range_change`: the modes above which Sa stays within 5 % of a₀, and the missing mass, added with their signs, then to the
  other modes by SRSS. None with fewer than two contributions there. `rigid_modes` counts those modes.

A direction below 20 % of the largest is not compared.

## Result

`ResponseSpectrum3DResult` fields:

- `combination`, `modal_damping_ratio`;
- `natural_frequency` (Hz), `participation_factor`, `effective_mass`, `effective_mass_ratio`,
  `cumulative_effective_mass_ratio`, `total_mass`, `all_mode_effective_mass`, `missing_mass`;
- `spectral_acceleration` (Sa per mode) and `modal_coordinate`;
- the modal peaks `modal_displacement` (n, N, 3), `modal_stress` (n, T, 3, 3), `modal_reaction_force`
  (n, N, 3) and `modal_base_shear` (n, 3);
- `zero_period_acceleration` and the `residual_*` fields (None without a correction);
- the combined `displacement`, `stress`, `reaction_force` and `base_shear`.

## Validation

`tests/galerkin/test_response_spectrum3d.py` checks the criteria below. They were fixed before the module
was written. The cantilever gates were set after pilot runs of the existing modal code. Measurements are
on Linux, Python 3.12.3, NumPy 2.5.4, SciPy 1.18.1, with one OpenBLAS thread under the Haswell and
SkylakeX kernels. Both kernels give the same verdicts.

**Correlation.** At the five frequencies of the 1981 paper (13.869 to 54.418 rad/s) with ζ = 0.05,
`cqc_correlation` matches all 25 entries of its Table I within 4.4e-4 (gate 5e-4, three-decimal
rounding). Equation (13) with equal damping equals equation (14), written separately in the test, within
4.4e-16. For two modes a decade apart, ρ is 2.8e-13 at ζ = 1e-6. The combinations equal a hand-written
double sum within 1e-14.

**Single oscillator.** The peak is exactly the spectrum value Sd(f), within 1e-14 relative. This holds
for Sa or Sd input, frequency or period breakpoints, and at or between the breakpoints. In a 3D solve
with one mode, q₁ = Γ₁ Sd(f₁) and the combined displacement is |φ₁ q₁|.

**Two-storey shear building.** Story displacements and story shears match a hand calculation in closed
form within 1e-12, by SRSS and CQC. The cases are equal masses and stiffnesses at ζ = 0.05, and a
5 % tuned top mass with two close modes at ζ = 0.02.

**Cantilever.** The beam is 1 × 0.05 × 0.1 m, E = 200 GPa, ν = 0, clamped at one end and excited along
its thin side. It is compared with Euler–Bernoulli modes, whose effective-mass ratios are 0.6131, 0.1883
and 0.0647 and tip factors Γφ(L) are 1.5660, −0.8679 and 0.5089.

| Mesh | Effective-mass ratio error, modes 1/2/3 | Tip factor error | Reaction resultant vs base shear, mode 1 |
|---|---|---|---|
| 10×1×2 | −6.37 / −3.35 / −0.88 % | −6.97 / 7.28 / −8.70 % | 7.2e-4 |
| 20×2×4 | −0.51 / 0.75 / 2.60 % | −0.73 / 1.06 / −1.51 % | 9.3e-5 |
| 40×4×8 | −0.024 / 0.62 / 1.36 % | −0.15 / 0.57 / −1.33 % | 1.2e-5 |
| 80×8×16 | −0.011 / 0.48 / 0.94 % | −0.11 / 0.57 / −1.45 % | 1.6e-6 |

- At 40×4×8, the gates are 0.5 / 1.5 / 2.5 % for the effective-mass ratios and 0.5 / 1.5 / 3 % for the
  tip factors. All are met.
- The mode-1 errors and the reaction difference fall at every refinement.
- Modes 2 and 3 settle near 0.5 % and 1 % from the beam values. That is the size expected of shear and
  rotary inertia in a beam with L/h = 20.
- With a flat Sd, the SRSS tip displacement of the first 10 modes (4 of them along y) is within 0.39 % of
  the SRSS of the beam tip factors (gate 1 %).

**Missing mass.**

- With every mode of a small mesh included, the modes capture `all_mode_effective_mass` within 8.9e-16,
  and the residual is 7e-14 of the static response.
- With 10 modes and a flat Sa = a₀ = zero_period_acceleration, the signed modal displacements plus the
  residual equal `solve_elasticity_3d` under the body force ρ a₀, within 1.8e-11. The reactions match
  within 1.6e-11. The missing mass there is 7.9 % of the total.
- Registered, not met: K-orthogonality of the residual to the included modes, |φᵢᵀ K u_r| ≤ 1e-10
  ‖K φᵢ‖ ‖u_r‖. It measures 4.5e-10 (Haswell) and 2.6e-10 (SkylakeX). The residual u_r is the 2.4e-4
  part of K⁻¹ M r a₀ that the modes do not cancel. The eigenvector error (eigenpair residuals up to
  1.2e-10) is magnified by that cancellation. Against the uncancelled scale ‖K φᵢ‖ ‖K⁻¹ M r a₀‖, the
  orthogonality is 1.1e-13 at worst, and a post hoc test bounds it at 1e-12.

**Stress.** Each modal stress equals the stress `solve_elasticity_3d` returns with that modal
displacement prescribed on every node.

**Error injection.** Each of 12 deliberate mistakes makes the test file fail, with 2 to 8 failing tests:

- the r^{3/2} power changed;
- absolute values in the cross terms;
- Sa used as Sd;
- Γ² for Γ;
- 2π missing in Sa = ω² Sd;
- periods read as frequencies;
- linear in place of log-log interpolation;
- the modal part not removed from the residual;
- effective-mass ratios taken to the all-mode mass;
- the reaction sign flipped;
- one damping term dropped from eq. (13);
- the (ζᵢ + r ζⱼ) factor dropped.

## Limits

- One excitation direction per call. Combine directions yourself (SRSS or 100-30-30).
- One damping ratio, that of the spectrum, for every mode. There is no damping correction of the
  spectrum.
- Only SRSS and CQC. There is no rigid/periodic partition (Gupta, Lindley–Yow; `combination_checks` says what it would change), absolute sum, grouping or
  double-sum rule. The missing-mass term is always combined by SRSS.
- No building-code spectrum shapes: give the breakpoints.
- Linear tetrahedra are too stiff in bending: use a straight-sided `QuadraticMesh3D`, whose stresses are the volume means of each element. Stresses near supports converge slowly.
- No combined von Mises or principal stress.
- Not available from Studio. In simcase documents it is
  [`mechanics.response_spectrum3d`](../simcase/mechanics_response_spectrum3d.md).
- No time-history analysis.
- Verified on Linux.
