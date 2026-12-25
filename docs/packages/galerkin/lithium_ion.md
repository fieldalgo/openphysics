# Lithium-ion cell, porous-electrode (P2D) model

**English** | [한국어](../../locales/ko/pages/packages/galerkin/lithium_ion.md)

`galerkin.lithium_ion` solves the isothermal porous-electrode model of a lithium-ion cell (the pseudo-two-dimensional,
or Doyle–Fuller–Newman, model): one cell sandwich in x (negative electrode, separator, positive electrode), with a
spherical particle at every macroscopic node of each electrode, discharged at a constant current. Inputs are SI, and
results are per unit electrode area.

```python
from galerkin import lithium_ion as li
```

Charge, CC-CV, potentiostatic and drive-cycle operation, temperature, side reactions (SEI, plating), ageing, double
layers, current-collector and contact resistance, particle-size distributions, composite electrodes, D_s(θ), t₊(c),
asymmetric transfer coefficients, OCP hysteresis and 2D or 3D cells are outside this module. There is no simcase
document kind yet.

## Formulation

**Regions.** x runs from the negative current collector (x = 0) through the negative electrode (0, L_n), the
separator and the positive electrode to the positive collector (x = L). Each region has a porosity ε (the
electrolyte's volume fraction) and a Bruggeman exponent b: the electrolyte's effective conductivity and diffusivity
are ε^b κ(c) and ε^b D_e(c). Each electrode has an active-material volume fraction ε_s (ε + ε_s ≤ 1), a particle
radius R and the specific interfacial area a = 3 ε_s / R. Its `electrical_conductivity` σ is the solid's effective
conductivity, given as is (no Bruggeman factor).

**Equations.** With i_s and i_e the solid and electrolyte current densities, j the interfacial current density
(anodic positive: from the solid into the electrolyte), c the electrolyte concentration and c_s(x, r, t) the
particles' concentration:

    solid charge          ∂i_s/∂x = −a j,   i_s = −σ ∂φ_s/∂x                                     (electrodes)
    electrolyte charge    ∂i_e/∂x = a j  (0 in the separator)
                          i_e = −ε^b κ(c) ∂φ_e/∂x + (2RT/F) ε^b κ(c) (1 − t₊) χ(c) ∂ ln c/∂x
    electrolyte mass      ε ∂c/∂t = ∂/∂x (ε^b D_e(c) ∂c/∂x) + (1 − t₊) a j / F
    particles             ∂c_s/∂t = (1/r²) ∂/∂r (r² D_s ∂c_s/∂r),   ∂c_s/∂r = 0 at r = 0,   −D_s ∂c_s/∂r = j/F at r = R
    kinetics              j = 2 j₀ sinh(F η / (2RT)),   j₀ = k c^½ c_ss^½ (c_max − c_ss)^½,
                          η = φ_s − φ_e − U(c_ss / c_max)

c_ss is the particle-surface concentration, χ = 1 + d ln f₊₋ / d ln c the thermodynamic factor, t₊ the cation
transference number (a constant) and U(θ) the electrode's open-circuit potential as a function of the surface
stoichiometry θ. The rate constant k is in (A/m²)(m³/mol)^(3/2); one given in m^2.5 mol^-0.5 s^-1 is smaller by F
(see the input checks). F = 96485.33212 C/mol and R = 8.314462618 J/(mol K), exact under the 2019 SI.

**Boundaries and start.** φ_s = 0 at x = 0 (the reference), −σ ∂φ_s/∂x = I at x = L (I > 0 discharges), no
electrolyte current or flux at either collector, and an insulated solid at the separator faces, so i_e = I there.
The cell voltage is V = φ_s(L) − φ_s(0). The start is uniform: c = c_e,0 and c_s = θ₀ c_max in every particle; the
potentials of state 0 are solved from these concentrations at the applied current, so state 0 holds V(0⁺) (the
consistent start of the differential-algebraic system).

**Discretization.**
- x: P1 elements, uniform in each region, with nodes at both separator faces. The electrolyte's flux terms use
  3-point Gauss per element with κ, D_e and χ evaluated at the points from the P1 concentration, and its storage the
  consistent mass matrix.
- The reaction is lumped at the nodes: a j enters the solid, electrolyte-charge and electrolyte-mass rows of node i
  with the node's trapezoid weight over its own electrode's elements (a separator-face node takes only its electrode
  side). Each particle sits at one node with one flux j_i, so the charge and lithium balances hold exactly (V8, V9).
- r: P1 elements on (0, R) in every particle, uniform, with the weight r² and the consistent mass, so a particle's
  lithium changes exactly by its surface flux.
- Time: backward Euler on the given times; the potentials are algebraic.
- One monolithic Newton per state with the exact Jacobian and a sparse LU: a halving line search (at most 30
  halvings), a trial with a surface stoichiometry outside (0, 1), c ≤ 0 or a law outside its range rejected without
  assembly, acceptance at 1e-10 of each row block's term sizes, iterating on towards 1e-13 while that gains a factor
  of 10, at most 50 iterations. Each block's scale is at least the rounding floor of its terms at the absolute level
  of the unknowns (`_rounding_floor`), and the floor's excess on the two current-row blocks is reported. The
  positive solid is solved as φ_s − (U_p(θ_p,0) − U_n(θ_n,0)), and the concentrations as deviations from the start,
  so that a small step's change is not lost in the rounding of 4 V or of 3e4 mol/m³.
- Unknowns: 2 N_x + N_e + Σ N_e,k (n_r,k + 1) for N_x nodes and N_e electrode nodes.

**Step estimate.** A judged step (the first; any later step longer than twice the last judged one; the step that ends
the run) is also solved as two half steps from the same start. Its estimate 2 |V_full − V_half| is the order-1
Richardson estimate of the step's voltage error; above 1 mV (`STEP_ESTIMATE_LIMIT`) the run warns
(`VoltageStepWarning`), once, naming the first such step and the count. The estimate is local: error carried into
later, unjudged steps is not estimated. The run keeps its own (full) steps. How the 1 mV limit was judged is under
[Step estimate (S1–S11)](#step-estimate-s1s11).

**Cut-off.** With `lower_voltage_cut_off`, the first step whose voltage falls below it is solved again from its start
with a step length found by the secant method kept inside the bracket (Illinois; at most 20 iterations, to
|V − V_min| ≤ 1e-9 V): `termination = "voltage cut-off"`. If V(0⁺) is already below the cut-off, the run stops at
t = 0 (`"voltage cut-off at start"`). If a judged step's half-step state is below the cut-off while its end is above
(V rose back within the step), the run stops at the step's start (`"voltage cut-off within step"`) and names the
bracket. Otherwise `termination = "final time"`. A step that does not converge while a cut-off is given has most
likely run past it (a long step can carry a particle surface past stoichiometry 0 or 1 before its end voltage is
seen): the `LithiumIonConvergenceError` then says that the voltage probably crossed the cut-off inside that step,
gives the last converged time and its voltage, and asks for shorter steps from that time. The run does not retry the
step itself.

**Radial estimate.** With `radial_error_estimate=True` (the default) the particle at every electrode node is solved
a second time on 2 n_r radial elements, by the same scheme and the same accepted steps, driven by the accepted states'
surface flux j/F; it never changes the solution. At every accepted step the radial error of c_s at the n_r radii is
estimated as e = (4/3)(c_{n_r} − c_{2 n_r}), the order-2 Richardson form; the result keeps, per electrode, the
largest |e| at the surface and inside the particle. The voltage share is the change of the cell voltage that
δc_ss = −e at the surface gives through the potential rows of the Jacobian at the converged state (c_e and the
particle interiors held, one sparse solve), at the judged steps, the last state and, for each electrode, the step
nearest t* = (0.2 R/n_r)²/D_s, where the early surface error of a particle at constant flux peaks: judged steps can
miss that peak (on 1C at n_r 10 with uniform 0.05 s steps the true error is 0.956 mV at 0.70 s, and the estimate is
0.822 mV with the t* step and 0.120 mV without it). A voltage share
above `RADIAL_VOLTAGE_LIMIT` = 1 mV warns (`RadialMeshWarning`), naming the electrode whose share alone is larger and
the 2 n_r that takes the error to about half (early in the run) to a quarter (later). The estimate is of the radial
error only, with the computed surface flux taken as exact.

## API

| Name | What it is |
|---|---|
| `solve_constant_current_discharge(cell, *, current_density, time, elements, radial_elements=None, lower_voltage_cut_off=None, radial_error_estimate=True)` | the run; `elements` = (n_negative, n_separator, n_positive) uniform elements in x; `radial_elements` an int or (n_negative, n_positive), default `DEFAULT_RADIAL_ELEMENTS`; `radial_error_estimate` turns the radial estimate off (False) |
| `Cell(negative_electrode, separator, positive_electrode, electrolyte, temperature)` | the sandwich (keyword-only); checks every value and names the electrode or region |
| `Electrode(thickness, particle_radius, porosity, active_material_volume_fraction, bruggeman_exponent, electrical_conductivity, maximum_concentration, diffusion_coefficient, intercalation_rate_constant, initial_electrode_stoichiometry, open_circuit_potential)` | one electrode (keyword-only); `open_circuit_potential` a vector callable U(θ), or (U, dU/dθ) |
| `Separator(thickness, porosity, bruggeman_exponent)` | the separator (keyword-only) |
| `Electrolyte(initial_concentration, transference_number, diffusion_coefficient, electrical_conductivity, thermodynamic_factor)` | the electrolyte (keyword-only); the last three a positive constant or a `ConcentrationLaw` |
| `ConcentrationLaw(evaluate, concentration_range, derivative=None)` | a property of c with its range (mol/m³) and optional derivative (central differences without one) |
| `LithiumIonDischargeResult` | the fields below and `summary()` |
| `LithiumIonConvergenceError` | a state that did not converge; `reason` is `"surface-saturation"`, `"electrolyte-depletion"`, `"law"` or `"newton"`, with `time` and `history` |
| `LithiumIonInputWarning`, `VoltageStepWarning`, `RadialMeshWarning` | the input checks, the step estimate and the radial estimate |

`LithiumIonDischargeResult` fields (index 0 is the consistent start):
- `time`, `cell_voltage`, `discharged_capacity` (I t, C/m²), `termination` and `termination_detail`.
- `node_coordinates`; per state (K, N), NaN where a field does not exist: `concentration`, `electric_potential`,
  `electrode_potential`, `particle_surface_concentration`, `interfacial_current_density`, `exchange_current_density`,
  `overpotential`, `open_circuit_potential`; `particle_concentration` per electrode (K, nodes, n_r + 1).
- `lithium_amount_per_area` (negative, positive, electrolyte, total), `relative_charge_balance` and
  `relative_species_balance` (V8, V9).
- `iteration_count`, `relative_residual`, `rounding_floor_excess`.
- `judged_step_index`, `voltage_step_error_estimate`, `maximum_voltage_step_error_estimate`.
- `c_rate`, `usable_capacity`, `limiting_electrode`: the usable capacity is the charge at which, from θ₀, the
  negative electrode's mean stoichiometry reaches 0 or the positive's reaches 1; C-rate = 3600 I / that.
- `radial_concentration_error_estimate` (negative, positive → surface, interior; mol/m³) and
  `radial_voltage_error_estimate` (V): the radial estimate, None when it is turned off.
- `elements`, `radial_elements`, `unknown_count`, `warnings`.

`summary()` prints the termination, V(0⁺), the C-rate and usable capacity, each electrode's j₀ and overpotentials at
t = 0, the largest step estimate and the radial estimate. Arrays are read-only, `.units` gives each field's unit, and a `str` for any
quantity raises `TypeError`.

**Input checks** (`LithiumIonInputWarning`, warned, not refused, so that scaled cells stay possible):
- a particle radius outside [1e-8, 1e-3] m, a thickness outside [1e-7, 1e-2] m, a solid diffusivity outside
  [1e-20, 1e-8] m²/s, a c_max outside [1e3, 1e5] mol/m³ and a c_e,0 outside [10, 1e4] mol/m³ (µm, cm² or mol/L read as
  SI);
- for I > 0, j₀/|j̄| outside [1e-3, 1e3] at the start, j̄ = I/(a L) the uniform reaction current density (a rate
  constant off by F gives 7.3e4 and 9.5e4, or 7.9e-6 and 1.0e-5, on the validation set);
- a C-rate above 20 (mA/cm² read as A/m², or a cell current in A given as A/m²) or below 1e-3;
- a last requested time beyond usable capacity / I, with that time and the electrode then empty or full.

**Refusals.** `ValueError` for values outside their domain (naming the electrode or region and the argument), for a
current below 0, an array or a callable ("constant-current discharge only (I ≥ 0) in this version"), and for a law or
OCP that is not finite and positive, has a derivative of the wrong shape, or whose range does not contain the start.
`LithiumIonConvergenceError` when no state converges because a particle surface reached stoichiometry 0 or 1
(`"surface-saturation"`, naming the electrode, x and t and advising a lower current or the cut-off), the electrolyte
reached 0 (`"electrolyte-depletion"`), or a law left its range later (`"law"`, naming it). Nothing is clipped.

**Radial mesh.** `DEFAULT_RADIAL_ELEMENTS` = 10 is the smallest n_r of V11's radial study whose voltage error is at
most 1e-4 V at 60, 600 and 1800 s of the reference discharge; see [Radial mesh](#radial-mesh).

```python
import numpy as np
from galerkin import lithium_ion as li

c_ref = 1000.0                                  # the reference concentration of the made-up laws, mol/m^3
law = lambda f, df: li.ConcentrationLaw(f, (0.0, 1e5), df)
electrolyte = li.Electrolyte(
    initial_concentration=1200.0, transference_number=0.3,
    diffusion_coefficient=law(lambda c: 2.5e-10 * np.exp(-0.6 * (c / c_ref - 1)),
                              lambda c: -0.6 / c_ref * 2.5e-10 * np.exp(-0.6 * (c / c_ref - 1))),
    electrical_conductivity=law(lambda c: 1.2 * c / c_ref * np.exp(1 - c / c_ref),
                                lambda c: 1.2 / c_ref * np.exp(1 - c / c_ref) * (1 - c / c_ref)),
    thermodynamic_factor=law(lambda c: 1 + 0.6 * c / c_ref, lambda c: np.full_like(c, 0.6 / c_ref)))
negative = li.Electrode(
    thickness=80e-6, particle_radius=6e-6, porosity=0.33, active_material_volume_fraction=0.57,
    bruggeman_exponent=1.7, electrical_conductivity=150.0, maximum_concentration=30000.0,
    diffusion_coefficient=2e-14, intercalation_rate_constant=2e-6, initial_electrode_stoichiometry=0.8,
    open_circuit_potential=lambda x: 0.2 - 0.1 * x + 0.05 * np.log((1 - x) / x))
positive = li.Electrode(
    thickness=70e-6, particle_radius=4e-6, porosity=0.35, active_material_volume_fraction=0.55,
    bruggeman_exponent=1.6, electrical_conductivity=4.0, maximum_concentration=50000.0,
    diffusion_coefficient=1e-14, intercalation_rate_constant=1e-6, initial_electrode_stoichiometry=0.4,
    open_circuit_potential=lambda x: 4.0 - 0.6 * x + 0.05 * np.log((1 - x) / x))
cell = li.Cell(negative_electrode=negative, separator=li.Separator(thickness=20e-6, porosity=0.45,
               bruggeman_exponent=1.6), positive_electrode=positive, electrolyte=electrolyte, temperature=298.15)
head = 1e-3 * 1.2 ** np.arange(50)             # graded times: a small first step, growing steps
times = np.concatenate([[0.0], head[head < 5.0], np.arange(5.0, 4001.0, 5.0)])
result = li.solve_constant_current_discharge(cell, current_density=25.0, time=times, elements=(16, 4, 14),
                                             lower_voltage_cut_off=3.0)
print(result.summary())
```

The example is the parameter set of the validation, made up for these tests (see [Validation](#validation)), at level 2.

## Validation

The checks, references and thresholds were registered before the code, and so were the changes made to them before
the code (the voltage step estimate, the cut-off at the start, the rate-constant, concentration, C-rate and time
checks, and the rule for the default radial mesh). Anything chosen after a result is labelled post hoc. The results
were measured on 2026-12-24, Linux x86-64, Python 3.12, single-threaded, on the code that adds this page.

**The parameter set is made up for these tests.** No value is taken from a published cell: each was compared with
PyBaMM's `Chen2020` and `Marquis2019` parameter files and differs from the same quantity there (only T = 298.15 K, the
standard 25 °C, is common). The values with a physical reason: a negative electrode with somewhat more pore space
(ε = 0.33) and 10 % binder and additive (ε_s = 0.57); solid conductivities of the usual order for a graphite layer
(150 S/m) and for an oxide conducting through its carbon (4 S/m); Bruggeman exponents above Bruggeman's spherical 1.5
(1.7 for flake graphite, 1.6 for the separator and the oxide); a 1.2 mol/L electrolyte. The rest are round values
chosen so that the two electrodes differ and a swapped or dropped term shows: thicknesses 80, 20, 70 µm, radii 6 and
4 µm, ε = 0.45 (separator) and 0.35 (positive), ε_s = 0.55, c_max = 3e4 and 5e4 mol/m³, D_s = 2e-14 and 1e-14 m²/s,
k = 2e-6 and 1e-6, θ₀ = 0.8 and 0.4, the OCP forms and electrolyte laws of the example, t₊ = 0.3. "1C" is a label
for I = 25 A/m² (0.85 C by the usable capacity, 1.0559e5 C/m²). Level m is n = (8m, 2m, 7m) elements, one spacing
10 µm / m across the cell. The λ-scaled variant multiplies κ, D_e and both σ by λ; "constant-D" has
D_e = 2.5e-10 m²/s; "uniform-ε" has ε = 0.4 and b = 1.6 everywhere.

**References** (coded in `tests/galerkin/lithium_ion_cases.py`, derived independently from the equations above):
- D1, a sphere with a constant surface flux: the eigenfunction series (roots of tan λ = λ, 4000 terms);
- D2, the single-particle model: uniform reaction, c_e = c_e,0, each electrode one D1 particle, V = U_p − U_n − the
  two asinh overpotentials (the λ → ∞ limit at fixed I);
- D3, Newman–Tobias: linear kinetics and uniform concentrations, R_k = L/(κ + σ) [1 + (2 + (κ/σ + σ/κ) cosh ν)/(ν sinh ν)]
  per electrode plus L_s/κ_eff,s (R_cell = 2.720948e-3 Ω m²); D3b, the same two potential problems with Butler–Volmer,
  by `scipy.integrate.solve_bvp` (V(0⁺) = 3.664698300819 V at 1C);
- D4, the steady electrolyte with a uniform reaction (piecewise quadratic, linear in the separator), the λ → ∞ limit
  of λ (c − c_e,0);
- D5, one cosine mode at zero current, decaying at μ = π² ε^(b−1) D/L², and its discrete-exact form for P1, consistent
  mass and backward Euler on uniform h; D5b, the diffusion potential at zero current,
  φ_e − φ_e(0) = (2RT/F)(1 − t₊) ∫ χ/c dc;
- D6, the rest after a discharge: every particle at its electrode's mean stoichiometry.

The models in the literature this follows are the porous-electrode model of Doyle, Fuller and Newman and its
statement and asymptotic limits by Marquis, Sulzer, Timms, Please and Chapman (2019, J. Electrochem. Soc. 166(15),
the arXiv version, CC BY 4.0): their single-particle limit and electrolyte correction correspond to D2 and D4.

| Check | Case | Registered threshold | Measured |
|---|---|---|---|
| V1a | Jacobian against central differences of the residual, 20 random directions, at the t = 0, 10 s and 1800 s states of the reference discharge (level 1, n_r 5) and at λ = 1e3 | ≤ 1e-6 relative per row block | met |
| V1b | order of the last three Newton residuals above the 1e-12 floor of the solves giving those states | ≥ 1.8 | t = 0: 1.96 (λ = 1), 2.01 (λ = 1e3), met; 10 s: 1.54, 1.15 and 1800 s: 1.42, 1.38: **registered, not met** (a step's first residual is mostly in the linear particle rows, so the estimate from three residuals reads low) |
| V2a | one particle (R 6 µm, D 2e-14 m²/s, q = 1.0796e-5 mol/(m² s)), surface against D1 at 600 and 1800 s, n_r 10, 20, 40 | order ≥ 1.8; ≤ 3e-5 q R/D at n_r 40 | 2.7e-4, 6.9e-5, 1.8e-5 (600 s) and 2.8e-4, 6.9e-5, 1.7e-5 (1800 s): orders 1.97, 1.93 and 2.00, 2.00: met |
| V2b | the same, n_r 160, dt 20 … 1.25 s, at 60 s | order ≥ 0.9 | 0.995: met |
| V2c | the volume mean against c₀ − 3 q t/R every step | ≤ 1e-12 relative | met (an identity of the consistent mass) |
| V3a | gap to D2 at 600 and 1800 s, λ = 10, 100, 1000 (level 2, n_r 20, 5 s steps) | log10 slope in [0.9, 1.1] | 1.087, 1.070: met (default λ = 10, 100: 1.013, 1.012) |
| V3b | λ = 1e4, level 2, n_r 40, graded to 1 s steps, step-halved 2V(dt/2) − V(dt) | \|V − D2\| ≤ 1e-5 V at 60, 600, 1800, 3000 s | 9.2e-7, 7.9e-7, 7.2e-7, 2.5e-7 V: met |
| V3c | c_s(r) at x = 0 and L against D1 with the uniform flux, 1800 s, λ = 1e4 | ≤ 1e-4 q R/D | **registered, not met**: 5.6e-4, largest at the particle centre; the radial P1 error there (the particle alone: 5.5e-4 at n_r 40, 1.6e-4 at n_r 80; 1.7e-5 at the surface) |
| V4 | λ (c − c_e,0) against D4, constant-D, at 600 and 1800 s, level 4, n_r 20, 5 s steps | ≤ 5e-4 of D4's range at λ = 1000; error(10)/error(100) ≥ 5 | 1.0e-5, 5.0e-6; ratios 10.5, 6.3: met. Default size (level 2, n_r 10, 10 s): ratios 12.1 and 1.9: the 1800 s ratio **registered, not met** (λ = 100 sits at level 2's discretization error, 2.2e-5) |
| V5a | cosine relaxation, uniform-ε, constant-D, I = 0, k = 1e-15, A = 50 mol/m³, against the discrete-exact D5, every node and step | ≤ 1e-9 A | levels 1, 2, 4, 8 (dt 1, 0.5, 0.25, 0.125 s): 1.06e-11, 1.04e-11, 1.04e-11, 1.04e-11: met |
| V5b | x: levels 2 → 4 → 8 at dt 0.5 s against the time-discrete, space-exact amplitude; t: level 8, dt 1 … 0.125 s against D5 at 60 s | x order ≥ 1.8; t order ≥ 0.9 | x 2.00, t 1.01: met |
| V6 | diffusion potential against D5b with the computed c, levels 1 … 8, dt 0.125 s, and a run with χ ≡ 1 | ≤ 2e-3 of D5b's range at level 4; order ≥ 1.8 (4 → 8) | 1.0e-9, 2.5e-10, 5.6e-11, 8.8e-12 at levels 1 to 8 (χ ≡ 1: within 2e-3); order 2.65: met |
| V7a | (OCV − V(0⁺))/I against D3's R_cell, I = 1e-3 and 1e-2 A/m², levels 1 … 16 | ≤ 5e-4 relative at level 4; order ≥ 1.8 | 3.2e-5 at level 4; order 2.00 (8 → 16): met |
| V7b | V(0⁺) at 1C against D3b | ≤ 1e-6 V at level 16; order ≥ 1.8 | 2.27e-6, 5.68e-7, 1.42e-7 V at levels 4, 8, 16; order 2.00: met |
| V7c | the separator doubled: change of R against L_s/κ_eff,s | ≤ 5e-4 relative | 3.9e-10: met |
| V8 | charge: Σ_n w a j = I, Σ_p w a j = −I, collector current = I, every state of every run | ≤ 1e-9 relative (absolute at I = 0) | met, except the start of the zero-current relaxation runs (V5), absolute and at the solid rows' rounding floor: up to 1.34e-9 A/m², **registered, not met**; **an identity of the scheme, not counted as validation** |
| V9 | lithium: each electrode's solid changes by ∓I dt/F, the electrolyte and the total by 0, every step | ≤ 1e-9 of I dt/F | met (located cut-off steps up to 2.7e-11); an identity of the scheme, not counted as validation |
| V10a | rest from θ₀, levels 1 and 4, 10 steps to 1e4 s | V = OCV and every field unchanged to 1e-12 | exact (0): met |
| V10b | 1C for 1800 s, then rest to 2e4 s (steps 1 s … 2000 s), level 4, n_r 20 | \|V − D6\| ≤ 1e-6 V; monotone over the last 10 steps | 7.9e-10 V (level 2, n_r 10: 7.9e-10): met |
| V11 x | levels 1 … 16 at n_r 40, graded to 1 s steps, to the 3.0 V cut-off | order ≥ 1.8 on every quantity; Richardson error of level 16 ≤ 1e-6 V | orders 2.00 (V at 60, 600, 1800 s, c_e and c_ss at 1800 s, t_end); 4.3e-7, 3.8e-7, 3.3e-7 V: met |
| V11 r | n_r 5 … 80 at level 4 | order ≥ 1.8 at 600, 1800 s; error of n_r 80 ≤ 2e-6 V | 2.00, 2.00 (60 s: 2.00); 8.4e-7, 3.9e-7, 4.1e-7 V: met |
| V11 t | dt 20 … 1.25 s from the consistent start, level 4, n_r 20 | order ≥ 0.9 on V at 60, 600, 1800 s and on t_end; estimate at 1.25 s ≤ 5e-5 V at 60 s, ≤ 1e-5 V at 600 and 1800 s | orders 0.99, 1.03, 1.00, 1.00; 8.3e-7 and 1.5e-7 V at 600 and 1800 s: met; 1.26e-4 V at 60 s: **registered, not met** (the backward-Euler error of the first seconds, see the step estimate) |
| V11 default | pairs to 600 s: levels 1, 2, 4 (n_r 10); n_r 5, 10, 20 (level 2); dt 20, 10, 5 s | x, r ≥ 1.6; t ≥ 0.8 | met (moved to the slow set, the registered first move) |
| V12 | PyBaMM, below | | |
| V13 | the refusals and warnings above; no warning on the reference discharge | as listed | met |
| V14 | cost | default additions ≤ 60 s, each ≤ 30 s, longer tests slow | the 67 default tests 47 s (the longest 9.0 s; under `OPENBLAS_CORETYPE=Haswell` 32 s); the 38 slow tests 50 min, peak memory 0.6 GB |

### PyBaMM reference (V12)

PyBaMM 26.12.1.0 (BSD-3-Clause; it installs CasADi, LGPL-3.0-or-later, so it is never a dependency) ran in a separate
environment and its numbers are stored in `tests/galerkin/reference_values/pybamm/lithium_ion_p2d.json`, written by the
generator beside it; the tests read the record only. The record was generated after this module existed, with the
parameter set above, whose cases the module had not computed then. Its DFN model ran with every model quantity of
PyBaMM's `Chen2020` dictionary overridden by the set above, finite volumes on uniform cells of level m = 8, 16, 32
(4, 8, 16 for λ = 10), 14 particle points and IDAKLU rtol = atol = 1e-8. PyBaMM's observed voltage order over its
meshes is 0.75–0.79 (0.41 at λ = 10), outside [0.8, 1.2], so the registered rule takes its finest mesh's raw value; its
uncertainty is the distance to the order-1 Richardson value. A quantity whose uncertainty exceeds a fifth of its
threshold is "reference not converged".

Our side: level 8, n_r 40, graded steps to 2 s, then 2 s, each run repeated with every step halved, combined
2X(dt/2) − X(dt). Profiles at 1800 s (900 s at 2C) at the level-1 nodes without the two collectors; c_s(r) at
x = 0, L_n, L_n + L_s and L, r/R = 0, 1/4, 1/2, 3/4, 1. Thresholds: V on [10 s, t(3.05 V)] ≤ 5e-5 V, t_end ≤ 1e-4
relative, c_e ≤ 1, c_ss ≤ 2, c_s(r) ≤ 2 mol/m³, φ_e − φ_e(0) ≤ 5e-5 V.

| Case | V (V) | t_end | c_e | φ_e − φ_e(0) (V) | c_ss n, p | c_s(r) |
|---|---|---|---|---|---|---|
| 0.5C | 1.31e-5 | 9.9e-7 | 0.096 | 8.0e-6 | 0.064, 0.055 | 1.01 |
| 1C | 2.56e-5 | 9.1e-7 | 0.191 | 1.60e-5 (reference not converged: 1.5e-5) | 0.122, 0.111 | **2.01: registered, not met**; post hoc: our radial error at the particle centre (n_r 80: 0.59) |
| 2C | **5.05e-5: registered, not met**; post hoc: our time step in the first seconds (1 s steps: 2.46e-5) | 4.6e-7 | 0.378 (reference not converged: 0.38) | 3.18e-5 (reference not converged: 3.1e-5) | 0.223, 0.225 | **4.09: registered, not met**; post hoc: our radial error at the particle centre (n_r 80: 1.22) |
| 1C, λ = 10 | 1.62e-5 | 3.5e-6 | — | — | — | — |

The end time at 3.0 V at 1C is within 9.1e-7 of PyBaMM's 3413.835 s (m = 32). A post hoc study refined one thing
at a time (our x mesh to level 16, our radial mesh to n_r 80, our steps to 1 s, PyBaMM's particle points to 30 and its
tolerance to 1e-9). The c_s(r) differences lie at the particle centre (r = 0) and fall only with our radial mesh
(n_r 80: 1.22 at 2C, 0.59 mol/m³ at 1C): they are our radial P1 error at the centre (V3c). The 2C voltage difference
lies in the first seconds (largest at 15 s) and falls mainly with our time step (1 s steps: 2.5e-5 V) and somewhat
with n_r 80 (3.5e-5 V); PyBaMM's particle points and tolerance do not move it. No different model term is indicated.
**A user comparing this voltage curve with PyBaMM's DFN on the same inputs should expect agreement to 1.3e-5, 2.6e-5
and 5.1e-5 V over the whole curve at 0.5C, 1C and 2C with these meshes, the largest in the first seconds, and
particle-centre concentrations only to the radial resolution (2–4 mol/m³ with n_r 40).**

**What to choose (post hoc, from the study above).** For particle concentrations inside the particle, not only at
its surface, give more radial elements than the default: with n_r 80 the particle-centre difference to PyBaMM fell to
0.59 mol/m³ at 1C and 1.22 mol/m³ at 2C (n_r 40: 2.01 and 4.09); the surface concentrations agree to 0.06–0.23 mol/m³
already at n_r 40. At 2C, take steps graded from 1 ms to 1 s and then 1 s steps to the end, as the study did: with
V12's step halving the largest voltage difference, in the first seconds, fell to 2.46e-5 V (2 s steps: 5.05e-5 V).
The default n_r 10 is chosen for the voltage (V11 r), not for the particle centre.

**Default size** (level 4, n_r 20, graded to 5 s, no halving; registered V ≤ 5e-4 V, t_end ≤ 1e-3): t_end 1.3e-5:
met; V: **registered, not met**, 7.0e-4 V at 25 s, the backward-Euler error of the 5 s steps while the electrolyte
polarises (5.2e-4 V at 10 s, 3.8e-5 V at 300 s, 1.2e-5 V and less after 600 s).

### Step estimate (S1–S11)

The 1 mV threshold equals the limit on the true voltage error; nothing was tuned. The true error is against the same
case on the same mesh (level 2, n_r 10) with every step cut into m = 8, 16, 32 substeps (the first into 4m graded
ones), R = 2V₃₂ − V₁₆, its uncertainty |R(8, 16) − R(16, 32)| at most 0.2 mV. P1: every case whose true error
exceeds 1 mV warns. P2: at most one warning among at least three cases below 0.5 mV. P4: no warning on the reference
discharge, V12's default run and the example above.

| Case | Times | True error (mV) | Largest estimate (mV) | Warned |
|---|---|---|---|---|
| S1 | 1C, [0, 60] s | 5.17 | 4.69 | yes |
| S2 | 1C, [0, 300] s | 3.41 | 4.05 | yes |
| S3 | 1C, [0, 600] s | 2.07 | 2.88 | yes |
| S4 | 1C, 60 s steps to 1800 s | 5.17 | 4.69 | yes |
| S5 | 1C, 20 s steps to the cut-off | 3.10 | 2.81 | yes |
| S6 | 2C, 10 s steps to the cut-off | 3.66 | 3.36 | yes |
| S7 | 1C, graded from 1 ms to 1 s steps, to 600 s | 0.21 | 0.12 | no |
| S8 | 0.5C, graded to 5 s steps, to 1800 s | 0.35 | 0.21 | no |
| S9 | 2C, graded to 2 s steps, to 900 s | 0.67 | 0.42 | no |
| S10 | rest, 10 steps to 1e4 s | 0 | 0 | no |
| S11 | 1C, 5 s steps to 1800 s | 1.10 | 0.98 | **no: registered, not met** |

Every reference converged (uncertainties 0.0002–0.025 mV). P1: **registered, not met** for S11, whose first step's
error (1.10 mV) is above the limit and its estimate (0.98 mV) just below the threshold; met for S1–S6. P2 met (S7,
S8, S10 below 0.5 mV, no false warning; S9 between 0.5 and 1 mV, not counted). P4 met (the example: 0.41 mV, no
warning). At judged first steps the estimate is 0.9 to 1.4 times the true error; at later judged steps it is local
and far below the error carried from earlier steps, as the warning's words say.

### Radial mesh

The registered rule: the smallest n_r of V11's radial study whose voltage error against R = V₈₀ + (V₈₀ − V₄₀)/3 is at
most 1e-4 V at 60, 600 and 1800 s. Measured largest errors: n_r 5: 2.2e-4, 10: 5.4e-5, 20: 1.3e-5, 40: 3.3e-6,
80: 8.4e-7 V; so `DEFAULT_RADIAL_ELEMENTS` = 10. The surface concentration converges at second order; the particle
centre's value is the least accurate (V3c).

### Radial estimate

The estimate, its candidates, criteria, cases and cost limits were registered before the code. The judging cases
were run once, outside the test suite, at level 2 with graded steps from 1 ms (ratio 1.2) to the step named, to the
3.0 V cut-off unless an end is named. The true radial error is |X(n_r) − R| over the steps common to the case and its
references, R = X₁₆₀ + (X₁₆₀ − X₈₀)/3 on the same x mesh and steps, its uncertainty |R(40, 80) − R(80, 160)|. Fixed
before the runs: a voltage judgement counts only if that uncertainty is at most 0.02 mV (one fifth of the smallest
voltage threshold), a concentration judgement if it is at most one fifth of the true error. Candidates: C1, the
auxiliary particle on 2 n_r (above); C2, the same on n_r/2 with e = (c_{n_r/2} − c_{n_r})/3; C3', the bound
0.10 q h/D_s (|dU/dc_ss| + |∂η/∂c_ss| at fixed j) per electrode at the start, summed, with h = R/n_r.

| Case | Current, n_r, step | True V error (mV) | Uncertainty (mV) | C1 (mV) | C2 (mV) | C3' (mV) |
|---|---|---|---|---|---|---|
| Q1 | 1C, 2, 5 s | 3.75 | 0.080 | 3.06 | 0.39 | 6.28 |
| Q2 | 1C, 3, 5 s | 2.84 | 0.080 | 2.40 | 0.61 | 4.19 |
| Q3 | 1C, 5, 5 s | 1.83 | 0.080 | 1.66 | 0.83 | 2.51 |
| Q4 | 1C, 10, 5 s | 0.95 | 0.080 | 0.87 | 0.41 | 1.26 |
| Q5 | 2C, 5, 2 s | 3.53 | 0.16 | 3.08 | 1.01 | 5.36 |
| Q6 | 2C, 10, 2 s | 1.85 | 0.16 | 1.69 | 0.77 | 2.68 |
| Q7 | 5C, 5, 1 s, to 400 s | 8.59 | 0.39 | 7.40 | 2.07 | 15.7 |
| Q8 | 5C, 10, 1 s, to 400 s | 4.61 | 0.39 | 4.21 | 1.61 | 7.83 |
| Q9 | 1C, 10, 5 s, radii × 3 | 8.10 | 0.71 | 7.16 | 2.10 | 11.2 |
| Q10 | 1C, 40, 5 s | 0.25 | 0.080 | 0.22 | 0.11 | 0.31 |
| Q11 | 0.5C, 10, 10 s | 0.49 | 0.041 | 0.45 | 0.21 | 0.60 |
| Q12 | 2C to 900 s, rest to 2e4 s, 10 | 1.85 | 0.16 | 1.69 | 0.77 | 2.68 |
| Q13 | 1C, 10, first output 0.8 s | 0.82 | 0.0019 | 0.64 | 0.39 | 1.26 |
| Q14 | 2C, 10, first output 1.6 s, D_s,n 5e-15 | 3.41 | 0.017 | 2.97 | 1.00 | 6.66 |
| Q15 | 0.2C, 10, first output 16 s, D_s,p 5e-16 | 1.96 | 0.0042 | 1.55 | 0.44 | 2.66 |

The largest true error lies in the first seconds in every case (0.05–16 s), near t*: the early error of the
default n_r 10 at 1C is 0.95 mV here, where V11 r's 60, 600 and 1800 s found 5.4e-5 V.

| Criterion | Registered | C1 | C2 | C3' |
|---|---|---|---|---|
| R0 | the solution identical with and without the estimate | met (difference 0, default tests) | — | — |
| R1 | largest estimate over largest true error in [0.5, 2], surface and inside, per electrode | met: 0.86–1.00 on 58 (2 with the reference not converged) | **registered, not met**: 0.13–1.67, 20 of 58 outside (the surface early, 0.13–0.50) | — |
| R2a | every case above 1 mV warns | met on Q14, Q15 (the cases whose uncertainty is within 0.02 mV) | **registered, not met** (Q15: 0.44 mV) | met on Q14, Q15 |
| R2b | at least three judged cases below 0.5 mV, at most one warns | **registered, not met**: no judged case below 0.5 mV (Q10, Q11 have uncertainties 0.080 and 0.041 mV); met in the follow-up below (6 admitted, none warns) | **registered, not met** | **registered, not met** |
| R2c | voltage effectivity in [0.33, 3] above 0.1 mV | met: 0.78, 0.87, 0.79 (Q13–Q15) | **registered, not met**: 0.47, 0.29, 0.23 | — |
| R3 | above 1 % of c_max inside warns; below 0.5 % does not | met where it applies (Q1 1.39 %, Q7 1.61 %: estimates 1.31 % and 1.54 %; 22 electrode cases below 0.5 % estimated at most 0.46 %) | — | — |
| R4 | no warning on the reference discharges and the example | met (0.87 mV on the example) | — | — |
| Cost | ≤ 15 % run time, ≤ 10 % peak memory | met: 0.44 s of 11.2 s (4 %) in one process; medians of three processes 8.87 and 8.61 s, 107.9 and 108.6 MB | — | — |

**By the registered selection rule no candidate is chosen**: the rule asks for R2a and R2b, and R2b is not met by any
candidate, because the judging cases hold too few small errors that the references resolve. **C1 is implemented
post hoc**: it meets every other criterion, and with a voltage uncertainty bound of one fifth of each judgement's own
threshold (0.2 mV for R2a, 0.1 mV for R2b, chosen after the results, post hoc) it meets R2a on all eight cases above
1 mV that the bound admits (Q1–Q3, Q5, Q6, Q12, Q14, Q15) with no false warning, R2b still holding only two cases
below 0.5 mV (Q10, Q11, neither warned). C2 underestimates the early surface error, which falls like 1/n_r there, as
expected before the runs. C3' warns on every case above 1 mV and on none below 0.5 mV, but is a bound (1.27–1.95 times
the true error) and is not implemented; as a hand check of the early error it is 1.3 to 2 times too large. The registered interior warning (above 1 % of c_max) is not raised: by the
registered rule it is dropped because no judging case at usual settings (n_r ≥ 10, 2C or less) reached it (largest
0.62 %, Q9); the interior estimate is in the fields and the summary.

**Held-out cases**, run once on the frozen code after the judging results were recorded:

| Case | True V error (mV) | Uncertainty (mV) | C1 (mV) | C2 (mV) | C3' (mV) |
|---|---|---|---|---|---|
| H1: 1C, n_r 5, λ = 10 | 1.82 | 0.080 | 1.65 | 0.82 | 2.26 |
| H2: 2C, n_r 4, positive-limited (θ₀ = 0.6 there) | 4.35 | 0.16 | 3.55 | 0.74 | 6.69 |
| H3: 3C, n_r 8, level 4, 1 s | 3.41 | 0.23 | 3.00 | 0.95 | 5.31 |
| H4: 1C, n_r 10, both D_s / 4 | 3.79 | 0.33 | 3.48 | 1.43 | 5.02 |

C1: R1 0.89–0.95 on 16 judgements (met); it warns on all four cases, every one above 1 mV, with 0.82–0.92 of the
true voltage error; R2a and R2c admit no held-out case at the 0.02 mV bound (not decidable; post hoc, at 0.2 mV, H1
and H2 are admitted and met); no case lies below 0.5 mV. C2: R1 0.39–1.23, 6 of 16 outside (**registered, not
met**), and it warns on H4 only.

**Follow-up for R2b**, registered after the results above and before its own runs, with C1 frozen as above:
- **Cases:** six new judged cases with expected errors of 0.05–0.35 mV, on the same made-up cell (current, n_r,
  steps, D_s or radius varied), plus one held-out case.
- **Reference:** n_r 160, 320 and 640 at the observed order p, with the lower level's own order from n_r 80. A case
  is admitted if u ≤ 0.1 mV and true error + u < 0.5 mV.
- **Landing rule:** C1 lands if at least three cases are admitted and at most one of them warns.
- **Order:** the references and admission were recorded before any estimate.

| Case | u (mV) | True V error (mV) | C1 (mV) | C1 / true | Warns |
|---|---|---|---|---|---|
| J1: 0.2C, n_r 10, graded to 20 s | 0.004 | 0.201 | 0.183 | 0.91 | no |
| J2: 0.5C, n_r 20, graded to 10 s | 0.010 | 0.250 | 0.225 | 0.90 | no |
| J3: 1C, n_r 40, both D_s × 2 | 0.008 | 0.123 | 0.111 | 0.90 | no |
| J4: 1C, n_r 80 | 0.019 | 0.125 | 0.112 | 0.90 | no |
| J5: 1C, n_r 10, first output 60 s, 60 s steps | 0.000 | 0.142 | 0.141 | 0.99 | no |
| J6: 1C, n_r 20, both radii / 2 | 0.003 | 0.126 | 0.111 | 0.89 | no |
| K1 (held out): 2C, n_r 80, positive-limited | 0.038 | 0.249 | 0.223 | 0.90 | no |

- **Result:** all six judged cases are admitted and none warns, so **R2b is met and C1 stays by the follow-up's
  rule**.
- **Never warning would also pass this rule.** The frozen study's R2a excludes that: every admitted case above 1 mV
  warned.
- **The observed orders are 1.05–1.30** where the largest error is early (2.0 for J5, whose maximum is at 60 s). This
  is why the first reference, which assumed order 2, could not resolve these errors.
- **The t* step is needed.** On 1C at n_r 10 with uniform 0.05 s steps to 60 s, the judged steps miss the early peak.
  There the true error is 0.956 mV at 0.70 s. C1 gives 0.822 mV (0.86 of the true error), and without the t* step it
  gives 0.120 mV (0.13).

Injections, each through a private hook in a test or in the judging runs:

| Injection | Registered check | Caught |
|---|---|---|
| (r1) the auxiliary mesh equal to n_r (no estimate) | R1, R2a | R2a (default test: the 1C, n_r 2 case's warning disappears) |
| (r2) the factor 1/3 in place of 4/3 | R1 | R1: 0.22–0.24 on Q3, Q9 |
| (r3) the r² weight dropped in the auxiliary solve | R1 | R1: 24–450 on Q3, Q9 |
| (r4) the auxiliary particle driven by −j | R1 | R1: 160–1430 on Q3, Q9 |
| (r5) the voltage share with the other electrode's dU/dθ | R2c | R2c on Q15 (0.33, at the band's edge); not on Q13 (0.94) or Q14 (1.75) |
| (r6) the estimate kept from the first judged step only | R1 on Q9 and Q11, R2a | R1 (about 3e-4 on Q9, 3e-3 on Q11), R2a (Q9: no warning at 8.1 mV) |
| (r7) the auxiliary particle fed back into the solution | R0 | R0 (default test) |
| (r8) C3' with h = R | R2b | false warnings on Q10 and Q11 (12.6 and 6.0 mV); R2b itself not met, as above |
| (r9) the voltage share not at the step nearest t* | R2a on Q13–Q15 | **registered, not met**: Q13–Q15 still warn or keep their estimate (the first output is a judged step there); in the follow-up below, on a case whose judged steps miss the early peak, the t* step is needed |

### Fault injections

Each was applied by changing one private function of the module in a test.

| Injection | Registered check | Caught |
|---|---|---|
| (a1) Bruggeman ε^(b−0.5) | V5a, V4, V7a, V12 | V5a, V7a, V12 (1.0e-2 V); V4 not run |
| (a2) ε^b also on σ | V7a, V12 | V7a, V12 (6.6e-4 V) |
| (b1) (1 − t₊) → 1 in the mass source | V4, V12 | V4, V12 (7.4e-3 V) |
| (b2) (1 − t₊) → 1 in the diffusion potential | V6, V12 | V6, V12 (7.0e-3 V) |
| (c) η = φ_s − φ_e + U; U_n and U_p exchanged | V10a, V7, V3 | the sign: V10a, V7, V3; the exchange: V10a (V7 and V3 not run) |
| (d1) radii in µm read as m | V13 warning, V3 | both (the run stops) |
| (d2) R × 1e6 in the radial mesh only | V2a, V3c, V12 | V2a, V12 (0.60 V); V3c not run |
| (e) a = ε_s | V7, V3, V12 | V7, V3, V12 (the run stops) |
| (f) χ → 1 in the diffusion potential | V6, V12 | V6, V12 (6.8e-3 V) |
| (g) the r² weight dropped | V2a, V2c, V3 | V2a, V2c, V3 (0.055 V) |
| (h) the particle flux from j at an element midpoint | V9 | V9 |
| (i) dκ/dc and dχ/dc left out of the Jacobian | V1a, V1b | V1a; V1b not run |
| (j) ∂c/∂x in place of ∂ ln c/∂x | V6 | V6 |
| (k) ε left out of the storage | V5a, V12 | V5a, V12 (5.9e-3 V) |
| (l) the consistent start skipped | V7 | V7 |
| (m) the cut-off step not re-solved, a 2 s grid 1 s off the end | V12 t_end | caught: 2.9e-4 against 1e-4 |


## Limits

- **Model.** Isothermal P2D of one cell sandwich, one particle size per electrode, constant D_s and t₊, symmetric
  Butler–Volmer with the fixed exchange-current form, the solid's effective conductivity given, no double layer, no
  side reactions, no OCP hysteresis.
- **Operation.** Constant current I ≥ 0 and rest; charge and current profiles are refused.
- **Validated** on the made-up set of these tests at 0.5C–2C and its λ-scaled and zero-current variants only; no published cell.
- **Backward Euler** is first order: the first steps after the current is switched on carry most of the error (5.2 mV
  after a 60 s first step), so give graded times; the step estimate warns above 1 mV on judged steps only. Near the
  end of discharge the OCP slopes and the steps must shrink there too.
- **The particle centre** is the least accurate radial value (5.6e-4 q R/D at n_r 40).
- **Early in a run the default radial mesh can be wrong by millivolts.** While the diffusion layer √(D_s t) of a
  particle is thinner than about two radial elements (2R/n_r), n_r = 10 resolves it poorly; the radial estimate
  warns above 1 mV (see [Radial estimate](#radial-estimate)): on the parameter set of these tests the default's
  early error at 1C is 0.95 mV at 0.7 s, estimated at 0.87 mV, so it does not warn there.
  Measured on a different cell, n_r 10 against n_r 80 with the same steps: at 1C, 1.29 mV at 0.8 s, 0.37 mV at
  12.6 s, 0.11 mV at 50 s; at 2C with D_s = 5e-15 m²/s in the negative electrode, 2.7 mV at 1.6 s, 1.4 mV at 25 s,
  0.5 mV at 101 s; at 0.2C with D_s = 5e-16 m²/s in the positive electrode, 3.3 mV at 16 s, 2.35 mV at 63 s,
  0.85 mV at 252 s. On the parameter set of these tests the default is within 1e-4 V at 60, 600 and 1800 s (V11 r:
  5.4e-5 V), the rule it was chosen by. Give more radial elements when the first seconds, a small D_s or large
  particles matter (see the advice under V12).
- **The radial estimate runs about 10 % low** where the error is early (0.89–0.91 of the true error on the follow-up's
  cases with an early peak, 0.99 on the one whose peak is at 60 s), because the early error is of first order in
  1/n_r while the estimate assumes second order; a true radial voltage error between 1.0 and about 1.1 mV can
  therefore stay without a warning.
- **Against PyBaMM's DFN** on the same inputs, expect the voltage to agree to about 1e-5–5e-5 V at 0.5C–2C, the
  largest difference in the first seconds, and particle-centre concentrations only to the radial resolution (see V12).
- Exhausted or saturated particles and depleted electrolyte stop the run with a named reason; there is no clipping.
- SI only; implausible magnitudes warn, they are not refused.
