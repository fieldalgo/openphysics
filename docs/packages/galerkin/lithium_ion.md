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
bracket. Otherwise `termination = "final time"`.

## API

| Name | What it is |
|---|---|
| `solve_constant_current_discharge(cell, *, current_density, time, elements, radial_elements=None, lower_voltage_cut_off=None)` | the run; `elements` = (n_negative, n_separator, n_positive) uniform elements in x; `radial_elements` an int or (n_negative, n_positive), default `DEFAULT_RADIAL_ELEMENTS` |
| `Cell(negative_electrode, separator, positive_electrode, electrolyte, temperature)` | the sandwich (keyword-only); checks every value and names the electrode or region |
| `Electrode(thickness, particle_radius, porosity, active_material_volume_fraction, bruggeman_exponent, electrical_conductivity, maximum_concentration, diffusion_coefficient, intercalation_rate_constant, initial_electrode_stoichiometry, open_circuit_potential)` | one electrode (keyword-only); `open_circuit_potential` a vector callable U(θ), or (U, dU/dθ) |
| `Separator(thickness, porosity, bruggeman_exponent)` | the separator (keyword-only) |
| `Electrolyte(initial_concentration, transference_number, diffusion_coefficient, electrical_conductivity, thermodynamic_factor)` | the electrolyte (keyword-only); the last three a positive constant or a `ConcentrationLaw` |
| `ConcentrationLaw(evaluate, concentration_range, derivative=None)` | a property of c with its range (mol/m³) and optional derivative (central differences without one) |
| `LithiumIonDischargeResult` | the fields below and `summary()` |
| `LithiumIonConvergenceError` | a state that did not converge; `reason` is `"surface-saturation"`, `"electrolyte-depletion"`, `"law"` or `"newton"`, with `time` and `history` |
| `LithiumIonInputWarning`, `VoltageStepWarning` | the input checks and the step estimate |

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
- `elements`, `radial_elements`, `unknown_count`, `warnings`.

`summary()` prints the termination, V(0⁺), the C-rate and usable capacity, each electrode's j₀ and overpotentials at
t = 0, and the largest step estimate. Arrays are read-only, `.units` gives each field's unit, and a `str` for any
quantity raises `TypeError`.

**Input checks** (`LithiumIonInputWarning`, warned, not refused, so that scaled cells stay possible):
- a particle radius outside [1e-8, 1e-3] m, a thickness outside [1e-7, 1e-2] m, a solid diffusivity outside
  [1e-20, 1e-8] m²/s, a c_max outside [1e3, 1e5] mol/m³ and a c_e,0 outside [10, 1e4] mol/m³ (µm, cm² or mol/L read as
  SI);
- for I > 0, j₀/|j̄| outside [1e-3, 1e3] at the start, j̄ = I/(a L) the uniform reaction current density (a rate
  constant off by F gives 7.0e4 and 8.6e4, or 7.6e-6 and 9.3e-6, on the synthetic set);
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

c0 = 1000.0
law = lambda f, df: li.ConcentrationLaw(f, (0.0, 1e5), df)
electrolyte = li.Electrolyte(
    initial_concentration=c0, transference_number=0.3,
    diffusion_coefficient=law(lambda c: 2.5e-10 * np.exp(-0.6 * (c / c0 - 1)),
                              lambda c: -0.6 / c0 * 2.5e-10 * np.exp(-0.6 * (c / c0 - 1))),
    electrical_conductivity=law(lambda c: 1.2 * c / c0 * np.exp(1 - c / c0),
                                lambda c: 1.2 / c0 * np.exp(1 - c / c0) * (1 - c / c0)),
    thermodynamic_factor=law(lambda c: 1 + 0.6 * c / c0, lambda c: np.full_like(c, 0.6 / c0)))
negative = li.Electrode(
    thickness=80e-6, particle_radius=6e-6, porosity=0.30, active_material_volume_fraction=0.60,
    bruggeman_exponent=1.5, electrical_conductivity=100.0, maximum_concentration=30000.0,
    diffusion_coefficient=2e-14, intercalation_rate_constant=2e-6, initial_electrode_stoichiometry=0.8,
    open_circuit_potential=lambda x: 0.2 - 0.1 * x + 0.05 * np.log((1 - x) / x))
positive = li.Electrode(
    thickness=70e-6, particle_radius=4e-6, porosity=0.35, active_material_volume_fraction=0.55,
    bruggeman_exponent=1.5, electrical_conductivity=10.0, maximum_concentration=50000.0,
    diffusion_coefficient=1e-14, intercalation_rate_constant=1e-6, initial_electrode_stoichiometry=0.4,
    open_circuit_potential=lambda x: 4.0 - 0.6 * x + 0.05 * np.log((1 - x) / x))
cell = li.Cell(negative_electrode=negative, separator=li.Separator(thickness=20e-6, porosity=0.45,
               bruggeman_exponent=1.5), positive_electrode=positive, electrolyte=electrolyte, temperature=298.15)
head = 1e-3 * 1.2 ** np.arange(50)             # graded times: a small first step, growing steps
times = np.concatenate([[0.0], head[head < 5.0], np.arange(5.0, 4001.0, 5.0)])
result = li.solve_constant_current_discharge(cell, current_density=25.0, time=times, elements=(16, 4, 14),
                                             lower_voltage_cut_off=3.0)
print(result.summary())
```

The example is the synthetic set of the validation (made-up values, no published cell) at level 2.

## Validation

The checks, references and thresholds were registered before the code, and so were the changes made to them before
the code (the voltage step estimate, the cut-off at the start, the rate-constant, concentration, C-rate and time
checks, and the rule for the default radial mesh). Anything chosen after a result is labelled post hoc. The
results were measured on 2026-12-24, Linux x86-64, Python 3.12, single-threaded, on the code that adds this page.

**The parameter set is synthetic**: round values of a plausible size made up for the validation, with distinct
electrode values so that swapped or dropped terms show. No published cell is used (the published sets that were
looked at are under non-commercial or unclear terms, or incomplete). The set is the example above; "1C" is a label
for I = 25 A/m² (0.81 C by the usable capacity, 1.1115e5 C/m²). Level m is n = (8m, 2m, 7m) elements, one spacing
10 µm / m across the cell. The λ-scaled variant multiplies κ, D_e and both σ by λ; "constant-D" has D_e = 2.5e-10 m²/s;
"uniform-ε" has ε = 0.4 everywhere.

**References** (coded in `tests/galerkin/lithium_ion_cases.py`, derived independently from the equations above):
- D1, a sphere with a constant surface flux: the eigenfunction series (roots of tan λ = λ, 4000 terms);
- D2, the single-particle model: uniform reaction, c_e = c_e,0, each electrode one D1 particle, V = U_p − U_n − the
  two asinh overpotentials (the λ → ∞ limit at fixed I);
- D3, Newman–Tobias: linear kinetics and uniform concentrations, R_k = L/(κ + σ) [1 + (2 + (κ/σ + σ/κ) cosh ν)/(ν sinh ν)]
  per electrode plus L_s/κ_eff,s; D3b, the same two potential problems with Butler–Volmer, by `scipy.integrate.solve_bvp`
  (V(0⁺) = 3.662190406450544 V at 1C);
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
| V1a | Jacobian against central differences of the residual, 20 random directions, at the t = 0, 10 s and 1800 s states of the reference discharge (level 1, n_r 5) and at λ = 1e3 | ≤ 1e-6 relative per row block | met (a full finite-difference Jacobian at 1800 s: 1.6e-9 of the row scale) |
| V1b | order of the last three Newton residuals above the 1e-12 floor of the solves giving those states | ≥ 1.8 | t = 0: 1.96 (λ = 1), 2.01 (λ = 1e3), met; 10 s: 1.53, 1.14 and 1800 s: 1.37, 1.36: **registered, not met** (a step's first residual is mostly in the linear particle rows, so the estimate from three residuals reads low) |
| V2a | one particle (R 6 µm, D 2e-14 m²/s, q = 1.0796e-5 mol/(m² s)), surface against D1 at 600 and 1800 s, n_r 10, 20, 40 | order ≥ 1.8; ≤ 3e-5 q R/D at n_r 40 | 2.7e-4, 6.9e-5, 1.8e-5 (600 s) and 2.8e-4, 6.9e-5, 1.7e-5 (1800 s): orders 1.97, 1.93 and 2.00, 2.00: met |
| V2b | the same, n_r 160, dt 20 … 1.25 s, at 60 s | order ≥ 0.9 | 0.995: met |
| V2c | the volume mean against c₀ − 3 q t/R every step | ≤ 1e-12 relative | met (an identity of the consistent mass) |
| V3a | gap to D2 at 600 and 1800 s, λ = 10, 100, 1000 (level 2, n_r 20, 5 s steps) | log10 slope in [0.9, 1.1] | 1.097, 1.078: met (default λ = 10, 100: 1.014, 1.013) |
| V3b | λ = 1e4, level 2, n_r 40, graded to 1 s steps, step-halved 2V(dt/2) − V(dt) | \|V − D2\| ≤ 1e-5 V at 60, 600, 1800, 3000 s | 1.1e-6, 5.8e-7, 5.2e-7, 1.2e-7 V: met |
| V3c | c_s(r) at x = 0 and L against D1 with the uniform flux, 1800 s, λ = 1e4 | ≤ 1e-4 q R/D | **registered, not met**: 5.6e-4 (negative) and 5.6e-4 (positive), largest at the particle centre; at the surface 3e-5 |
| V4 | λ (c − c_e,0) against D4, constant-D, at 600 and 1800 s, level 4, n_r 20, 5 s steps | ≤ 5e-4 of D4's range at λ = 1000; error(10)/error(100) ≥ 5 | 8.3e-6, 2.7e-6; ratios 10.2, 13.6: met (default, level 2: 10.9, 6.4) |
| V5a | cosine relaxation, uniform-ε, constant-D, I = 0, k = 1e-15, A = 50 mol/m³, against the discrete-exact D5, every node and step | ≤ 1e-9 A | levels 1, 2, 4 (dt 1, 0.5, 0.25 s): 9.8e-12, 9.7e-12, 9.7e-12: met; level 8: **registered, not met**, the start's Newton stalls at 1.0e-10 against 1e-10 |
| V5b | x: levels 2 → 4 → 8 at dt 0.5 s against the time-discrete, space-exact amplitude; t: level 8, dt 1 … 0.125 s against D5 at 60 s | x order ≥ 1.8; t order ≥ 0.9 | x 2.00, t 1.01: met, **with k = 1e-12 at level 8 (post hoc)**; at that k the discrete-exact comparison of level 8 is 9.7e-9 of A |
| V6 | diffusion potential against D5b with the computed c, levels 1 … 8, dt 0.125 s, and a run with χ ≡ 1 | ≤ 2e-3 of D5b's range at level 4; order ≥ 1.8 (4 → 8) | 1.0e-11 at levels 1 to 4 (χ ≡ 1: within 2e-3): met; the order: **registered, not met**, the error is at the Newton tolerance and does not fall (level 8, k = 1e-12: 9.9e-9) |
| V7a | (OCV − V(0⁺))/I against D3's R_cell = 2.842255e-3 Ω m², I = 1e-3 and 1e-2 A/m², levels 1 … 16 | ≤ 5e-4 relative at level 4; order ≥ 1.8 | 2.6e-5 at level 4; order 1.99 (8 → 16): met |
| V7b | V(0⁺) at 1C against D3b | ≤ 1e-6 V at level 16; order ≥ 1.8 | 1.96e-6, 4.91e-7, 1.23e-7 V at levels 4, 8, 16; order 2.00: met |
| V7c | the separator doubled: change of R against L_s/κ_eff,s | ≤ 5e-4 relative | 3.0e-10: met |
| V8 | charge: Σ_n w a j = I, Σ_p w a j = −I, collector current = I, every state of every run | ≤ 1e-9 relative (absolute at I = 0) | met, except the start of the zero-current relaxation runs (V5), absolute and at the solid rows' rounding floor: level 4 5.8e-12 A/m², but 1.47e-9 with `OPENBLAS_CORETYPE=Haswell`, **registered, not met**; **an identity of the scheme, not counted as validation** |
| V9 | lithium: each electrode's solid changes by ∓I dt/F, the electrolyte and the total by 0, every step | ≤ 1e-9 of I dt/F | met, except one located cut-off step 2.94 ms long (the n_r = 5 run of V11): 1.02e-9, **registered, not met**; an identity of the scheme, not counted as validation |
| V10a | rest from θ₀, levels 1 and 4, 10 steps to 1e4 s | V = OCV and every field unchanged to 1e-12 | exact (0): met |
| V10b | 1C for 1800 s, then rest to 2e4 s (steps 1 s … 2000 s), level 4, n_r 20 | \|V − D6\| ≤ 1e-6 V; monotone over the last 10 steps | 1.0e-9 V (level 2, n_r 10: 1.0e-9): met |
| V11 x | levels 1 … 16 at n_r 40, graded to 1 s steps, to the 3.0 V cut-off | order ≥ 1.8 on every quantity; Richardson error of level 16 ≤ 1e-6 V | orders 2.00 (V at 60, 600, 1800 s, c_e and c_ss at 1800 s, t_end); 3.9e-7, 3.4e-7, 3.0e-7 V: met |
| V11 r | n_r 5 … 80 at level 4 | order ≥ 1.8 at 600, 1800 s; error of n_r 80 ≤ 2e-6 V | 2.00, 2.00 (60 s: 2.00); 8.1e-7, 3.9e-7, 4.0e-7 V: met |
| V11 t | dt 20 … 1.25 s from the consistent start, level 4, n_r 20 | order ≥ 0.9 on V at 60, 600, 1800 s and on t_end; estimate at 1.25 s ≤ 5e-5 V at 60 s, ≤ 1e-5 V at 600 and 1800 s | orders 1.01, 1.03, 1.00, 1.00; 7.2e-7 and 1.2e-7 V at 600 and 1800 s: met; 1.07e-4 V at 60 s: **registered, not met** (the backward-Euler error of the first seconds, see the step estimate) |
| V11 default | pairs to 600 s: levels 1, 2, 4 (n_r 10); n_r 5, 10, 20 (level 2); dt 20, 10, 5 s | x, r ≥ 1.6; t ≥ 0.8 | x 2.00; r 1.96–2.08; t 0.98–1.14: met (moved to the slow set, the registered first move) |
| V12 | PyBaMM, below | | |
| V13 | the refusals and warnings above; no warning on the reference discharge | as listed | met |
| V14 | cost | default additions ≤ 60 s, each ≤ 30 s, longer tests slow | 39 s for the 67 default tests (the longest 9.8 s; 44 s under `OPENBLAS_CORETYPE=Haswell`); the 38 slow tests 71 min, peak memory 0.6 GB |

### PyBaMM reference (V12)

PyBaMM 26.12.1.0 (BSD-3-Clause; it installs CasADi, LGPL-3.0-or-later, so it is never a dependency) ran once in a
separate environment and its numbers are stored in `tests/galerkin/reference_values/pybamm/lithium_ion_p2d.json`,
written by the generator beside it; the tests read the record only. Its DFN model ran with every model quantity of
PyBaMM's `Chen2020` dictionary overridden by the synthetic set, finite volumes on uniform cells of level m = 8, 16, 32
(4, 8, 16 for λ = 10: at m = 32 IDA stopped with error-test failures), 14 particle points and IDAKLU
rtol = atol = 1e-8. PyBaMM's observed voltage order over its meshes is 0.72–0.75 (0.44 at λ = 10), outside
[0.8, 1.2], so the registered rule takes its finest mesh's raw value; its uncertainty is the distance to the order-1
Richardson value. A quantity whose uncertainty exceeds a fifth of its threshold is "reference not converged". The
values were first generated before this module existed; the stored record is a regeneration, made only to rename
its consumer test, whose arrays were compared bit for bit with that first output (identical).

Our side: level 8, n_r 40, graded steps to 2 s, then 2 s, each run repeated with every step halved, combined
2X(dt/2) − X(dt). Profiles at 1800 s (900 s at 2C) at the level-1 nodes without the two collectors; c_s(r) at
x = 0, L_n, L_n + L_s and L, r/R = 0, 1/4, 1/2, 3/4, 1. Thresholds: V on [10 s, t(3.05 V)] ≤ 5e-5 V, t_end ≤ 1e-4
relative, c_e ≤ 1, c_ss ≤ 2, c_s(r) ≤ 2 mol/m³, φ_e − φ_e(0) ≤ 5e-5 V.

| Case | V (V) | t_end | c_e | φ_e − φ_e(0) (V) | c_ss n, p | c_s(r) |
|---|---|---|---|---|---|---|
| 0.5C | 1.48e-5 | 1.4e-6 | 0.079 | 7.3e-6 | 0.060, 0.054 | 1.01 |
| 1C | 2.89e-5 | 1.4e-6 | 0.157 | 1.46e-5 (reference not converged: 1.4e-5) | 0.115, 0.108 | **2.01: registered, not met** |
| 2C | **5.72e-5: registered, not met** | 5.4e-7 | 0.314 (reference not converged: 0.31) | 2.91e-5 (reference not converged: 2.8e-5) | 0.209, 0.217 | **4.08: registered, not met** |
| 1C, λ = 10 | 1.61e-5 | 3.4e-6 | — | — | — | — |

The end time at 3.0 V at 1C is within 1.4e-6 of PyBaMM's 3482.957 s (m = 32). Where in the particle and in x the
c_s(r) misses lie was not determined; the radial P1 error is largest at the particle centre (V3c), and PyBaMM's
values at x = 0 and L are extrapolated from its cell centres.

**Default size** (level 4, n_r 20, graded to 5 s, no halving; registered V ≤ 5e-4 V, t_end ≤ 1e-3): t_end 1.3e-5:
met; V: **registered, not met**, 7.5e-4 V at 20 s, the backward-Euler error of the 5 s steps while the electrolyte
polarises (5.7e-4 V at 10 s, 3.6e-5 V at 300 s, 1.1e-5 V and less after 600 s).

### Step estimate (S1–S11)

The 1 mV threshold equals the limit on the true voltage error; nothing was tuned. The true error is against the same
case on the same mesh (level 2, n_r 10) with every step cut into m = 8, 16, 32 substeps (the first into 4m graded
ones), R = 2V₃₂ − V₁₆, its uncertainty |R(8, 16) − R(16, 32)| at most 0.2 mV. P1: every case whose true error
exceeds 1 mV warns. P2: at most one warning among at least three cases below 0.5 mV. P4: no warning on the reference
discharge, V12's default run and the example above.

| Case | Times | True error (mV) | Largest estimate (mV) | Warned |
|---|---|---|---|---|
| S1 | 1C, [0, 60] s | 4.78 | 4.47 | yes |
| S2 | 1C, [0, 300] s | 3.03 | 3.61 | yes |
| S3 | 1C, [0, 600] s | 1.84 | 2.55 | yes |
| S4 | 1C, 60 s steps to 1800 s | 4.78 | 4.47 | yes |
| S5 | 1C, 20 s steps to the cut-off | 3.30 | 2.95 | yes |
| S6 | 2C, 10 s steps to the cut-off | 3.97 | 3.61 | yes |
| S7 | 1C, graded from 1 ms to 1 s steps, to 600 s | 0.22 | 0.12 | no |
| S8 | 0.5C, graded to 5 s steps, to 1800 s | 0.37 | 0.23 | no |
| S9 | 2C, graded to 2 s steps, to 900 s | 0.74 | 0.44 | no |
| S10 | rest, 10 steps to 1e4 s | 0 | 0 | no |
| S11 | 1C, 5 s steps to 1800 s | 1.16 | 1.04 | yes |

Every reference converged (uncertainties 0.0002–0.018 mV). P1 met (S1–S6, S11), P2 met (S7, S8, S10 below 0.5 mV, no
false warning; S9 between 0.5 and 1 mV, not counted), P4 met (the example: 0.45 mV, no warning). At judged first
steps the estimate is 0.9 to 1.4 times the true error; at later judged steps it is local and far below the error
carried from earlier steps (S4 at 1800 s: 3e-4 against 5.8e-3 mV), as the warning's words say.

### Radial mesh

The registered rule: the smallest n_r of V11's radial study whose voltage error against R = V₈₀ + (V₈₀ − V₄₀)/3 is at
most 1e-4 V at 60, 600 and 1800 s. Measured largest errors: n_r 5: 2.2e-4, 10: 5.3e-5, 20: 1.3e-5, 40: 3.3e-6,
80: 8.1e-7 V; so `DEFAULT_RADIAL_ELEMENTS` = 10. The surface concentration converges at second order; the particle
centre's value is the least accurate (V3c).

### Fault injections

Each was applied by changing one private function of the module in a test.

| Injection | Registered check | Caught |
|---|---|---|
| (a1) Bruggeman ε^(b−0.5) | V5a, V4, V7a, V12 | V5a, V7a, V12 (9.3e-3 V); V4 not run |
| (a2) ε^b also on σ | V7a, V12 | V7a; V12 at its default size: **registered, not met** (4.7e-4 V, 2.6e-4 relative, against 5e-4 V and 1e-3) |
| (b1) (1 − t₊) → 1 in the mass source | V4, V12 | V4, V12 (6.7e-3 V) |
| (b2) (1 − t₊) → 1 in the diffusion potential | V6, V12 | V6, V12 (6.3e-3 V) |
| (c) η = φ_s − φ_e + U; U_n and U_p exchanged | V10a, V7, V3 | the sign: V10a, V7, V3; the exchange: V10a (V7 and V3 not run) |
| (d1) radii in µm read as m | V13 warning, V3 | both (the run stops) |
| (d2) R × 1e6 in the radial mesh only | V2a, V3c, V12 | V2a, V12 (0.60 V); V3c not run |
| (e) a = ε_s | V7, V3, V12 | V7, V3, V12 (the run stops) |
| (f) χ → 1 in the diffusion potential | V6, V12 | V6, V12 (5.5e-3 V) |
| (g) the r² weight dropped | V2a, V2c, V3 | V2a, V2c, V3 (0.054 V) |
| (h) the particle flux from j at an element midpoint | V9 | V9 (1.9e-2) |
| (i) dκ/dc and dχ/dc left out of the Jacobian | V1a, V1b | V1a; V1b not run |
| (j) ∂c/∂x in place of ∂ ln c/∂x | V6 | V6 |
| (k) ε left out of the storage | V5a, V12 | V5a, V12 (5.5e-3 V) |
| (l) the consistent start skipped | V7 | V7 |
| (m) the cut-off step not re-solved, a 2 s grid 1 s off the end | V12 t_end | caught: 2.9e-4 against 1e-4 |

## Limits

- **Model.** Isothermal P2D of one cell sandwich, one particle size per electrode, constant D_s and t₊, symmetric
  Butler–Volmer with the fixed exchange-current form, the solid's effective conductivity given, no double layer, no
  side reactions, no OCP hysteresis.
- **Operation.** Constant current I ≥ 0 and rest; charge and current profiles are refused.
- **Validated** on the synthetic set at 0.5C–2C and its λ-scaled and zero-current variants only; no published cell.
- **Backward Euler** is first order: the first steps after the current is switched on carry most of the error (4.8 mV
  after a 60 s first step), so give graded times; the step estimate warns above 1 mV on judged steps only. Near the
  end of discharge the OCP slopes and the steps must shrink there too.
- **The particle centre** is the least accurate radial value (5.6e-4 q R/D at n_r 40).
- **A cell with no reaction at zero current** (k → 0) leaves the electrolyte's potential level held only by the
  kinetics; at k = 1e-15 the level-8 start did not converge.
- Exhausted or saturated particles and depleted electrolyte stop the run with a named reason; there is no clipping.
- SI only; implausible magnitudes warn, they are not refused.
