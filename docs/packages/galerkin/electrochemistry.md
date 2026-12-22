# 2D electrochemical current distributions

**English** | [한국어](../../locales/ko/pages/packages/galerkin/electrochemistry.md)

`galerkin.electrochemistry` computes primary, secondary and tertiary current distributions in a dilute electrolyte.
It solves dilute species transport (Nernst–Planck with electroneutrality, or diffusion with a supporting electrolyte)
and Butler–Volmer electrode kinetics on P1 triangles. Inputs are SI, and planar results are per metre of depth.

```python
from galerkin import electrochemistry as ec
```

Battery cells, porous electrodes, flow, concentrated solutions, double layers (Poisson–Nernst–Planck), homogeneous
reactions, temperature dependence, more than one reaction per electrode, axisymmetric models and 3D are outside this
module.

## Formulation

**Constants.** F = 96485.33212 C/mol and R = 8.314462618 J/(mol K), exact under the 2019 SI. The solver uses
f = F/(R T), with T the `temperature`.

**Transport** (`solve_tertiary_current_distribution`):
- **Flux.** Species i has charge number z_i, diffusion coefficient D_i and concentration c_i. Its flux is
  N_i = −D_i (∇c_i + z_i c_i f ∇φ), with the Nernst–Einstein mobility D_i/(R T).
- **Balance.** Each species obeys ∂c_i/∂t + ∇·N_i = s_i, or ∇·N_i = s_i at steady state. The source s_i is
  `species_source_density`, zero unless given.
- **Electroneutrality.** With `transport="nernst-planck"`, Σ z_i c_i = 0 eliminates the last species of `species`.
  The unknowns are the other concentrations and φ. The equations are their balances and charge conservation
  Σ z_i ∇·N_i = Σ z_i s_i. The current density is i = F Σ z_i N_i, and the conductivity follows from the
  concentrations.
- **Supporting-electrolyte mode.** With `transport="supporting-electrolyte"`, every species diffuses (N_i = −D_i ∇c_i)
  and the potential solves ∇·(−κ ∇φ) = 0, with κ the `electrical_conductivity`.

**Ohmic electrolyte** (`solve_secondary_current_distribution`): ∇·(−κ ∇φ) = 0 with uniform concentrations.

**Electrode kinetics** (`ElectrodeReaction` on an exterior edge tag). The current density i_n is anodic: positive when
the current leaves the electrode into the electrolyte.
- **Butler–Volmer** (`kinetics="butler-volmer"`):
  i_n = i_0 [Π_j (c_j/c_j,ref)^{p_j} exp(α_a f η) − Π_j (c_j/c_j,ref)^{q_j} exp(−α_c f η)].
- **Linearised** (`kinetics="linear"`): i_n = i_0 (α_a + α_c) f η.
- **Overpotential.** η = V_e − φ − U, where V_e is the `electrode_potential` and U the `equilibrium_potential`
  (default 0 V) at the reference concentrations.
- **Orders and stoichiometry.** p_j and q_j are `anodic_orders` and `cathodic_orders`, and c_j,ref is
  `reference_concentration`. Species j enters the electrolyte at ν_j i_n/(n F), where ν_j is its `stoichiometry` (per
  n = `electrons` electrons of anodic reaction). With Nernst–Planck transport, Σ z_j ν_j must equal n.
- **Nernst consistency.** With order 1 on the reacting species, the zero-current potential is
  f η = ln(c/c_ref)/(α_a + α_c). It agrees with the Nernst equation for an n-electron step only if α_a + α_c = n. With
  other coefficients, the concentration overpotential of a real n-electron reaction is wrong by that factor. The
  validation cases use α_a = α_c = 0.5 with n = 2 to check the implemented relation, not to model one.

**Boundaries.** Exterior edges without data are insulated. Otherwise an edge tag takes one of:
- an electrode (`electrodes`);
- a bulk boundary (`bulk`: an `ElectrolyteBulk` with every species' concentration and, optionally, the potential;
  values are numbers or callbacks of the points). With Nernst–Planck the values must be electroneutral to 1e-12;
- a prescribed concentration (`prescribed_concentration`, supporting-electrolyte mode only);
- a prescribed potential (`prescribed_electric_potential`), which is a primary-distribution electrode or a reference;
- a prescribed species flux (`inward_species_flux`, positive into the electrolyte).

**Discretisation.**
- **Fields:** every unknown is P1. Electrode terms use 3-point Gauss quadrature per edge, and sources the edge-midpoint
  rule.
- **Newton:** one monolithic Newton solve with the exact Jacobian and a sparse LU. A backtracking line search halves
  the step until the residual norm falls, at most 30 times. The start is the bulk state, or the previous step's state
  in time; there is no continuation in the applied potential.
- **Convergence:** a solve is accepted when the residual of every equation block is at most 1e-10 relative to the size
  of its terms before cancellation (|K||c|, the migration and storage terms). It iterates on towards 1e-13 while
  that still gains a factor of 10, within 50 iterations. Otherwise it raises `ElectrochemistryConvergenceError` with
  the residual history.
- **Time:** backward Euler; the potential is algebraic.
- **Boundary currents and species rates:** they come from the residual at the constrained nodes (a consistent flux),
  so they balance the domain to the solve's tolerance.

## API

| Name | What it is |
|---|---|
| `solve_secondary_current_distribution(mesh, *, electrical_conductivity, temperature, electrodes=None, prescribed_electric_potential=None)` | primary and secondary distributions |
| `solve_tertiary_current_distribution(mesh, *, species, temperature, bulk, electrodes=None, transport="nernst-planck", electrical_conductivity=None, prescribed_concentration=None, prescribed_electric_potential=None, inward_species_flux=None, species_source_density=None, initial_concentration=None, time=None)` | tertiary distribution; steady, or backward Euler over `time` |
| `Species(name, charge_number, diffusion_coefficient)` | a dissolved species (keyword-only) |
| `ElectrodeReaction(electrode_potential, exchange_current_density, anodic_transfer_coefficient=0.5, cathodic_transfer_coefficient=0.5, equilibrium_potential=None, electrons=1, stoichiometry, anodic_orders, cathodic_orders, reference_concentration, kinetics="butler-volmer")` | one electrode reaction (keyword-only) |
| `ElectrolyteBulk(concentration, electric_potential=None)` | a bulk boundary (keyword-only) |
| `CurrentDistributionResult` | the fields below |
| `TransientCurrentDistributionResult` | `time` and one `CurrentDistributionResult` per time in `states`; index 0 is the initial state |

`CurrentDistributionResult` fields:
- `electric_potential`: (N,) V.
- `concentration`: species name → (N,) mol/m³, the eliminated species included.
- `inward_current_per_depth`: edge tag → A/m entering the electrolyte.
- `inward_species_rate_per_depth`: edge tag → {species name → mol/(m s) entering the electrolyte}.
- `inward_current_density`: edge tag → (node ids, A/m²). It is i_n at the nodes of a kinetic electrode, and the
  residual over the lumped edge measure on a prescribed-potential tag.
- `iteration_count` and `relative_residual`.

Arrays are read-only, `.units` gives each field's unit, and a `str` for any quantity raises `TypeError`.

**1D problems** run on one-element-high strips (`rectangle_mesh(L, h, nx, 1)`). With insulated top and bottom, the
solution does not depend on y, so the strip's error is the 1D discretisation error; there is no separate 1D solver.

## Validation

The cases, references and thresholds were registered before the code. The references are closed forms, or scalar
roots (`scipy.optimize.brentq`) of closed-form relations. They are coded in `tests/galerkin/electrochemistry_cases.py`
from:
- J. Newman and K. E. Thomas-Alyea, *Electrochemical Systems*, 3rd ed. (Wiley, 2004): the binary electrolyte, the
  Wagner number and current distributions, and the limiting current in a Nernst diffusion layer;
- A. J. Bard and L. R. Faulkner, *Electrochemical Methods*, 2nd ed. (Wiley, 2001): the Cottrell and Butler–Volmer
  equations;
- bipolar coordinates for the eccentric cylinders.

No reference tool or material data is used: the parameters are scale-free values, and the checks compare
dimensionless groups.

`tests/galerkin/test_electrochemistry.py` asserts every threshold, and EC6 is marked slow. The results below were measured on
2026-12-22 on the code that adds this page, Linux x86-64, Python 3.12, under `OPENBLAS_CORETYPE=Haswell`. The same tests pass under `SkylakeX`.
The order is log2 of the error ratio over the last two levels, and each level halves h.

| Id | Case | Gate | Measured |
|---|---|---|---|
| EC1 | Primary distribution between eccentric cylinders (bipolar closed form; mapped annulus, 4 levels to 64 × 512) | total current ≤ 1e-3, order ≥ 1.8; potential L2 ≤ 1e-3, order ≥ 1.8; electrode current density L2 ≤ 2e-2, order ≥ 1.0; max/min ratio within 1e-2 | 8.5e-5, order 2.00; 4.7e-5, order 2.00; 9.2e-5, order 2.00; 5.0e-5: met |
| EC2 | Secondary distribution, linear kinetics, concentric annulus, Wa = 0.1, 1, 10 (closed form) | total current ≤ 1e-3, order ≥ 1.8 | 2.0e-5, 5.9e-6, 4.3e-6; orders 2.00: met |
| EC3 | Butler–Volmer on the annulus, α_a = 0.3, α_c = 0.7, f V = ±0.1, ±1, ±10 (scalar root) | total current ≤ 1e-3, order ≥ 1.8; Newton ≤ 50 | at most 1.9e-5, orders 2.00; 3 to 9 iterations: met |
| EC4 | Butler–Volmer on a 1D strip (scalar root) | 40 potentials in f V ∈ [−20, 20]: ≤ 1e-8, and \|i\|/i_0 ≤ 1e-8 at f V = 0; linear limit ≤ 2e-3; Tafel slopes α_a and α_c within 1e-3 | 8.6e-12 and 0; 1.0e-4; 0.30001 and 0.70001: met |
| EC5a | Limiting current in a Nernst layer, supporting electrolyte (scalar root) | 29 potentials ≤ 1e-4, \|i\|/\|i_lim\| ≤ 1e-4 at f V = 0; 0.999 ≤ i/i_lim ≤ 1 + 1e-6 at f V = −40; concentration profile ≤ 1e-4 | 4.4e-11, 0; 0.99999997; 1.5e-14: met |
| EC5b | Limiting current, binary electrolyte with migration (z₊ = 2, z₋ = −1) | as EC5a; order ≥ 1.8 at f V = −2; potential profile f\|Δφ\| ≤ 1e-3 | 7.5e-5, 0; 0.999999; 3.3e-9; order 2.00; 1.3e-6: met |
| EC6 | Cottrell transient (dt ∝ h²) | combined order ≥ 1.8 at T and T/4; ≤ 1e-3 at T and ≤ 2e-3 at T/4; time order ≥ 0.9 | 2.00 and 2.00; 9.1e-5 and 3.6e-4; 1.00: met |
| EC7 | Conservation | species per step ≤ 1e-10; charge balance ≤ 1e-9 (EC1, EC3, EC9); electroneutrality ≤ 1e-12 | 1.2e-12; 2.6e-13; 0: met |
| EC8 | Manufactured binary Nernst–Planck with electroneutrality, 2D, to 128² | c and φ L2 ≤ 1e-3, order ≥ 1.8; H1 order ≥ 0.9 | 2.4e-5 and 1.5e-4, orders 2.00; 1.00 and 1.00: met |

**Injected faults.** Each was made on a scratch copy of the solver.
- Caught by their registered checks: the migration term dropped (EC5b); the anodic sign flipped (EC4a); α_a and α_c
  swapped (EC4c); explicit species fluxes (EC6); the electrode current from element gradients instead of the residual
  (EC7a, and EC6's conservation check); and the concentration factor dropped from the cathodic term (EC5a).
- An extra injection, not registered: boundary rates from the steady residual without storage. It was first run in
  place of the registered gradient form, which was then run as registered. It is caught by EC7a.

| Id | Case | Gate | Measured |
|---|---|---|---|
| j6 | Electroneutrality written with \|z_i\| | EC5b or EC7c fails | **both pass: registered, not met.** For any two-ion electrolyte, \|z_i\|/\|z_S\| equals −z_i/z_S, and every registered case has two ions. |

Post hoc, after the registered injection run, a case with two anions (z = 2, −1, −1) exposes the fault at once: the
electroneutrality residual is 0.4 of the largest concentration. `test_electroneutrality_with_two_anions` now guards it.
It does not re-grade j6.

Post hoc, a Nernst layer with three ions (z = +2 reacting, +1 and −2 inert) is checked against a closed form: Boltzmann
profiles of the inert ions and the reacting flux integrated in φ. At f V = −4, −1 and 1 the current error on
nx = 128 is 2.1e-8, 2.4e-10 and 2.0e-10, order 2.00 (`test_three_ion_nernst_layer`).

**EC9 (report).** A 1 × 0.5 mm cell holds a binary electrolyte as in EC5b.
- **Setup:**
  - the cathode covers x ∈ [0.25, 0.75] mm of the bottom, and the anode is the top, both Butler–Volmer;
  - the left wall carries the bulk concentrations, because a closed cell has no steady solution without a fixed amount
    of salt; the other walls are insulated.
- **Cathode current** at f V = −2, −5 and −10, on nx = 32, 64 and 128:
  - −7.333, −7.331, −7.330 mA/m;
  - −21.44, −21.42, −21.42 mA/m;
  - −59.99, −59.87, −59.84 mA/m.
- **Newton:** 4, 5 and 7 iterations.
- **Current density** peaks at the cathode's ends; edge over centre is 1.06, 1.14 and 1.53 at the three potentials.

## Limits

- **Dilute solutions only:** no activity coefficients, no concentrated-solution transport and no double layer.
- **One reaction per electrode,** and no homogeneous reactions apart from given sources.
- **Discretisation:** P1 Galerkin with no upwinding. Migration-dominated cases, with large potential drops per element
  over f⁻¹, may need fine meshes.
- **Closed cells:** a cell with no bulk boundary has no steady solution here. Use a bulk boundary or a transient run.
- **Planar 2D only.**
