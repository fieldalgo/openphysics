# 2D electrochemical current distributions

**English** | [한국어](../../locales/ko/pages/packages/galerkin/electrochemistry.md)

`galerkin.electrochemistry` computes primary, secondary and tertiary current distributions in a dilute electrolyte.
It solves dilute species transport (Nernst–Planck with electroneutrality, or diffusion with a supporting electrolyte)
and Butler–Volmer electrode kinetics on P1 triangles, with electrodes on boundary edges or porous electrodes in mesh
regions, and convection by a given velocity. Inputs are SI, and planar results are per metre of depth.

```python
from galerkin import electrochemistry as ec
```

Battery cells (solid-phase diffusion, P2D; see [lithium-ion cell](lithium_ion.md)), solving the flow (it is given), concentrated solutions, double layers (Poisson–Nernst–Planck), homogeneous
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

**Convection** (`advection_velocity`, tertiary only):
- **Flux.** Every species is carried by a given velocity u: N_i = −D_i (∇c_i + z_i c_i f ∇φ) + c_i u. The weak form
  is conservative (−∫ c_i u·∇v plus the outflow term), so the boundary rates from the residual include the advective
  flux.
- **Velocity.** u is a callback of the points, evaluated at the nodes, or nodal values (N, 2). Either way the P1
  interpolant is used. A flow result is passed by its values at the mesh nodes; for galerkin's Taylor–Hood flows
  these are the first N rows of `velocity`. Nothing imposes ∇·u = 0, and the result reports the discrete ∫∇·u.
- **Outflow** (`outflow_boundaries`): the diffusive and migration flux is zero there, and c u·n leaves. Inflow is a
  `bulk` or prescribed-concentration boundary.
- **No stabilisation.** This is plain P1 Galerkin. Accuracy is claimed where the solution varies only for cell
  Péclet numbers Pe_K = |u_K| h_K/(2 D_min) ≤ 1:
  - h_K is the triangle's longest edge, |u_K| its largest nodal speed and D_min the smallest effective diffusivity;
  - the result reports the largest Pe_K;
  - the solver does not refuse larger values, since a graded mesh may be coarse where c is flat.
  Above the range the solution oscillates (CV6).
- **Porous regions.** u is used as given there: pass the superficial velocity.

**Ohmic electrolyte** (`solve_secondary_current_distribution`): ∇·(−κ ∇φ) = 0 with uniform concentrations. κ is a
scalar, or one value per mesh region (`{region name: S/m}`), which is how a porous region's effective conductivity
enters.

**Porous electrodes** (`porous_regions={region name: PorousElectrode(...)}`):
- **Phases.** The region holds a solid phase of potential φ₁ (the `electrode_potential` of the result) besides the
  electrolyte potential φ. φ₁ is a P1 field on the region's nodes only. Free-electrolyte regions carry φ alone; across
  a porous/free interface φ and the electrolyte current are continuous, and the solid is insulated there.
- **Equations.** With a the `specific_interfacial_area` and σ the solid's effective `electrical_conductivity`:
  - solid: ∇·(−σ ∇φ₁) = −a i_n + s₁;
  - electrolyte, Ohmic: ∇·(−κ ∇φ) = a i_n + s₂;
  - with transport, each species: ε ∂c_i/∂t + ∇·N_i = a ν_i i_n/(n F) + s_i, with D_i replaced by (ε/τ) D_i.
- **Kinetics.** i_n is the region's `reaction`, an `ElectrodeReaction` without `electrode_potential`:
  η = φ₁ − φ − U.
- **Transport factors.** ε is the `porosity` (it multiplies the storage term; ε = 1 in free electrolyte). ε/τ is the
  `effective_transport_factor`, given directly as a number in (0, 1], so no Bruggeman exponent is built in.
- **Sources.** s₁ and s₂ are `current_source_density` (`{"electrode": …, "electrolyte": …}`, A/m³, div i = s), zero
  unless given; they exist for manufactured solutions.
- **Inert porous regions.** `PorousMedium(porosity, effective_transport_factor)` scales transport in a separator
  matrix without a solid phase.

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
- an electrode (`electrodes`), only one per edge: two tags that hold the same edge may not both have an electrode, nor both a current density, a flux of one species, a prescribed potential or a bulk. Where the electrolyte potential is prescribed, also
  by a bulk, an electrode or a current density would have no effect and is refused, as is a species flux on a bulk edge;
- a bulk boundary (`bulk`: an `ElectrolyteBulk` with every species' concentration and, optionally, the potential;
  values are numbers or callbacks of the points). With Nernst–Planck the values must be electroneutral to 1e-12;
- a prescribed concentration (`prescribed_concentration`, supporting-electrolyte mode only). Two different concentrations of a species on one
  edge (one may be a bulk's) are refused, and so is a flux of a species where its concentration is prescribed: it would have no effect;
- a prescribed potential (`prescribed_electric_potential`), which is a primary-distribution electrode or a reference;
- a prescribed species flux (`inward_species_flux`, positive into the electrolyte);
- a prescribed current density into the electrolyte (`inward_current_density`, in the Ohmic modes);
- a porous electrode's current collector (`prescribed_electrode_potential`: the solid potential on a tag of the
  region's nodes). The solid is insulated on every other edge;
- an outflow (`outflow_boundaries`, with `advection_velocity`).

Prescribed potentials and current densities are numbers or callbacks of the points (and, for current densities, of
the outward normals).

**Discretisation.**
- **Fields:** every unknown is P1. Electrode terms use 3-point Gauss quadrature per edge. Sources and the porous
  reaction a i_n use the edge-midpoint rule (degree 2) per triangle, with its exact derivatives in the Jacobian.
- **Newton:** one monolithic Newton solve with the exact Jacobian and a sparse LU. A backtracking line search halves
  the step until the residual norm falls, at most 30 times. The start is the bulk state, or the previous step's state
  in time; there is no continuation in the applied potential.
  - **The steady start is the zero-overpotential start.** Each porous electrode's solid potential starts at its
    collector's prescribed potential V_k (the mean over the collector). Where no electrolyte potential is given (no
    prescribed electric potential, no bulk potential), the electrolyte starts at the mean over the held electrodes of
    V_k − U_k. With one held electrode every overpotential then starts at zero, and a common shift of every potential
    moves the start with it. A solid without a collector (set by a current or floating) starts at its U plus the
    electrolyte's start potential. A start at 0 V put an electrode with U far from 0 V far from its solution: with
    U = 3.9 V and a 3.6 V collector the factorisation was singular, and U = 0.5 to 2 V took 12 to 41 iterations where
    it now takes 3. The cell of collectors 0 and 3.6 V lowered by 3.6 V (−3.6 and 0 V, U kept) was singular
    with the electrolyte started at 0 V, and now gives the unshifted currents to 6e-15. With several held electrodes
    the mean of V_k − U_k is only a start: one electrode with a much larger overpotential than the others still starts
    far from its solution.
  - **A transient run** starts from the given initial state (each porous solid at 0 V). Only if its first step stops
    there (Newton's error or a singular factorisation) is that step solved once more from the zero-overpotential start,
    the concentrations at their initial state. `first_step_restarted` on the result says so; a second stop is raised
    as it is, with `first_step_restarted = True` on the error, and `first_attempt` gives why the first attempt stopped.
    Later steps start from the previous one. Measured on the electrochemistry tests and the shipped examples (the
    porous electrode tests below aside): the converged calls that give an electrolyte potential are bit-identical
    (265 steady, 29 transient). Without one, steady calls changed by at most 7.1e-10 (21 of 103), in no more
    iterations, and restarted transient runs by at most 9.3e-12; runs that converge from 0 V are bit-identical.
  - **Iterations of the new start and the rounding floor: registered, not met.** "No call takes more iterations" holds
    for the calls above only. In the porous electrode tests, `test_ep6b_manufactured_three_ions` takes 3 → 4
    iterations in each of its five steady calls (the start; results within 1.58e-10 relative), and
    `test_ep2_tafel_limit` at 1.0 takes 14 → 17 and 11 → 18 (the rounding floor; within 9.8e-13);
    `test_ep4_current_split_and_conservation` changes by at most 1.0e-13 in the same iterations. In ep2 the floor
    raises the scale that also weights the line search, which then accepts shorter steps while the iterate is far from
    the solution; the stopping test does not delay the stop. Weighting the line search by the rows' own scales instead
    stopped two other cells at their first iteration, so the line search was not changed.
  - **A step may have more than one solution.** The potentials are algebraic, so where the backward-Euler step has a
    single solution the start does not choose it. Kinetics whose product speeds up its own reaction can give a step
    two solutions, one with a concentration below zero and a current of the wrong sign. Every accepted step is judged:
    a concentration below −1e-3 (`NEGATIVE_STEP`) times the largest initial concentration is clearly negative. On a
    restarted first step that is a stop (`ElectrochemistryConvergenceError` with `reason = "negative-concentration"`:
    take smaller steps). On any other step it is a `NegativeConcentrationStepWarning` ("the step may have several solutions; take
    smaller steps; or a stoichiometric number has the opposite sign, so that a reaction consumes a species it should
    produce: check its sign"). A porous electrode whose reduction M + 2e → P has cathodic orders M 1 and P 1, with a 10 s first
    step, restarted to P at −3.84 mol/m³ and +7.4e-4 A/m at a cathodic collector; with 100 steps it gives −0.0586 A/m.
    The rule does not catch every second solution: at a collector 0.4 V below U the same cell reached a positive
    current with P only at −0.008 mol/m³, above the threshold.
  - **A step against two half steps.** Where a step is judged, the same interval is also taken as two half steps
    from the same start, and each electrode is compared. A second solution of the full step is in general not one of
    the halves, and a step too coarse for the current is not reproduced by them either.
    - **Which steps.** The first step, always: after a jump at the start it is the step least likely to be resolved.
      Until 2026-12-24 it was judged only where it was restarted or a species fell by more than half. The step
      after a doubtful judged step: one whose largest estimate is above `CONTINUE_ABOVE` (0.5) times
      `STEP_ERROR_THRESHOLD`, or that disagrees or warns. This goes on until a judged step is quiet. A later
      step where it is longer than twice the reference step
      (`HALVING_GROWTH`; strict, so exact doubling is not judged), or where a species fell by more than half of its
      start of step at a free node. The reference step is the first step, then each later judged step: a judged step
      vouches for steps down to half its length. `halved_steps` lists the judged steps; `first_step_halved` says
      whether the first was one. Other steps solve nothing extra.
    - **The halves.** The first step's first half is solved as the first step is, with its restart rule; a later
      step's halves by plain Newton from the accepted state before it.
    - **The comparison.** Porous electrodes are compared by their faradaic current, boundary electrodes by their
      inward current. They disagree where the currents have opposite signs or differ by more than half of the larger
      (`HALVING_TOLERANCE`, a factor of two). An electrode is skipped when its larger current is within 1e-9 of the
      largest current of any electrode, or within `HALVING_FLOOR` (1e-9) of its own scale: the larger of its exchange
      current (i0 a times its area, or i0 times its edge length) and the step's storage current (n F / dt times the
      largest ∫ε |c_j(t₁) − c_j(t₀)| dA / |ν_j| of its reacting species). 1e-9 of the exchange current is an
      overpotential of about 2.6e-11 V; the measured round-off of a zero current was at most 1.7e-14 of it, and every
      genuine current judged in the tests at least 0.035 of it.
    - **A porous electrode whose current is set** (none of its solid nodes has a prescribed potential: floating, or
      driven by `current_source_density`) is compared by its area-mean solid potential instead, since the problem fixes
      its faradaic current. They disagree when the two are more than ln 2/(max(α_a, α_c) f) apart (35.6 mV at α 0.5
      and 298.15 K): the overpotential change that changes a Tafel current by a factor of two. Measured margins are
      thin: a set current of −0.06 and −0.02 A/m over one 10 s step is flagged at 63.2 and 41.5 mV, and open-circuit
      steps differ by at most 12.4 mV.
    - **The step-doubling estimate.** For each electrode compared by its current, outside the dead band and the
      floor, `step_error_estimates[k][electrode]` is 2 |I − I_half| / |I_half|. Backward Euler is of order p = 1, so
      the full step's error is 2^p/(2^p − 1) times the difference. A judged step that does not disagree but whose
      estimate exceeds `STEP_ERROR_THRESHOLD` (2 %) gets a `StepErrorEstimateWarning` and a state warning ("the step to t = … s:
      the step-doubling estimate of the error of the current at … is … %"). On a first step the warning adds that a
      first step after a jump is always about that wrong and advises graded times. It never refuses. The threshold
      serves a 5 % limit on the true error (`STEP_ERROR_LIMIT`) and was chosen on development cases before a
      held-out judgement ([simcase validation](../simcase/electrochemistry2d.md#a-time-step-against-two-half-steps)).
      The estimate is local: a later step also carries error from earlier steps, and steps that are not judged are
      not estimated.
    - **The outcome.** A disagreement, or halves that stop, on a restarted first step is a stop (`reason =
      "step-halving"`: "the step does not resolve the current; it may be too coarse, or have more than one
      solution"). On any other judged step it is a `StepHalvesWarning` and a state warning ("the step to t = … s and the
      same interval in two half steps disagree at …: … take smaller steps throughout, or refine the steps where the
      current changes"). The halves only judge: the run keeps its own states.
    - **A coarse step and a second solution are not told apart.** A unique step that is merely coarse also disagrees
      with its halves: a thin cell whose current decays over 100 s gives −0.01238 against −0.005777 A/m, and its
      equal steps converge monotonically to −0.002955 A/m. At U = 3.9 V that step is restarted and refused; the same
      physics at U = 0 V warns. The words and the advice are the same for both causes.
    - In the accelerating cell, with the collector 0.4 V below U and one step of 1 to 100 s, every step was refused
      or warned. At 5 s the full step gave +0.0021 A/m and its halves −0.107 A/m; at 10 s +0.0011 against
      +0.00011 A/m. The check doubled to tripled those runs' time (1 s: 5.1 s against 0.7 s, its halves not
      converging). Over [0, 0.001, T] the 1 ms first step is not judged and the long second step converged to the
      anodic state; that step is judged as longer than twice the first, and warned for every T from 1 to 50 s.
    - There is no single safe step size. Over 4 to 64 equal steps, the cathodic answer (−0.06 to −0.12 A/m, P ≥ 0.25)
      was reached at 2.5 s steps over 10 and 20 s, and at most steps of 0.16 s or less, but not at every one of them;
      other step sizes were refused or warned.
    - Cost, measured: over the tests and shipped examples, 2 later steps were judged in 8818 steps, their halves
      0.1 % of the transient time; 400 log-spaced steps of the accelerating cell judged 7 later steps, their halves
      4 % of the run. Judging every first step adds two solves per run: the shipped porous transient (4 steps) makes
      6 solves instead of 4.
  - **Line search.** A line-search trial whose porous kinetics are not finite (the
    Butler-Volmer exponent α f η above 709.8, the largest argument of exp, or a concentration below zero where its order
    makes the current non-finite) is rejected without assembling it: the step is halved, as its non-finite merit did
    before, so the iterates are the same. No non-finite value is summed, so no numpy warning is printed. A stop that
    follows names the last such trial ("...; the last trial ..." or "...; a trial ...").
- **Convergence:** a solve is accepted when the residual of every equation block is at most 1e-10 relative to the size
  of its terms before cancellation (|K||c|, the migration and storage terms). The potential and solid-potential
  rows evaluate K φ on differences within each element (element matrices with exactly zero row sums), so their
  term sizes are |K||Δφ| and an offset in φ does not hide the residual in rounding. While one of these two current
  rows has no terms yet (the solid at a zero start), it takes the other's size. A potential far from 0 V is itself
  held only to eps |φ|, and the conduction turns that into a residual of about eps |K| |φ| that no iterate goes below;
  so each of these two scales is at least the rounding floor of the same terms at the absolute level, 100 eps / 1e-10
  times |K| |φ| (the shared `_rounding_floor` rule), and rounding alone reads at most 1e-12. With both porous electrodes
  set by currents and a solid near 1 or 3.9 V, that floor was 8.4e-10 and 3e-9 of |K||Δφ|, and the solve had stopped
  just above the acceptance; no case that converged before changes (steady and transient calls of the tests:
  bit-identical, one by 1.7e-13). It iterates on towards 1e-13 while
  that still gains a factor of 10, within 50 iterations. Otherwise it raises `ElectrochemistryConvergenceError` with
  the residual history.
- **Time:** backward Euler; the potential is algebraic.
- **Boundary currents and species rates:** they come from the residual at the constrained nodes (a consistent flux),
  so they balance the domain to the solve's tolerance.
  - **Shared nodes.** Where tags meet, each row's residual at the shared node is split by lumped edge measure among
    the tags that prescribe that row, and only those. The current is shared among the tags that prescribe the
    potential, and each species' rate among the tags that prescribe that species.
  - **Zero entries.** A bulk or concentration tag that does not prescribe the potential reports a current of 0, its
    natural condition. A tag reports a rate of 0 for a species it does not prescribe.
  - **The eliminated species.** With Nernst–Planck it has no row of its own. It counts as prescribed by bulk tags and
    by prescribed-potential tags, through which it carries the current.

## API

| Name | What it is |
|---|---|
| `solve_secondary_current_distribution(mesh, *, electrical_conductivity, temperature, electrodes=None, prescribed_electric_potential=None, porous_regions=None, prescribed_electrode_potential=None, inward_current_density=None, current_source_density=None)` | primary and secondary distributions |
| `solve_tertiary_current_distribution(mesh, *, species, temperature, bulk, electrodes=None, transport="nernst-planck", electrical_conductivity=None, prescribed_concentration=None, prescribed_electric_potential=None, inward_species_flux=None, species_source_density=None, initial_concentration=None, time=None, porous_regions=None, prescribed_electrode_potential=None, inward_current_density=None, current_source_density=None, advection_velocity=None, outflow_boundaries=None)` | tertiary distribution; steady, or backward Euler over `time` (`inward_current_density` and the `"electrolyte"` source only in the supporting-electrolyte mode) |
| `Species(name, charge_number, diffusion_coefficient)` | a dissolved species (keyword-only) |
| `ElectrodeReaction(exchange_current_density, electrode_potential=None, anodic_transfer_coefficient=0.5, cathodic_transfer_coefficient=0.5, equilibrium_potential=None, electrons=1, stoichiometry, anodic_orders, cathodic_orders, reference_concentration, kinetics="butler-volmer")` | one electrode reaction (keyword-only); `electrode_potential` is required on an edge tag and absent in a porous electrode |
| `PorousElectrode(specific_interfacial_area, electrical_conductivity, reaction, porosity=1.0, effective_transport_factor=1.0)` | a porous electrode region (keyword-only) |
| `PorousMedium(porosity=1.0, effective_transport_factor=1.0)` | an inert porous region, transport only (keyword-only) |
| `ElectrolyteBulk(concentration, electric_potential=None)` | a bulk boundary (keyword-only) |
| `CurrentDistributionResult` | the fields below |
| `TransientCurrentDistributionResult` | `time` and one `CurrentDistributionResult` per time in `states`; index 0 is the initial state |

`CurrentDistributionResult` fields:
- `electric_potential`: (N,) V.
- `electrode_potential`: (N,) V, the solid potential φ₁; NaN outside the porous electrodes, and `None` without
  them.
- `concentration`: species name → (N,) mol/m³, the eliminated species included.
- `inward_current_per_depth`: edge tag → A/m entering the domain. That is the electrolyte current, plus the solid
  current on a current collector; on an `inward_current_density` tag it is the prescribed total.
- `inward_species_rate_per_depth`: edge tag → {species name → mol/(m s) entering the electrolyte}.
- `inward_current_density`: edge tag → (node ids, A/m²). It is i_n at the nodes of a kinetic electrode, and the
  residual over the lumped edge measure on a prescribed-potential tag.
- `faradaic_current_per_depth`: porous electrode region → A/m, the integral of a i_n (anodic positive: from the solid
  into the electrolyte).
- `maximum_cell_peclet_number` and `volumetric_flow_rate_per_depth` (the discrete ∫∇·u, m²/s): with a velocity,
  else `None`. On an outflow tag, `inward_species_rate_per_depth` is −∫ c_i u·n.
- `iteration_count` and `relative_residual`.
- `rounding_floor_excess`: per current row group (`electric_potential`, the electrolyte's rows; `electrode_potential`,
  the porous solids'), the rounding floor of its terms at the absolute level over its own scale at the solution; above
  1 the floor set the scale. It also gives each porous electrode's solid rows on their own
  (`electrode_potential:<region>`), for the report only (the floor is one for the block).
- `warnings`: above `_rounding_floor.WARN_EXCESS` (1e6, the buoyant engines' threshold), a "rounding limits the
  resolution: ..." message. It names the potential difference and the porous electrode whose own rows have the
  largest excess. It gives the resolution eps |φ| / Δφ when that is finite, and it says the currents through the
  electrode may be wrong or zero. Between 1e6 and 1e10 the review measured current errors of 1e-4 at an excess of
  5.6e7, and up to 1 % at 1.3e10, just above the refusal level. Both electrodes set by currents at U = 3.9 V: 3055, no
  warning; the same cell with a 1e6 S/m solid: 3.1e7 for the right electrode's rows, and the warning.
- **Refused above 1e10** (`ROUNDING_REFUSAL`): an accepted state whose porous electrode's rows have a floor above 1e10
  times their own scale raises `ElectrochemistryConvergenceError` (`reason = "rounding"`): the potential differences
  that carry its current are below the rounding of the potentials. Asking 1e-9 A/m of each electrode at U = 3.9 V was
  accepted at zero current; it is refused now (3.2e10 steady, 1.5e10 transient).
  - **Only where the document drives a current.** A document drives a current if it has any of these:
    - a nonzero prescribed current density, current source, species flux or species source (by its nodal load);
    - offsets that differ by more than 64 eps times the largest potential involved. The offsets are each collector's
      values minus its electrode's U, each kinetic boundary electrode's V_e − U_e, and every given electrolyte
      potential.

    A cell with no drive is accepted at its zero current, with the warning. The cell at U 0.1 / 1 V with collectors 0
    / 0.9 V has an excess of 7.4e306 at zero current. One 1e-6 V off balance is driven and not refused: its excess is
    1.6e7, and its current equals the 1e-4 V cell's, scaled, to 1.4e-7. A current driven only by concentration
    differences is not counted as a drive.

Arrays are read-only, `.units` gives each field's unit, and a `str` for any quantity raises `TypeError`.

**1D problems** run on one-element-high strips (`rectangle_mesh(L, h, nx, 1)`). With insulated top and bottom, the
solution does not depend on y, so the strip's error is the 1D discretisation error; there is no separate 1D solver.
With a volumetric reaction, keep the cells square (h = L/nx). On a strip of fixed height, the cells become taller
than wide as nx grows. The diagonals then made the bottom and top nodes differ, and in EP1 the η error converged at
first order.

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

### Porous electrodes (EP1–EP6)

The cases, references and thresholds were registered before the porous-electrode code.

**References.** They are derived for this validation and coded in `tests/galerkin/porous_electrode_cases.py`. Each
was checked against `scipy.integrate.solve_bvp` before the code. The linear case is the classical Newman–Tobias
porous electrode, and the Tafel case is a tan-type distribution.

**The 1D electrode** on x ∈ [0, L]:
- x = 0 is the separator side: the electrolyte takes the current I in, and the solid is insulated;
- x = L is the current collector: φ₁ = 0, and the electrolyte is insulated.

**Runs.** `tests/galerkin/test_porous_electrode.py` asserts every threshold; none is marked slow. The results were
measured on 2026-12-22 on the code that adds them, Linux x86-64, Python 3.12, under `OPENBLAS_CORETYPE=Haswell` and
`SkylakeX`; every gate holds under both, and the numbers below are Haswell's. The 1D cases run on one row of square
cells, nx = 16 … 256; the 2D cases on the unit square, 8² … 128².

| Id | Case | Gate | Measured |
|---|---|---|---|
| EP1 | Linear kinetics, η = A cosh(νx/L) + B sinh(νx/L); ν = 0.5, 2, 10 × σ/κ = 0.1, 1, 10 | η max ≤ 1e-3 of max\|η\|, order ≥ 1.8; φ₂(0) ≤ 1e-4, order ≥ 1.8; ∫ a i_n = −I to 1e-9 | at most 1.5e-4, orders ≥ 1.97; at most 3.2e-5, orders ≥ 1.98; 3.7e-12: met |
| EP2 | Tafel limit (σ/κ = 1e8, f η ≤ −20.9), i₂ = K tan(βK(L − x)); δ = 1, 10 | f max\|η_h − η\| ≤ 1e-3, order ≥ 1.8; i₂ ≤ 1e-3 of I | 5.1e-6 and 1.6e-4, orders 2.00 and 1.97; 8.6e-7 and 3.3e-5: met |
| EP3 | Separator (κ_s = 3κ, L_s = L) and the EP1 electrode at ν = 2, σ/κ = 1 | as EP1; φ₂ at the interface ≤ 1e-4 | 6.2e-6, order 2.00; 1.7e-6, order 2.00; 2.2e-6: met |
| EP4 | Current split and conservation (EP1 to EP3, EP5) | collector current from the residual and ∫ a i_n each equal I to 1e-9; EP5's two phase balances to 1e-9 | 1.4e-11; 2.3e-16: met |
| EP5 | 2D manufactured, secondary, Butler–Volmer (α_a = 0.4, α_c = 0.6, f\|η\| up to about 4) | φ₁, φ₂ L2 ≤ 1e-3, order ≥ 1.8; H1 order ≥ 0.9 | 5.1e-5 and 8.5e-6, orders 2.00; 1.00 and 1.00: met |
| EP6a | Diffusion through a free and a porous layer in series, ε/τ = 0.1, 0.5 | flux ≤ 1e-9 | 9.1e-13, 2.7e-13: met |
| EP6b | 2D manufactured Nernst–Planck, three ions (z = +2 reacting, −1, −1 eliminated), ε = 0.4, ε/τ = 0.25, Butler–Volmer coupled to φ₁ | every unknown L2 ≤ 1e-3, order ≥ 1.8; H1 order ≥ 0.9 | at most 1.4e-4 (φ₂), orders 2.00; 1.00: met |
| EP6c | Transient porous electrode with the EP6b ions, collector stepped to −50 mV, 128 steps | per step, Δ∫ε c_i − dt (inflow + reaction source) ≤ 1e-10 of ∫ε c_i | 4.6e-16 (c_M falls by 10 %): met |
| EP6d | Electroneutrality in every EP6 run | max\|Σ z c\| ≤ 1e-12 max c | 0: met |

**EP5 and EP6b setup.** φ₁ is chosen with zero normal derivative on the two sides where the solid is insulated. Its
manufactured flux there is zero, and the other two sides prescribe φ₁. The electrolyte has Dirichlet data on two
sides and the manufactured fluxes on the others. EP4 for EP5 integrates the given sources with the solver's
documented rules: the edge-midpoint rule per triangle and 3-point Gauss per edge.

**Injected faults.** Each was made on a scratch copy of the solver, and each is caught by its registered check:
- the reaction source in the solid equation with the wrong sign (EP4; the balance is off by 2.0 of I);
- 1/σ dropped, the solid equipotential while σ is finite (EP1 at σ/κ = 0.1; η errors 0.07 to 0.97);
- ε/τ not applied to the diffusivity (EP6a);
- ε left out of the storage term (EP6c);
- the solid field on every node, with the solid equation and reaction assembled in the separator (EP3; η error 0.94);
- electroneutrality written with \|z_i\| (EP6b and EP6d). It fails here because the eliminated ion shares its sign
  with another.

### Convection (CV1–CV6)

The cases, references and thresholds were registered before the convection code. Amendment 1, also written before the
code, changed two things:
- CV1 gates the concentration profile, and its flux order applies only above a floor;
- CV3 moved to Pe_L = 1e4 with an insulated wall upstream, because the registered inflow corner makes the mean flux
  diverge.

**References** (coded in `tests/galerkin/convection_cases.py`):
- the 1D through-flow profile c = c_b (1 − e^{−Ux/D})/(1 − e^{−Pe}) and its flux U c_b/(1 − e^{−Pe});
- the Lévêque mean flux (3/2) D c_b (γ/(9DL))^{1/3}/Γ(4/3), asymptotic for Pe_L → ∞;
- a manufactured field.

**Runs.** `tests/galerkin/test_electrochemistry_convection.py` asserts every threshold, and CV3 (1.1 million nodes on
its finest level, about 2 minutes and 8 GB) is marked slow. The results were measured on 2026-12-22 on the code that
adds them, Linux x86-64, Python 3.12, under `OPENBLAS_CORETYPE=Haswell` and `SkylakeX`, with the same verdicts under
both.

| Id | Case | Gate | Measured |
|---|---|---|---|
| CV1 | 1D through-flow to the electrode, Pe = 1, 10, 50; nx = n₀·{1, 2, 4, 8}, n₀ = max(8, Pe), max Pe_K ≤ 0.71 | profile ≤ 1e-3, order ≥ 1.8; flux ≤ 1e-4, order ≥ 1.8 where the second-finest error exceeds 1e-10 | 2.6e-6, 5.1e-4, 5.1e-4, orders 2.09; 1.2e-5 and 5.9e-7, orders 2.00 and 1.99; at Pe = 50 the flux error is 2.0e-13 (rounding), no order: met |
| CV1 | Monotonicity, 0 ≤ c_h ≤ c_b at every node | exact | **registered, not met** at Pe = 50 on nx = 400: one node at c_b + 1.20e-13. Pe = 1 and 10 on every level, and Pe = 50 on nx = 50 to 200, are exactly monotone. |
| CV2 | 2D manufactured Nernst–Planck, three ions (z = +2, −1, −1 eliminated), divergence-free swirl at max Pe_K = 1 on the coarsest (U₁) and on the finest level (U₂) | every unknown L2 ≤ 1e-3, order ≥ 1.8; H1 order ≥ 0.9 | U₁: at most 1.6e-4, orders 2.00; H1 1.00. U₂: at most 2.7e-4, orders 2.00; H1 ≥ 1.00: met |
| CV3 | Lévêque, Pe_L = 1e4, insulated wall over L/2 upstream, H = 10 δ; Pe_K ≤ 0.96 inside y ≤ 3δ on all 3 levels | mean flux within 3e-2 of Lévêque; change between the last two levels ≤ 1e-2 | +4.05e-3 (levels: 4.06e-3, 4.05e-3, 4.05e-3); 4.7e-6: met |
| CV4 | Conservation with convection, 128 steps: transient CV1 at Pe = 10, and the CV3 channel with its outflow (Pe_L = 1e3) | per step ≤ 1e-10 of the amount | 1.8e-15 and 2.3e-16: met |
| CV5 | Poiseuille velocity from galerkin's steady Navier–Stokes (Taylor–Hood, at the P1 nodes) against the parabola as a callback, CV3 geometry at Pe_L = 1e3 | electrode currents within 1e-9 | 1.4e-13 (velocities within 1.6e-12): met |

**The CV1 miss.**
- **Cause.** It is rounding in the assembled matrix entries, a result of a post hoc check:
  - the same problem in four other unit scalings (L, D) is exactly monotone;
  - re-solving with other column orderings gives the same excess;
  - refining the residual in long double gives the same excess (4.5e-13, the exact solution of the rounded matrix).
- **Next action.** None planned: the gate stays exact.
- **The test.** It asserts the exact gate wherever it holds. For the one level it prints the measured excess and
  asserts only a ceiling of 1e-12 of c_b, chosen post hoc. That ceiling is not the registered gate; another platform's
  rounding may move the excess.
- **Margins.** Pe = 50 holds the exact gate at nx = 50, 100 and 200 by 0, 4.4e-16 and 5.6e-16 of c_b, which is ulp
  level. Pe = 1 and 10 hold it by at least 6.0e-6.

**CV3 local flux (report).** The local flux D c_h(x, y₁)/y₁ at the first row is first order in y₁. Over the Lévêque
x^{−1/3} law it is 1.007, 0.990, 0.997 and 1.001 at x/L = 0.01, 0.1, 0.5 and 1.

**CV6 (report).** CV1 at Pe = 200√2 gives max Pe_K = 2, 5 and 20 (nx = 100, 40, 10). The Galerkin oscillation shows
as an overshoot: max c_h/c_b = 1.25, 1.82 and 2.49. The minimum stays 0, at the electrode, so the min c_h < 0 that
the registration expected does not appear in this case.

**Injected faults.** Each was made on a scratch copy of the solver, and each is caught by its registered check:
- the advective flux with the wrong sign (CV1; profile errors 0.24 to 1.0);
- the outflow term dropped (CV4; the channel is off by 3.7e-2 per step);
- the velocity components swapped when given as nodal values (CV5; the currents differ by 1.0);
- non-conservative advection: ∫(u·∇c) v in the volume and no outflow term (CV4; the strip is off by 4.3e-2). CV4's
  velocities are divergence-free in every element, so both forms give the same equations at every free node and the
  field moves only by rounding (1.9e-15 and 6.7e-15 of c_b). The fault is caught as an accounting fault, through the
  rates at the Dirichlet tags. Post hoc, as a report: in the CV4 channel with u = (γy(1 + 0.5(x + L/2)/L), 0), whose
  discrete divergence is not zero, the fault moves the field by 0.11 c_b and breaks the balance (9.2e-4 per step,
  against 3.5e-16 without it);
- migration dropped with advection (CV2). Without migration φ leaves the charge equation, and the solve stops on an
  exactly singular Jacobian.

## Limits

- **Dilute solutions only:** no activity coefficients, no concentrated-solution transport and no double layer.
- **One reaction per electrode,** and no homogeneous reactions apart from given sources.
- **Discretisation:** P1 Galerkin with no upwinding. Migration-dominated cases, with large potential drops per element
  over f⁻¹, may need fine meshes.
- **Closed cells:** a cell with no bulk boundary has no steady solution here. Use a bulk boundary or a transient run.
- **Separate parts:** every separate part of the electrolyte needs something that sets each concentration and the potential in it: a prescribed value, an
  electrode whose reaction depends on it, outflow, or, for a concentration in a transient run, the stored amount. A part, or a closed cell, that lacks one is
  refused before the solve, with its place and the names of the unknowns. The test: in the Jacobian the rows of each unknown, added over the part, leave only its balance,
  and nothing is set if these sums are linearly dependent, or if constants added to the unknowns of the part change no equation (a species that no
  reaction depends on, beside one with a prescribed value). Unknowns that no other equation contains are judged by their own equations, so a flow does not hide them. A reaction so slow that rounding errors hide it does not count: a 1 mm cell of 1 S/m held only by an
  exchange current density of 1e-9 A/m² is solved, one of 1e-12 A/m² is refused. Before 2026-12-23 such a part kept its start value as if it were the answer.
- **Porous electrodes:**
  - one reaction per region;
  - no solid-phase diffusion inside particles (no P2D battery model);
  - the effective conductivities and ε/τ are given, not derived from a microstructure;
  - the solid is insulated wherever no current collector is prescribed.
- **Convection:**
  - no stabilisation, so it is accurate only where Pe_K ≤ 1 and the solution varies;
  - the velocity is given, not solved, and not coupled back;
  - near the leading edge of an electrode in a shear flow, the Lévêque flux is integrable but singular, as x^{−1/3}:
    grade the mesh towards that edge. Where the electrode starts at a boundary carrying the bulk concentration, the
    concentration jumps at the corner and the total flux diverges logarithmically under refinement. Put an insulated
    wall upstream, as CV3 does.
- **Planar 2D only.**
