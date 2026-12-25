# 2D semiconductor drift–diffusion (steady)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/semiconductor.md)

`galerkin.semiconductor` solves the steady drift–diffusion equations of a semiconductor device on conforming P1
triangles, in SI units, per metre of depth: Poisson for the electrostatic potential with the electron and hole
continuity equations, Scharfetter–Gummel fluxes on the box method, SRH and Auger recombination, impact ionisation
(optional), ohmic contacts, insulated sides and gates on an insulator.

```python
from galerkin.semiconductor import solve_drift_diffusion
```

## Limits

Boltzmann statistics are assumed everywhere. They are not valid in degenerate material, near and above about
1e25 m^-3 in silicon. The solver has no density-of-states input, so it cannot check this: keep the doping and the
carrier densities below that range. The other limits:

- **Small currents.** The fluxes are written in the quasi-Fermi potentials, each stored as a reference voltage
  plus a small deviation, so a reverse leakage far below the majority-carrier flow keeps its digits. On a 2 um
  diode with 1e23 m^-3 at -2 V the contact current (1.04e-11 A/m) agrees to 3e-16 over node renumberings and
  bias paths. Each result reports the rounding scale of each contact current
  (`solver["current_rounding_scale_per_depth"]`) next to it. That check over renumberings and bias paths does not
  see an error that is the same in every run: a solver that drops the reference voltage and stores the plain
  quasi-Fermi potential errs by 2e-2 at the biased contact with a spread of 3e-16 (Q8 (ii) under Validation). The
  rounding scale does see it, and reports that current as below rounding. On that power diode at -150 V the earlier
  solver's anode current (-8.476e-9 A/m) disagreed with its own cathode current by 3e-3; this one's two contacts
  agree to 4e-14 of the current (-8.5009e-9 A/m), and the earlier solver's cathode current agrees with it to 2e-10.
- **Strong inversion needs fine cells at the interface.** On a MOS capacitor (1e23 m^-3, 10 nm oxide) strongly
  inverted at 1 and 2 V, the surface potential is within 1e-3 V of the Poisson–Boltzmann first integral only with
  interface cells of about 0.1 nm or smaller. With a graded 10 nm silicon layer of 0.08, 0.04 and 0.02 nm cells the
  error is at most 0.08 mV and falls as h^2. With uniform 0.5 nm cells it is 0.15–8.5 mV at 1 V and 1.9–15.9 mV
  at 2 V, depending on the oxide and the work function (see "Elimination order" below). The inversion layer's
  Debye length at 2 V is about 0.4–1 nm. After each point the solver checks the cells across such a layer
  against the local Debye length of the solved density and warns once per sweep (see "Resolution check" below).
- **Meshes.** The box method needs a Delaunay mesh. galerkin's structured rectangle meshes work, and so do meshine's,
  whose final mesh is conforming Delaunay. A mesh that is not is refused, and the error names its edges.
- **Gummel** converges slowly at high current: on a 10 um resistor it does not reach its tolerance at 1 V within
  500 iterations. Newton is the default.
- **What `F_c` is not.** It is the local field along the current, so at a high drain voltage it ignores that a
  carrier needs a distance to heat up: in a short channel the body current from impact ionisation comes out too
  high. No reference here checks that case. With gates and a small drain voltage it gives no generation, as it
  should (amendment 3, M1).
- **Impact ionisation is Chynoweth's local-field model.** `alpha` follows the local field, with no dead space
  and no history of the field, and with no temperature dependence. In junctions narrower than about 0.1 µm, the
  distance a carrier needs to gain the ionisation energy is not small next to the depleted width, and the model
  overestimates the multiplication there. Past breakdown the solver can still converge, to a state whose current is
  limited by the series resistance and space charge: on the validation diode at -52 V, `I/I_0` was 1.9e8 after
  about 27,000–54,000 Newton iterations. The registered stop with an error there is not met (A5 under "Impact
  ionisation" below). Instead, a sweep warns once when a point's `multiplication_estimate` exceeds 1e3, and a bias
  point stops after `iteration_limit` Newton iterations (11,000 by default) with
  `DriftDiffusionIterationLimitError`, which holds the points solved before it.
- **Impact ionisation needs the cells to resolve it.** The sweep warns when fewer than 5 cells lie across the
  ionisation length `1/alpha` at the peak field (the validation strip has 31.7 there; with 250 nm cells it has 1.5
  and warns), and when an element left out next to an ohmic contact holds `alpha h` above 1e-2: there the depleted
  region reaches the contact (reach-through), and the multiplication in that cell is not counted. The
  multiplication estimate is the avalanche current over the terminal current, so it does not see breakdown that
  comes from a transistor's gain (an open-base npn) rather than from the ionisation integral. `a` is per metre:
  silicon's values are about 1e7 to 1e8 1/m, and a value given in 1/cm (100 times smaller) gives almost no
  multiplication without any error.
- **Cost.** The quasi-Fermi unknowns take more Newton iterations: a 20,301-node diode ramped to 0.6 V in 12 steps
  takes 185 s and 93 iterations on one core, against 145 s and 69 for the previous solver under the same load
  (28 % slower).

Not covered: Fermi–Dirac statistics, incomplete ionisation, field-dependent mobility and velocity saturation,
band-gap narrowing, heterojunctions, Schottky contacts, interface traps and fixed oxide charge, tunnelling, non-local
impact ionisation (dead space, energy balance), optical generation, transients, self-heating, axisymmetric and 3D devices, JAX and
PyTorch derivatives. No material values ship: every number is an input.

## Equations

With `V_T = k T / e` and `N = N_D - N_A` (zero in insulators):

    -div(eps0 eps_r grad psi) = e (p - n + N)
    div J_n =  e (R - G),   J_n = e mu_n (n E + V_T grad n)
    div J_p = -e (R - G),   J_p = e mu_p (p E - V_T grad p),   E = -grad psi
    R = (n p - ni^2) / (tau_p (n + ni) + tau_n (p + ni)) + (C_n n + C_p p)(n p - ni^2)
    G = (alpha_n |J_n| + alpha_p |J_p|) / e,   alpha = a exp(-b / E_par)   (with impact_ionisation; else G = 0)

The SRH trap sits at the intrinsic level (`n1 = p1 = ni`). The unknowns are `psi` and the quasi-Fermi potentials
`phi_n`, `phi_p`, with `n = ni exp((psi - phi_n)/V_T)` and `p = ni exp((phi_p - psi)/V_T)`; the outputs include
both potentials.

## Discretization

- **Box method.** For an element and its edge `ij`, the coupling is `cot(theta_k)/2`, with `theta_k` the opposite
  angle. Summed over the edge's elements, it is the dual Voronoi edge over the edge length. A node's box is its
  Voronoi cell clipped to the elements: `(h_ij^2 cot theta_k + h_ik^2 cot theta_j)/8` from each element.
- **Fluxes.** Scharfetter–Gummel along each edge, with `B(x) = x/(exp(x) - 1)` and
  `Delta = (psi_j - psi_i)/V_T`:
  `J_n,ij = e mu_n V_T/h_ij [n_j B(Delta) - n_i B(-Delta)]` and
  `J_p,ij = e mu_p V_T/h_ij [p_i B(Delta) - p_j B(-Delta)]`.
  They are evaluated in the algebraically identical form without cancellation,
  `J_n,ij = e mu_n V_T/h_ij n_i B(-Delta) expm1(-dphi_n)` and `J_p,ij = -e mu_p V_T/h_ij p_i B(Delta) expm1(dphi_p)`,
  with `dphi` the quasi-Fermi difference along the edge in `V_T`. The net recombination uses
  `n p - ni^2 = ni^2 expm1((phi_p - phi_n)/V_T)`.
  The edge mobility is the coupling-weighted mean over its semiconductor elements.
- **Impact ionisation, per element** (amendments 2 and 3). Each semiconductor element generates
  `A_e (alpha_n(F_n) |J_n| + alpha_p(F_p) |J_p|) / e`, given to its three nodes by their box pieces (as SRH is).
  - The driving field `F_c` is the component of E (the element's P1 gradient) along the carrier's current density,
    `max(E . J_c / |J_c|, 0)` (amendment 3). Amendment 2 took the whole `|E|` where `E . J_c > 0`; in a junction's
    high-field region the drift current runs along E and the two nearly agree, but under a gate `|E|` is mostly the
    oxide's field across the channel current.
  - `J_c` is each carrier's current vector, fitted by least squares to the element's three edge current densities
    (the Scharfetter–Gummel flux along each edge without the box coupling). Each edge is weighted by its coupling in
    the element, `max(cot, 0)`: an edge facing a right or obtuse angle carries no flux in the box method, so
    continuity does not constrain its density. The fit is exact for any constant current, on any triangle.
  - The registered edge form (the edge field `|psi_j - psi_i| / h_ij` with each edge's flux) made the generation
    0.41 of the correct value where the field crosses the edges at 45 deg, at any mesh size; it is kept only as the
    injection R5.
  - Elements with a node on an ohmic contact add none: a bias step's jump of the contact potential would otherwise
    put a spurious field there in Newton's first iterates. This neglects the ionisation in the cell next to each
    contact, which is neutral unless the depletion reaches it (the contact check warns then).
  - The Jacobian (and the small-signal matrix) has the generation's derivatives, with `d|J|/dJ = 0` at `J = 0`.
    Each Newton call first converges without ionisation, then goes on with it from there.
- **Materials.** Carriers use the semiconductor elements only; Poisson uses every element with its own permittivity.
  Doping enters through the box volumes, from a region table or a callable evaluated at the nodes.
- **Non-Delaunay meshes are refused.** A negative summed coupling breaks the M-matrix property, so the discrete
  carrier densities could turn negative. The solver raises ValueError when a summed coupling (of all elements, or
  of the semiconductor elements alone) is below `-1e-12` times the largest one, or when a box volume is not
  positive. The message names the number of such edges and the worst one. A boundary or region-interface edge
  must not face an obtuse angle.
- **Insulator nodes.** A node that touches no semiconductor element has no carriers: `n`, `p`, the quasi-Fermi
  potentials and `R` are NaN there, and `semiconductor_nodes` is False. A node on a semiconductor–insulator
  interface belongs to the semiconductor, with the volume of its semiconductor elements.

## Contacts and the solution

- **Ohmic contacts** hold charge neutrality and equilibrium: `n p = ni^2`, `n - p = N`,
  `psi = V + V_T asinh(N/(2 ni))` and `phi_n = phi_p = V`.
- **Gates** sit on insulator nodes and hold `psi = V_g - phi`. Here `phi` is the gate's work function minus the
  semiconductor's intrinsic level (over q), and `psi` is measured from the intrinsic level, so the flat band is at
  `V_g = phi + psi_bulk`, `psi_bulk = (kT/q) asinh((N_D - N_A)/(2 ni))`. It is not the textbook `phi_ms` (flat band
  at `V_g = phi_ms`): from that, `phi = phi_ms - psi_bulk`. In a 1e17 cm^-3 p body at 300 K, `psi_bulk` is
  -0.417 V.
- **Every other boundary** is insulated.
- **Currents.** Contact currents come from the assembled carrier residuals at the contact nodes. They are positive
  when conventional current enters the device, and a gate carries none. Their sum vanishes to rounding.
  Each contact also reports a weighted-residual estimate, `sum over edges of J_ij (w_i - w_j)` with `w` harmonic
  (1 on the contact, 0 on the other ohmic contacts), as a cross-check (`solver["weighted_current_per_depth"]`).
- **Rounding scale of a current** (`solver["current_rounding_scale_per_depth"]`) is the sum of two parts, reported
  separately: the rounding of the contact's flux terms (`current_flux_rounding_per_depth`: `64 eps` times the
  relative errors of the density, `B` and the products, plus the absolute error of `dphi` from its operands), and
  the contact's share of the residual the solve left (`current_residual_share_per_depth`: the free nodes'
  `|F_n| + |F_p|` weighted by `w`). The shares of all contacts bound the current imbalance.
  `solver["equal_ohmic_voltages"]` is True when every ohmic contact is held at the same applied voltage: the exact
  terminal currents are then zero, so any computed current is error, whatever its size.
- **Bias ramp.** The solve starts at equilibrium (all contacts at 0 V). It then moves all contacts together,
  linearly in one parameter, to each requested bias point. No contact moves more than `bias_step` (default 0.05 V)
  per step. From the third step of a ramp on, each step starts from a secant predictor: `psi` and the quasi-Fermi
  potentials extrapolated linearly from the last two converged points. In reverse bias a minority carrier's
  `delta` grows by about `dV/V_T` per step, which Newton otherwise covers at about 1 `V_T` per iteration (a 100 um
  power diode swept to -150 V in 1 V steps: 12 s with it, unfinished after 400 s without). A predicted step that does
  not converge is tried again from the last converged state. A step that still does not converge is halved, at most 8
  times. If the sweep still stops, it is run again from equilibrium without the predictor, and only that failure
  raises `DriftDiffusionConvergenceError`, which names the bias point, the voltages, the smallest step and the
  largest residual (its equation and node). Near a turning point, predicted steps can creep up to it and use up
  the halvings where plain steps jump past it. The rerun repeats the plain sweep operation for operation, so a
  sweep that converges without the predictor also converges with it, with the same doubles. Retrying only the
  failed ramp was not enough: on a four-layer thyristor, the plain ramp from the predicted path's last point
  stopped where the plain sweep did not. Near such a point, whether a ramp converges can depend on rounding:
  the same thyristor stops without the predictor on another OpenBLAS kernel.
- **Unknowns.** `psi/V_T` and `phi/V_T = ref + delta` for each carrier. `ref`, fixed for a bias point, is the
  applied voltage of the ohmic contact on the node's majority region: the connected set of nodes, along carrier
  edges, with the same sign of net doping. If that region touches several contacts, `ref` is the nearest one's (in
  edge count; a tie goes to the smallest contact name); with no contact, or zero net doping, `ref` is 0. Then
  `delta` is small where the density is large, and the edge's quasi-Fermi difference keeps its digits. At an
  ohmic contact `delta = V/V_T - ref`.
- **Newton** (default) solves for `(psi, delta_n, delta_p)` in `V_T`, with row equilibration. The update is scaled
  so that no unknown moves by more than 5 `V_T`; the potential update is then damped logarithmically above one
  `V_T`. A trial whose exponent arguments exceed 700 is halved, at most 30 times, and then the step fails.
  Each linear solve uses SuperLU with the minimum-degree order of `A + A^T` and the diagonal as pivots
  (`MMD_AT_PLUS_A`, `diag_pivot_thresh = 0`, `SymmetricMode`). An exactly singular factor takes SciPy's default
  (COLAMD, partial pivoting). A Newton call that stops early (a non-finite step, a singular solve, no admissible
  update) is run again from the same state with the default solve. A call that uses its 50 iterations goes to
  the ramp's halving, and before the ramp gives up, its step is tried once with the default solve.
  `solver["elimination_fallbacks"]` counts these reruns for each point.
- **Gummel** alternates the nonlinear Poisson with frozen quasi-Fermi potentials and, for each carrier, Newton on
  its continuity equation in `delta` with the rest frozen.
- **Convergence.** A step converges when every scaled update is at most 1e-10, or at the rounding floor. The floor
  needs all three: updates at most 1e-7; each update at most 1e-10 or with a running best that has not halved over
  the last 5 iterations; and every node's residual within 100 eps of the sum of its terms' rounding magnitudes (for a flux, the same
  magnitudes as the current's flux rounding). The result reports which (`solver["rounding_floor"]`) and the
  largest residual ratio.

## Inputs

| Argument | Meaning |
|---|---|
| `mesh` | a galerkin `Mesh` in m, Delaunay; regions named when tables or insulators are used |
| `relative_permittivity` | scalar or table over every region |
| `temperature` | K, scalar |
| `intrinsic_carrier_concentration` | m^-3; scalar or semiconductor table (regions that share a node must agree) |
| `electron_mobility`, `hole_mobility` | m^2/(V s); scalar or semiconductor table |
| `donor_concentration`, `acceptor_concentration` | m^-3; scalar, table or callable `(x, y) -> values` at the nodes; None is 0 |
| `electron_lifetime`, `hole_lifetime` | s; both or neither; a table may omit a region (no SRH there) |
| `electron_auger_coefficient`, `hole_auger_coefficient` | m^6/s; None is 0 |
| `impact_ionisation` | None (off), or `{"electron_a", "electron_b", "hole_a", "hole_b"}`: Chynoweth's `a` (1/m, 0 for none) and `b` (V/m, positive) per carrier, each a scalar or a semiconductor table; no defaults |
| `iteration_limit` | with `impact_ionisation`, the most Newton iterations of one bias point; None is 11,000 (`IONISATION_ITERATION_LIMIT`) |
| `insulator_regions` | region names solved for Poisson only |
| `ohmic_contacts`, `gate_contacts` | `{boundary node tag: volts or a sequence of volts}`; sequences have one length |
| `work_function_difference` | `{gate tag: phi}` V, the gate's work function from the intrinsic level (see Contacts) |
| `method`, `bias_step` | `"newton"` or `"gummel"`; V |

Refused with a named error: a non-Delaunay mesh; no ohmic contact; an unknown tag; an ohmic contact off the
semiconductor or a gate on it; contacts that share a node; a gate without an insulator; bias sequences of different
lengths; non-positive temperature, ni, mobility, lifetime or permittivity; negative doping or Auger coefficient; an
`impact_ionisation` table with a key missing or unknown, a negative `a` or a non-positive `b`; an `iteration_limit`
that is not a positive integer, or one without `impact_ionisation`; a table missing a region; `ni` that differs across a shared node; text, and live (JAX/PyTorch) values (TypeError).

## Results

`solve_drift_diffusion` returns a `DriftDiffusionSweep`: `.equilibrium` and one `DriftDiffusionResult` per bias
point (indexable and iterable). With `frequency=`, each result also carries its small-signal admittance
(`small_signal`); see [small-signal AC analysis](semiconductor_small_signal.md).

| Field | Unit | Meaning |
|---|---|---|
| `electrode_potential` | V | the voltage of every contact at this point |
| `electric_potential` | V | at the nodes |
| `electron_concentration`, `hole_concentration` | 1/m^3 | at the nodes, NaN at insulator nodes |
| `electron_quasi_fermi_potential`, `hole_quasi_fermi_potential` | V | at the nodes |
| `recombination_rate` | 1/(m^3 s) | box average at the nodes |
| `semiconductor_nodes` | — | bool mask |
| `inward_electron_current_per_depth`, `inward_hole_current_per_depth`, `inward_current_per_depth` | A/m | per contact; positive enters the device |
| `current_imbalance_per_depth` | A/m | sum over the contacts |
| `solver` | — | iterations, `debye_cell_ratio`, `debye_cell_node` and `debye_length_min` (the resolution check, below), `elimination_fallbacks` (Newton calls rerun with the default elimination order, below), update norms, `rounding_floor`, residual ratio, current rounding scales and their two parts, the weighted-residual currents, `equal_ohmic_voltages`, `e integral(R)`; with `impact_ionisation`, `avalanche_current_per_depth`, `multiplication_estimate` and `ionisation_phase_iterations` (below) |

## Validation

The gates G1–G14 and injections J1–J6 were registered before the code; amendment 1 (before the code) fixed G3's
`ni` and G4's rounding bound; amendment 2 (A8, the rounding floor, *post hoc*) added the floor rule and its
evidence E1–E4, and amendment 2.1 (*post hoc*) defined its flatness test on the running best. The quasi-Fermi
unknowns came with their own gates Q1–Q9, registered before that code with one amendment (the contact value
`delta = V/V_T - ref` and the tie rule); the residual part of the rounding scale and the equal-voltage flag were
decided after the first measurements (*post hoc*). The numbers below are the quasi-Fermi solver's; the first
solver's, where they differ, are in brackets. Linux container, one BLAS thread; tests in
`tests/galerkin/test_semiconductor.py`, `test_semiconductor_bvp.py`, `test_semiconductor_quasi_fermi.py` and
`test_crosscheck_devsim_diode.py`. Material numbers are test inputs.

| Id | Case | Gate | Measured |
|---|---|---|---|
| G1 | Abrupt pn strip at equilibrium, `N_A = N_D` = 1e22, 1e24 and 1e16 (= ni) m^-3, Newton and Gummel | `n p/ni^2 - 1` ≤ 1e-9; built-in potential within 1e-12 V; currents ≤ 1e-10 I_s | 1.9e-13 at most; exact; 4.8e-14 I_s at most: met |
| G2 | Depletion width, `N_A = N_D` = 1e23, reverse 0, 1, 5, 20 V, against the depletion approximation with its 2 V_T term | ≤ 1e-3 | 2.1e-4, 9.0e-5, 2.8e-5, 7.8e-6 (h = 5 nm; second order): met |
| G3 | Ideal diode law of a long diode, ni = 1e18, 0.10–0.30 V, fit in ln I | I_0 within 1e-2; `|m - 1|` ≤ 5e-3 | -1.6e-3; 1.4e-4: met |
| G4 | Current conservation at every point | `|sum I|` ≤ 1e-12 max I + the contacts' rounding scales | met at every point |
| G5 | Zero current at zero bias, 2D diode with a partial top contact | ≤ 1e-10 I_s | 1.2e-15 I_s on the structured mesh and 1.7e-43 I_s on a meshine mesh: met. When first judged the meshine mesh was refused as not Delaunay |
| G6 | Resistor limit, uniform n bar, 0.01, 1, 10 V | within 1e-10 | Newton 9.9e-15, 2.2e-16, 4.4e-16: met; Gummel 1.4e-12 at 0.01 V: met. **Gummel at 1 and 10 V: registered, not met (no convergence within 500 iterations).** On a meshine mesh, refused when first judged, Newton is within 1.1e-16, 1.1e-16 and 1.0e-14 |
| G7 | Observed order, 2D diode with a smooth implant, h to h/8, 0.4 V and -2 V | ≥ 1.8 | current 2.05 and 3.09, potential 2.01 and 2.03: met |
| G8 | scipy `solve_bvp` (tol 1e-8) on the same 1D equations, long diode (inputs chosen post hoc) | current ≤ 1e-3, psi ≤ 1e-4 V, both falling | 0.3 V: 1.9e-5 and 2.4e-6 V, falling as h^2: met. **-2, 0, 0.6 V: registered, not met (solve_bvp does not reach tol 1e-8: residuals 1.5e-6, 7.8e-4, 0.96); against those solutions the differences still fall as h^2 (current 7.1e-6 at -2 V, 2.1e-5 at 0.6 V)** |
| G9 | Stored DEVSIM 2.13.1 values on the same nodes (see below) | current ≤ 1e-6, psi ≤ 1e-6 V | 3.1e-8 (at -2 V) [1.1e-7], 8.2e-11, 5.6e-14; 9.4e-16 V: met |
| G10 | MOS capacitor, 10 nm oxide, eps_ox 3.9 and 11.7, phi_ms 0 and -0.9 V, against the Poisson–Boltzmann first integral; SRH lifetimes added post hoc | ≤ 1e-3 V on the finest mesh, falling | accumulation, depletion and weak inversion: 2.2e-7 to 9.6e-4 V, falling as h^2: met. **eps_ox 11.7 at -1 V: 1.6e-3 V, registered, not met. Strong inversion (gate 1 and 2 V; with phi_ms -0.9 V from 0.5 V): registered, not met** (it did not converge, also with the quasi-Fermi unknowns, Q1; with the symmetric elimination order it converges, and on these uniform meshes the finest level's error is 0.15–8.5 mV at 1 V and 1.9–15.9 mV at 2 V; met on a graded mesh, EO-Q1). Under A8 and 2.1 (post hoc): eps_ox 3.9 at 1 V, ramped from 0 V, converges with 2.2e-3, 6.0e-4, 1.5e-4 V (the finest by the floor rule), but ramped through -1, 0 and 0.5 V the finest level fails at 0.98 V (largest residual 129 eps); 2 V still fails from 0.98–1.27 V |
| G11 | Refusals | named errors | 28 cases: met |
| G12 | OpenBLAS Haswell, SkylakeX (and Sandybridge) kernels | G1–G9 tests pass | Haswell and SkylakeX: the 95 semiconductor tests each, the slow ones too [Sandybridge too: 38 each]: met. macOS and Windows: by the Platform tests run |
| G14 | Bias step 0.05 against 0.0125 V | 1e-8 in every current, 1e-8 V_T in psi | 0.3, 0.5 and -1 V: identical [first solver: 0.3 and 0.5 V 1.9e-9, -1 V 7.7e-7]: met (Q3) |
| J1–J6 | Injections | each fails its gate | J1 central differences: G9 fails (1.4e-1); J2 Einstein × 1.01: G1 fails; J3 hole recombination dropped: G4 fails; J4 log contact potential: G1 fails; J5 Delaunay check off: G11 fails. **J6 barycentric volumes: G9 passes (7.1e-7), registered, not met**; the A3 volume check catches it (post hoc) |
| Q1, Q2 | Strong inversion (G10 at gate 1 and 2 V) and E2 at 2 V with the quasi-Fermi unknowns | as G10 and E2 | **registered, not met**: the ramps stopped at the same biases as before (eps_ox 3.9, phi_ms 0: 1.25, 1.03, 0.97 V [1.36, 1.05, 1.00 V]). The cause was the elimination order; with it Q1 converges (see G10 and EO-Q1) |
| Q4 | Small-current noise: the 2 um diode, 1e23 m^-3, 400 cells, at -2 and +0.5 V, over 3 random node renumberings × bias steps 0.02 and 0.05 V | spread ≤ 1e-6, and within the rounding scale | 3.1e-16 at -2 V, 8.4e-16 at +0.5 V; at most 8e-5 of the scale: met |
| Q5 | No regression | every gate met before stays met | all semiconductor tests pass, the slow ones too: met |
| Q6 | Same scheme as the first solver: G1, G3, G6 and the G9 strip | psi ≤ 1e-12 V; currents within max(1e-10, the first solver's rounding scale) | 9.1e-15 V; 0.25 of the bound at most: met |
| Q7 | Weighted-residual current against the contact current | within the larger of their rounding scales | 1e-3 of it at most: met. The residual part enters both scales, so Q7 checks little beyond the weights |
| Q8 | Injections: (i) the two-product flux; (ii) delta replaced by plain phi; (iii) one weight × 1.01 | (i), (ii) fail Q4; (iii) fails Q7 | (i) spread 4.0e-2 and (iii): met. **(ii) registered, not met**: plain phi errs by 2.0e-2 at the biased contact, alike in every run, so the spread stays 3e-16. Its rounding scale catches it (post hoc): the current falls below its scale (0.07 of it, against 2e11 with delta) |
| Q9 | Cost: the 20,301-node diode ramped to 0.6 V in 12 steps | ≤ 1.5 × 155 s | 185 s, 93 iterations (the first solver 145 s, 69 iterations, under the same load): met |
| E1–E4 | A8 evidence (post hoc), with amendment 2.1 | E1 1e-9 V, 1e-8, and a common +10 V offset to 1e-8; E2 1e-6; E3 refused for its residual; E4 1e-9 | E1, E3, E4: met. E2 at 1.3 V: charge 1.7e-12, surface potential 1.3e-12 V: met. **E2 at 2.0 V: registered, not met (does not converge)** |

**Causes and next steps.**
- Strong inversion (G10, E2 at 2 V, Q1, Q2): the cause was the sparse LU's elimination order, not the stopping
  rule or the hole block's conditioning. With SciPy's default (COLAMD, partial pivoting) a pivot in the inversion
  layer, which is tied to the body by couplings about 1e-15 of those inside it, can be formed by cancelling large
  entries and keep no correct digit. The Newton solve now takes a symmetric minimum-degree order with the diagonal
  as pivots, and strong inversion converges (below). On the uniform meshes of G10 the error at 2 V is still above
  1e-3 V: the cells do not resolve the inversion layer. E2 at 2 V was not run again.
- Small currents: solved by the quasi-Fermi unknowns (G14 at -1 V, Q4).
- meshine meshes (G5, G6): refused when first judged, because meshine's final mesh kept edges that are not Delaunay. It keeps none now, and both gates
  hold (`tests/galerkin/test_semiconductor_meshine_mesh.py`, 2026-12-24).
- Gummel at high current (G6): its decoupled iteration converges slowly; Newton is the default.
- G8: solve_bvp's collocation does not reach tol 1e-8 at -2, 0 and 0.6 V, in the quasi-Fermi form (the minority
  carriers reaching the contacts give `ln p` a thin layer there) or in Slotboom variables. A graded 1D finite-volume
  reference with its own error estimate is the next step.
- J6: on the stored strip the barycentric and Voronoi volumes differ only per row, and the bottom-row potential
  and current move by 7.1e-7. A strip with a spacing ratio of 1.5 in each layer would show the difference.
- G10 at -1 V with eps_ox 11.7: strong accumulation needs finer cells at the interface; the error falls as h^2
  (1.2e-2, 4.8e-3, 1.6e-3 V).

### Elimination order

Registered before code (sha256 `d634306f…`), with amendment 1 (post hoc, after Q1, Q3, Q4 and Q6: the rerun
rule above). A second reviewer found the cause by changing one part at a time. Its table was checked here before
the registration: on G10's uniform strips the default order stops in all 12 runs (0–1.25 V), the symmetric
order reaches 2 V in all 12 (131–194 Newton iterations). Those numbers were known before the gates, so EO-Q6 is
not blind.

| Id | Case | Gate | Measured |
|---|---|---|---|
| EO-Q1 | G10's four cases at 1 and 2 V on a graded 10 nm interface layer, cells 0.08, 0.04, 0.02 nm | ≤ 1e-3 V on the finest level, falling; every point by the 1e-10 rule | 1 V / 2 V on the finest level: 3.9 / 0 0.6 / 3.6 uV, 3.9 / -0.9 3.1 / 9.3 uV, 11.7 / 0 2.8 / 29.5 uV, 11.7 / -0.9 25.5 / 79.6 uV; falling about 4 times per level: met. Reported: uniform 0.5 nm cells (G10 level 4) 0.15 / 1.9, 1.7 / 4.2, 1.5 / 9.3, 8.5 / 15.9 mV |
| EO-Q2 | Every semiconductor test of galerkin, simcase and Studio, slow ones included, Haswell and Sandybridge | no threshold changed | met. Two tests that used strong inversion to make a sweep stop now converge (the MOS document converges to 50 V and -20 V): they stop by an injected Newton limit instead (simcase H3 already did; Studio through a stand-in adapter, as Studio solves in a spawned child). No stored record moves |
| EO-Q3 | The 20,301-node diode to 0.6 V, both orders | time and peak memory ≤ 1.5 × the default order's | 93 s against 99 s; peak RSS 639 against 683 MB; L + U nonzeros 16.8 against 17.6 million: met |
| EO-Q4 | High-injection pn strip at 0.6 and 0.9 V, a 2D npn at V_BE 0.8 V and V_CE 0.1 V, the power diode to -150 V, the 20,301-node diode, both orders | currents within 1e-9 plus their rounding scales; iterations ≤ 1.5 × | currents to 4.5e-16; iterations equal (1.0×, the power diode 713 and 875): met. **Wide-gap diode (ni 1e-4 m^-3), added at approval: registered, not met.** The default order's two contact currents disagree with each other (-1.13e-30 against 7.3e-31 A/m at -1 V, 4e-3 apart at 1 V); the symmetric order's agree to 1e-15 |
| EO-Q5 | The MOS document of `semiconductor.steady2d` | runs and keeps its stored values; to 2 V | met; it reaches 2 V (it stopped at 1.05 V) |
| EO-Q6 | Injection: the default order on EO-Q1 | must fail | stops on level 1 in all four cases (0.001–0.96 V): met |
| EO-Q7 | Fallbacks: a call that stops early; a call that uses its budget; a singular factor | the default solve, double for double; no rerun until the last halving | met |

Reported: under the registered rule (every failed call rerun) the power diode took 913 and 1,025 iterations:
7 calls used all 50 iterations with the symmetric order and failed again with the default. Over every case here,
the reviewer's thyristor included, 49 calls used their whole budget with the symmetric order. 2 of them, on one
thyristor, would have converged with the default order; that sweep converged through the halving, and the last
try covers the rest.

### Resolution check

After each converged point, at the free semiconductor nodes where the bias has made a layer
(`n + p > 2 |N_D − N_A|`), the solver compares the width of the cells along the potential gradient with the local
Debye length `L = sqrt(ε k T / (q² (n + p)))`. `solver["debye_cell_ratio"]` is the largest ratio there (0 with no
layer), `debye_cell_node` is where it is, and `debye_length_min` is the smallest `L` where the ratio exceeds 0.25.
A sweep with such a point gives one `RuntimeWarning`, naming the first point and a cell size across the layer that
would do. It is a resolution check, not an error bound: points of 0.3–0.9 mV are warned too.

Registered before code (sha256 `bfc1384c…`), with two post hoc amendments:
- **Amendment 1:** the cell width along the gradient replaces the longest edge. On G10's one-row strip of 10 nm
  cells the vertical edges had set it, giving ratios of 20–61 on the graded finest mesh at 0.08 mV.
- **Amendment 2:** only layer nodes count (the doping is simcase's `W-DEBYE-MESH`), and the threshold is 0.25, chosen
  from the G10 table. Held-out cases decided whether it ships. They were written and committed before they ran:
  - H1: N_A 1e24 m^-3, 5 nm oxide, gates 1–3 V;
  - H2: a 15 nm oxide;
  - H3: an n-substrate accumulation, gates 0.5–2 V.

  Each was run on interface cells of 1, 0.5, 0.2, 0.1 and 0.05 nm.

| Id | Case | Gate | Measured |
|---|---|---|---|
| D1 | G10's four cases at -1, 0, 0.5, 1, 2 V on the uniform (2, 1, 0.5 nm) and graded (0.08–0.02 nm) strips | every point off by more than 1 mV warned; none of the graded finest level | **threshold 1 (registered): registered, not met.** Points of 1.2–4.2 mV are silent; errors above 1 mV start at ratio 0.38. Threshold 0.25 (amendment 2): met (graded finest at most 0.12) |
| Held out | H1, H2, H3 | as D1, the 0.05 nm mesh silent | warned from 0.9 mV at ratios 0.37–2.6; the 0.05 nm meshes at most 0.20: met |
| D2 | The two shipped examples | no new warning, or a refined mesh | the pn diode: none. The MOS capacitor was warned, and rightly: 20.6 mV off at -1 V. Its 20 nm layer of 0.5 nm cells (and width 0.025 µm) gives at most 0.33 mV: met |
| D3 | A sweep with several warned points | one warning, the first point, the smallest `L` | met |
| D4 | Injection: the doping's Debye length in place of `n + p` | must fail D1 | fails on H3: met |
| D5 | Cost on the 20,301-node diode; every semiconductor test, both kernels | under 2 %; passes | 0.07 %; met |

### Impact ionisation

Registered before code (sha256 `d1e7f6ba…`, approved with changes). Amendment 1 and the post hoc additions were
registered before they ran (sha256 `55bd531f…`), and so were the predictions P1–P4 and P4′.

The reference is independent of the solver: a 1D abrupt p+n junction (N_A 1e25, N_D 1e22 m^-3, ni 1e16 m^-3, tau
1e-7 s, the mobilities of the tests). Its field comes from scipy's `solve_bvp`, with each carrier at its own side's
level. On that field, a pair born at `x` (electrons moving to +x) is multiplied by `M(x) = e^(phi(W) - phi(x)) / D`,
with `phi(x) = int_0^x (alpha_n - alpha_p)` and `D = 1 - e^phi(W) int_0^W alpha_p e^-phi`. `I/I_0` weights `M` by the
depleted region's SRH generation and the two long-diode currents. Breakdown is at `D = 0` (Sze's
`int alpha_n e^-phi = 1`): -51.6962 V.

The coefficients are test inputs: van Overstraeten and de Man (1970), silicon, the holes' low-field range. The solver
runs on a strip of one row of cells and on twice and four times that mesh. The strip is 0.5 µm of p+ in 1 nm cells,
then 4 µm of n in 10 nm cells, then 16 µm in 100 nm cells. `M = I / I_0`, with `I_0` the current with
`impact_ionisation=None`.

| Id | Case | Gate | Measured |
|---|---|---|---|
| A1 | `M` at the biases where the reference gives 1.1, 2, 5, 10 (and 20) | within 1e-2 on the finest mesh, falling | finest: -3.5e-5, -1.0e-4, -3.5e-4, -7.6e-4 (-1.5e-3); about halved per refinement from M = 2 (×1: -1.6e-3 to -6.5e-3): met |
| A2 | `V_BR` from a line in `1/M` at M = 5, 10, 20, taken to 0 | within 1e-2 of the root | -51.7725 V, 1.48e-3: met. The same fit on the reference's `M` gives 1.45e-3: the fit's own error |
| A3 | `impact_ionisation=None` | today's results | every semiconductor test passes on both kernels; a MOS and a p+n sweep (small signal included) are byte-identical: met |
| A4 | Newton iterations of the sweep to M = 10, on against off | at most 3×, both kernels | 2.2× (2,772 against 1,244 on ×1; the same counts on both kernels): met. Reported as 1.7× at first: a first phase that did not converge was left out of the count |
| A5 | Past breakdown | the ramp stops with an error | **registered, not met.** At -52 and -53 V the solver converges, to `I/I_0` of 1.9e8 and 8.1e8, after 53,645 and 24,209 iterations (then uncounted first phases left out). The n side's series resistance (about 1.1e-7 Ω m², 0.3 V at that current) and the space charge give a steady state past breakdown. Instead (post hoc): the warning and the iteration limit below |
| Held out | A generation added on the p+ side within 10 nm of the junction, against `M(0)` (reported) | — | -4.0e-4, -1.2e-3, -2.5e-3 at M = 2, 5, 10; on twice the mesh -2.7e-4, -6.6e-4, -1.3e-3 |
| Held out | A graded junction: `N_A = 1e25 exp(-(x/0.1 um)^2)` into 1e22 (junction at 0.263 µm), on the three meshes | `M` within 1e-2 at M = 2, 5, 10; `V_BR` within 1e-2 | `M` within 3.4e-5 at M = 2–20 on every mesh; `V_BR` -53.0578 V against the root -52.9809 V, 1.45e-3: met |
| Injections | The electrons' coefficients for holes; one Newton call at the M = 2 point without the generation's derivatives | must fail A1; must break A4 | 1.5 off at -35 V (and no M = 10 point); 47 iterations against 13 with them (at M = 5 it does not converge in 50): met |

The graded reference solves the 1D Poisson equation by three-point differences on a 0.2 nm grid, with damped Newton;
halving the grid moves the ionisation integral by 7e-7. It uses the same `M` and the SRH generation, and leaves the
diffusion out. Its root is -52.9809 V.

The reference's `I/I_0` with and without the diffusion currents:

| Reference M | with diffusion | without | diffusion share of `I_0` |
|---|---|---|---|
| 1.1 | 1.100000 | 1.100001 | 1.3e-5 |
| 2 | 2.000000 | 2.000003 | 9.9e-6 |
| 5 | 4.999973 | 4.999984 | 9.3e-6 |
| 10 | 9.999795 | 9.999820 | 9.2e-6 |
| 20 | 20.000416 | 20.000467 | 9.1e-6 |

**Amendment 1 (2026-12-23, post hoc): the reference's multiplication.**
- Registered: `M(x) = exp(-int_x^W (alpha_n - alpha_p)) / (1 - int_0^W alpha_n exp(-int_u^W (alpha_n - alpha_p)) du)`.
- Corrected: the form above, from `dJ_n/dx = (alpha_n - alpha_p) J_n + alpha_p J + G`.
- Both give `1/(1 - alpha W)` for equal coefficients. Only the corrected one gives `e^(int_x^W alpha_n)` without holes,
  and both limits are tests.
- With the registered form, the reference `I/I_0` at the A1 biases is 1.378, 3.360, 6.633, 8.788 and 10.32, and its
  root is -55.33 V. The ×4 solver differs from it by -20 %, -40 %, -25 %, +14 % and +94 %, so A1 would have failed.

**Post hoc additions (registered before they ran).**
- **The result** (with ionisation): `avalanche_current_per_depth` (`e int G`) and
  `multiplication_estimate = 1 / (1 - e int G / I)`, with `I` the largest terminal current. The estimate is NaN where
  no current is above its rounding (the equilibrium) and inf from `e int G >= I`. It agrees with `I/I_0` to 7e-5
  at M 1.1–20 on the three meshes. `ionisation_phase_iterations` holds the iterations without and with ionisation.
- **The breakdown warning.** One `RuntimeWarning` per sweep when an estimate exceeds
  `BREAKDOWN_MULTIPLICATION = 1e3`. On the strip that is `I/I_0 = 1e3`, at -51.6828 V by the reference. It names the
  first such point and the last point below.
- **The iteration limit.** `iteration_limit` (default `IONISATION_ITERATION_LIMIT = 11,000` Newton iterations per
  bias point, ten times the largest count measured below breakdown, 1,068). Past it,
  `DriftDiffusionIterationLimitError`, whose `points` holds the results solved so far.
- **A ramp that fails with ionisation** names it and the last converged estimate. When the rerun without the
  predictor stops at the limit, the first run's error is raised (it got further), with the rerun as a note: P4
  below, post hoc.
- **Contact edges.** Leaving them out neglects the ionisation in the cell next to each ohmic contact. That cell is
  neutral, and its field is about the ohmic drop. Halving the first cell at both contacts moves `M` at M = 2, 5, 10
  by at most 2.5e-6 (registered: under 1e-3).

| Prediction | Case (×1 strip) | Measured |
|---|---|---|
| P1 | sweep to -51.0138 V (M 20): no warning | none; estimates 1.1–19.87: met |
| P2 | plus -52 V, `iteration_limit=1_000_000`: converges, one warning naming -52 V and -51.0138 V | 27,220 iterations; warned once (estimate inf): met |
| P3 | the same with the default limit: the limit error at -52 V, with the equilibrium and five points | as predicted; last converged at -51.80 V: met |
| P4 | the electrons' coefficients for holes, to -43.1612 V: raises before, naming ionisation and an estimate of at least 100 | **raised, but by the limit, with an estimate of 1.013 at -10.1 V: not met.** The rerun without the predictor had reached the limit before the first run's failure point |
| P4′ | the same, after the fix (written before it ran): the convergence error at -40.34 to -40.35 V, estimate of at least 100 | -40.3477 V, estimate 5,275: met |

Also post hoc:
- The field solve runs at `solve_bvp`'s tol 1e-6: at 1e-8 it reaches its node limit, and 1e-4 and 1e-6 agree to
  1e-6 in the ionisation integral.
- The diffusion share of `I_0` is about 1e-5 (table above), not the registered estimate of 2 %.
- Each Newton call converges without ionisation first (above): without it, the finer meshes did not converge.
- The registered `|grad psi|` injection on a 2D diode with a partial contact was not run. Amendment 2 (below) found
  the edge field itself wrong where the field crosses the edges obliquely, replaced it by the element field, and
  gates both forms on a 45 deg strip against the 1D reference (R2, R5).

**Amendment 2 (2026-12-24): generation per element.** Registered before code (sha256 `7eae95b5…`) after the finding
that the edge field makes the generation 0.41 of the correct value where the field crosses the edges at 45 deg, at
any mesh size; an independent review measured `I/I_0` 1.38 where 38.7 is right on such a strip. The fit's edge
weights were changed before the gates ran, after an exploratory run (below). A1–A4 are unchanged: on an aligned strip
the element form gives the edge form's numbers to the last digit.

| Id | Case | Gate | Measured |
|---|---|---|---|
| R1 | A constant current in 12 directions, rebuilt from its edge components on right, obtuse (120 deg) and stretched (100:1) triangles | 1e-12 | met |
| Jacobian | Newton's matrix against central differences, on a mesh whose junction runs along its diagonal | 1e-6 per block | met (about 1e-8) |
| R2 | A strip of right triangles whose legs run at 45 deg to the field (hypotenuses along it, coupling 0); N_A 2e23, N_D 3e22, 1D root -28.6245 V; h = 20, 10, 5 nm | `M` within 1e-2 at M 2, 5, 10 on the finest; `V_BR` within 1e-2 | 5 nm: 9e-5, 5.8e-4, 1.6e-3 (M 20: 3.6e-3), about a quarter per halving: met |
| R5 | Injection: the registered edge form on R2's strip, 20 nm | must fail R2 | M 10 off by more than 0.5: met |
| R4 | A square p+ corner (1e24 into 3e22) on the documents' tensor grid, h = 40, 20, 10 nm: `V_BR` from the 1/M line against the ionisation integral along the diagonal field line of the engine's psi | within 3e-2; mesh change under 1e-2 | **registered, not met.** At 40 nm, 5.3e-2 (points at integral 0.8, 0.9, 0.95). With points at 0.97, 0.985, 0.995 (post hoc): 1.4e-2 at 40 nm, 5.6e-2 at 20 nm, 5.4e-2 at 10 nm. The engine's value is mesh-converged (-17.2515 and -17.2480 V at 20 and 10 nm); the integral's root moves to -16.369 V. See below |
| Held out | A quarter annulus on an unstructured Delaunay mesh, graded radial p+ (r_j 1 µm), against an independent cylindrical reference (root -36.4420 V); h = 40, 20 nm | `V_BR` within 1e-2 | 8.2e-4 and 4.2e-4: met. `M` (reported): +1e-2 to +5e-2 at 40 nm, +2.8e-3 to +7.2e-2 at 20 nm for M 2 to 20 |
| Contact check | Reach-through: the cathode on a 1 µm n layer with 100 nm cells, at -30 V | warns; the A1 meshes do not | met |
| Mesh check | The strip with 250 nm cells across the high field | warns (1.5 cells across 1/alpha); the A1 meshes do not (31.7) | met |

- **The fit's weights** (changed before the gates, after an exploratory run): unweighted, the fit was consistent but
  first order with a large constant on R2's strip: -22 %, -12.8 %, -7.0 %, -3.5 % at M 10 for h = 20, 10, 5 and
  2.5 nm. The edge facing the right angle carries no flux in the box method, so continuity does not constrain its
  density. Weighted by its coupling (0), it drops out: +5.8e-3 at 10 nm, seen before the gate.
- **R4.** In 2D the terminal current is a sum over field lines, and only the worst line reaches the breakdown
  condition. Near its maximum the denominator grows as the square of the distance across the lines, so
  `M ~ (V_BR - V)^(-1/2)`: `1/M^2`, not `1/M`, is straight in V near breakdown, and the measured points follow it
  (a reading after the results, *post hoc*: on the 10 nm mesh, `1/M^2` extrapolates to -16.75 V, 2.3e-2 from the
  integral; it is not a gate, and R4's criterion is unchanged).
  A sharp corner also has a field singularity, smoothed only at the Debye length (about 25 nm here), so the reference
  integral itself moves with the mesh (its root is -16.20, -16.33 and -16.37 V at 40, 20 and 10 nm). A rounded
  junction would avoid both; its registration is written and has not been run.
- **The reference** for R2 is the 1D one above. The review's own reference gives -28.987 V for the same junction.
  The 1.3 % difference is in the hole coefficients: the review used the high-field pair (6.71e7 1/m, 1.693e8 V/m),
  which gives -28.9868 V, and the test inputs here are the low-field pair, which gives -28.6245 V.

**Amendment 3 (2026-12-24): the field along each carrier's current.** Registered before code (sha256
`196198ab…`, with four changes from its review, `9f2f631a…`) after a review found that the element generation
ionised a transistor channel with the oxide's field. Gates were refused with impact ionisation until M1 was met.

| Id | Case | Gate | Measured |
|---|---|---|---|
| M1 | An n-MOS transistor (1 µm channel, 5 nm oxide, body 1e23, n+ 1e25, gate -0.4 V from midgap) at 50 mV drain, gates 1, 2, 3 V | `e int G / I_D` below 1e-3, coupled and on the state without ionisation | 4.3e-7, 2.5e-7, 2.2e-6 (both measures alike): met |
| M4 | Injection: amendment 2's `|E|` on M1's state without ionisation | must fail M1 | 2.05, 7.80, 12.3: met |
| M2 | The cases already run must not move beyond a bound (change 2: the reference gates decide) | A1 and the graded junction 1e-4 in M; R2's errors 2e-4; the annulus 2e-4 in `V_BR` | A1, graded: identical to the last digit (aligned strips): met. **R2 (5 nm): errors -5.8e-4, -2.2e-3, -5.0e-3 at M 2, 5, 10 (amendment 2: 9e-5, 5.8e-4, 1.6e-3), moves up to 6.6e-3: registered, not met;** R2's own gates are met (`V_BR` 1.7e-3). **Annulus `V_BR`: 1.23e-3 at 40 nm (amendment 2: 8.2e-4), a move of 4.1e-4: registered, not met;** 5.1e-4 at 20 nm (4.2e-4), a move of 8.2e-5: met; its gate (1e-2) met, and its M errors are smaller at 40 nm (+8.6e-3 to +1.7e-2). R4 (reported): with the registered measure M is only 1.57–2.02, 1.67–2.27 and 1.68–2.38 at its three points (40, 20, 10 nm); the 1/M line gives -19.84, -18.95, -18.60 V (amendment 2: -17.07, -17.25, -17.25 V) and a 1/M^2 line -17.60, -17.26, -17.12 V; see below |
| M3 | The generation's Jacobian against differences (post hoc method below), on the diagonal junction and on M1's transistor at 2 V | 1e-6 per block | Diagonal junction: every resolved block about 4e-9: met. Transistor: psi columns and the electron blocks 4.8e-9 (at h = 2.5e-7): met. **The hole blocks: registered, not met** (analytic entries up to 1.2e-15 where differences give 2.6e-18; see below) |
| M5 | A `semiconductor.steady2d` document of M1's transistor (its own grid, 2.5 nm cells) | the engine's bits, and M1's bound | the engine's bits, and `e int G / I_D` under 1e-3 (1 V gate, ramped in 0.25 V steps): met |
| M6 | A1's strip with a 10 nm oxide on top and a gate at flat band over the far n side (change 3) | M within 1e-4 of the same mesh without the gate | 8.1e-14 (M up to 8): met |

- **R2 converges at second order with `F_c`** (M 10: -7.4e-2, -2.0e-2, -5.0e-3 at 20, 10, 5 nm), with a larger
  constant than amendment 2's `|E|`, which overstated the field where the fitted current leans off E.
- **M3's comparison (post hoc method; the 1e-6 is unchanged).** The generation's own Jacobian (with ionisation
  minus without) against Richardson-extrapolated central differences (steps h and h/2) of the residual's
  generation part. The plain central difference's own truncation, which falls as h^2 (7.1e-7, 6.7e-9, 6.7e-11 at
  h = 1e-5, 1e-6, 1e-7), exceeded 1e-6 where only the generation acts. Blocks whose entries lie within 100 times
  the differences' rounding floor are left out. The hole blocks of the transistor are entries where the hole
  current is a near-cancellation of two large Scharfetter–Gummel terms: a step of 1e-5 in `delta_p` moves it by
  more than itself, so no difference step checks them.
- **On the unresolved 8 x 8 diagonal junction** (75 nm cells, `W-AVALANCHE-MESH`), the coupled solve with `F_c`
  stops at its iteration limit at -2.3 V, where amendment 2's form converged; the M3 test takes its state from the
  solve without ionisation.
- **R4 under `F_c`.** The registered measure's points (integral 0.8, 0.9, 0.95) lie where M is still 1.6 to 2.4,
  so neither line extrapolates far: 1/M, the wrong law in 2D (above), gives -19.84, -18.95, -18.60 V at 40, 20,
  10 nm; 1/M^2 gives -17.60, -17.26, -17.12 V. An earlier version of this page read the 1/M numbers as the two forms
  reaching different limits; that is not supported. The review's own corner (1e24 into 3e22, its own tensor grid)
  shows the forms closing together as the mesh is refined: at -15 V, M of 2.04, 2.08, 2.07, 2.07 (`F_c`) and 2.79,
  2.17, 2.11, 2.10 (`|E|`) at 40, 20, 14, 10 nm, and from points nearer breakdown a limit near -16.5 to -16.6 V by
  1/M^2. Coarse cells at the corner make `F_c` low and `|E|` high; the carriers smooth the corner's field over the
  Debye length (about 25 nm), so cells below it are needed. Like R2's, the coarse-mesh error of `F_c` is low (the fitted
  current leans off E, and `F_c` counts only its component along it), where amendment 2's `|E|` was high.
- **M6's oxide** itself changes M from A1's strip (1.85 against 2.00 at the M = 2 target): the oxide row carries
  displacement along the strip beside the silicon. The comparison is with the same mesh without the gate.

**Where the numbers come from.** The registered sizes of A1–A4, the graded junction, P3, P4, M1/M4 (three gates),
M3 on the transistor, M5 (2.5 nm cells), M6 (the finest level), the annulus and R4 run in
`studies/semiconductor_avalanche_judgement.py`. Each case stores its numbers with the date and the commit in
`tests/galerkin/data/semiconductor_avalanche_records.json`; the records of this table ran on 2026-12-25.
The tests run one case per gate (A1 and the graded junction on the coarsest level, recomputed against their records
to 1e-6; M1/M4 at the 1 V gate; M6 on the coarsest level; M5 with 5 nm oxide cells; R2, R5 and the injections) and
check the registered gates on the records. Each record holds the sha256 of the engine's two files; once these change,
a test warns that the records are older than the engine. Until the study runs again, the gates checked only on
records (A2, P3, P4, the contact check, M3 on the transistor, the annulus, R4 and the finest levels) are not watched.
Every record ran again on the present engine (2026-12-25) but R4 at 10 nm (about 3.6 hours), whose record is from the
engine before main's dissection order for large systems; the test names it.

**Reference tools.**
- scipy's `solve_bvp` runs live in the G8 test.
- DEVSIM 2.13.1 (Apache-2.0; its wheel bundles LGPL-2.1 AMD and UMFPACK) ran once, in its own environment, from the
  hash-pinned requirements beside its generator in `tests/galerkin/reference_values/devsim/`. Its constants are set
  to `scipy.constants`, and it used scipy-openblas32 0.3.34.481.7 for BLAS and LAPACK. Only its numbers are stored.
  The comparison is same-discretization: one row of right triangles is the same box scheme as DEVSIM's 1D box
  method.
