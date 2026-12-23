# 2D semiconductor drift–diffusion (steady)

**English** | [한국어](../../locales/ko/pages/packages/galerkin/semiconductor.md)

`galerkin.semiconductor` solves the steady drift–diffusion equations of a semiconductor device on conforming P1
triangles, in SI units, per metre of depth: Poisson for the electrostatic potential with the electron and hole
continuity equations, Scharfetter–Gummel fluxes on the box method, SRH and Auger recombination, ohmic contacts,
insulated sides and gates on an insulator.

```python
from galerkin.semiconductor import solve_drift_diffusion
```

## Limits

Boltzmann statistics are assumed everywhere. They are not valid in degenerate material, near and above about
1e25 m^-3 in silicon. The solver has no density-of-states input, so it cannot check this: keep the doping and the
carrier densities below that range. The other limits:

- **Small currents.** A contact current is a difference of large majority-carrier fluxes. When it is far below
  `e mu V_T N / h`, for example a reverse leakage, it is limited by rounding. On a 2 um diode with 1e23 m^-3 at
  -2 V the current scatters by about 1e-3 between meshes; a 2D diode's -1 V leakage of 3.7e-9 A/m moves by 3e-15 A/m
  between two bias paths. Each result reports the rounding scale of each contact current
  (`solver["current_rounding_scale_per_depth"]`) next to it.
- **Strong inversion does not converge.** On a MOS capacitor (1e23 m^-3, 10 nm oxide) Newton stops converging
  once the surface is strongly inverted, between 0.6 and 1.3 V of gate bias depending on the mesh and the oxide.
  The finer the mesh, the earlier it fails. The solve then raises `DriftDiffusionConvergenceError` (below).
  Accumulation, depletion and weak inversion converge.
- **Meshes.** The box method needs a Delaunay mesh. galerkin's structured rectangle meshes work. A meshine mesh is
  refused today, because its final mesh keeps a few edges that are not Delaunay; the error names them.
- **Gummel** converges slowly at high current: on a 10 um resistor it does not reach its tolerance at 1 V within
  500 iterations. Newton is the default.

Not covered: Fermi–Dirac statistics, incomplete ionisation, field-dependent mobility and velocity saturation,
band-gap narrowing, heterojunctions, Schottky contacts, interface traps and fixed oxide charge, tunnelling, impact
ionisation, optical generation, transients and small-signal AC, self-heating, axisymmetric and 3D devices, JAX and
PyTorch derivatives. No material values ship: every number is an input.

## Equations

With `V_T = k T / e` and `N = N_D - N_A` (zero in insulators):

    -div(eps0 eps_r grad psi) = e (p - n + N)
    div J_n =  e R,   J_n = e mu_n (n E + V_T grad n)
    div J_p = -e R,   J_p = e mu_p (p E - V_T grad p),   E = -grad psi
    R = (n p - ni^2) / (tau_p (n + ni) + tau_n (p + ni)) + (C_n n + C_p p)(n p - ni^2)

The SRH trap sits at the intrinsic level (`n1 = p1 = ni`). The outputs include the quasi-Fermi potentials
`phi_n = psi - V_T ln(n/ni)` and `phi_p = psi + V_T ln(p/ni)`.

## Discretization

- **Box method.** For an element and its edge `ij`, the coupling is `cot(theta_k)/2`, with `theta_k` the opposite
  angle. Summed over the edge's elements, it is the dual Voronoi edge over the edge length. A node's box is its
  Voronoi cell clipped to the elements: `(h_ij^2 cot theta_k + h_ik^2 cot theta_j)/8` from each element.
- **Fluxes.** Scharfetter–Gummel along each edge, with `B(x) = x/(exp(x) - 1)` and
  `Delta = (psi_j - psi_i)/V_T`:
  `J_n,ij = e mu_n V_T/h_ij [n_j B(Delta) - n_i B(-Delta)]` and
  `J_p,ij = e mu_p V_T/h_ij [p_i B(Delta) - p_j B(-Delta)]`.
  The edge mobility is the coupling-weighted mean over its semiconductor elements.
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

- **Ohmic contacts** hold charge neutrality and equilibrium: `n p = ni^2`, `n - p = N` and
  `psi = V + V_T asinh(N/(2 ni))`.
- **Gates** sit on insulator nodes and hold `psi = V_g - phi`. Here `phi` is the gate's work function minus the
  semiconductor's intrinsic level (over q), and `psi` is measured from the intrinsic level, so the flat band is at
  `V_g = phi + psi_bulk`, `psi_bulk = (kT/q) asinh((N_D - N_A)/(2 ni))`. It is not the textbook `phi_ms` (flat band
  at `V_g = phi_ms`): from that, `phi = phi_ms - psi_bulk`. In a 1e17 cm^-3 p body at 300 K, `psi_bulk` is
  -0.417 V.
- **Every other boundary** is insulated.
- **Currents.** Contact currents come from the assembled carrier residuals at the contact nodes. They are positive
  when conventional current enters the device, and a gate carries none. Their sum vanishes to rounding.
- **Bias ramp.** The solve starts at equilibrium (all contacts at 0 V). It then moves all contacts together,
  linearly in one parameter, to each requested bias point. No contact moves more than `bias_step` (default 0.05 V)
  per step. A step that does not converge is halved, at most 8 times; then `DriftDiffusionConvergenceError` names
  the bias point, the voltages, the smallest step and the largest residual (its equation and node).
- **Newton** (default) works on the scaled `(psi/V_T, n/C0, p/C0)`, `C0 = max(ni, max |N|)`. The potential update
  is damped logarithmically above one `V_T`, and carrier updates are halved until positive. The linear solve
  returns `dn/n` and `dp/p`, with row equilibration.
- **Gummel** alternates the nonlinear Poisson with frozen quasi-Fermi potentials and the two linear continuity
  solves.
- **Convergence.** A step converges when every scaled update is at most 1e-10, or at the rounding floor. The floor
  needs all three: updates at most 1e-7; each update at most 1e-10 or with a running best that has not halved over
  the last 5 iterations; and every node's residual within 100 eps of the sum of its terms' magnitudes. The result reports which (`solver["rounding_floor"]`) and the largest
  residual ratio.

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
| `insulator_regions` | region names solved for Poisson only |
| `ohmic_contacts`, `gate_contacts` | `{boundary node tag: volts or a sequence of volts}`; sequences have one length |
| `work_function_difference` | `{gate tag: phi}` V, the gate's work function from the intrinsic level (see Contacts) |
| `method`, `bias_step` | `"newton"` or `"gummel"`; V |

Refused with a named error: a non-Delaunay mesh; no ohmic contact; an unknown tag; an ohmic contact off the
semiconductor or a gate on it; contacts that share a node; a gate without an insulator; bias sequences of different
lengths; non-positive temperature, ni, mobility, lifetime or permittivity; negative doping or Auger coefficient; a
table missing a region; `ni` that differs across a shared node; text, and live (JAX/PyTorch) values (TypeError).

## Results

`solve_drift_diffusion` returns a `DriftDiffusionSweep`: `.equilibrium` and one `DriftDiffusionResult` per bias
point (indexable and iterable).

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
| `solver` | — | iterations, update norms, `rounding_floor`, residual ratio, current rounding scales, `e integral(R)` |

## Validation

The gates G1–G14 and injections J1–J6 were registered before the code; amendment 1 (before the code) fixed G3's
`ni` and G4's rounding bound; amendment 2 (A8, the rounding floor, *post hoc*) added the floor rule and its
evidence E1–E4, and amendment 2.1 (*post hoc*) defined its flatness test on the running best. Linux container, one BLAS thread; tests in `tests/galerkin/test_semiconductor.py`,
`test_semiconductor_bvp.py` and `test_crosscheck_devsim_diode.py`. Material numbers are test inputs.

| Id | Case | Gate | Measured |
|---|---|---|---|
| G1 | Abrupt pn strip at equilibrium, `N_A = N_D` = 1e22, 1e24 and 1e16 (= ni) m^-3, Newton and Gummel | `n p/ni^2 - 1` ≤ 1e-9; built-in potential within 1e-12 V; currents ≤ 1e-10 I_s | 1.9e-13 at most; exact; 4.8e-14 I_s at most: met |
| G2 | Depletion width, `N_A = N_D` = 1e23, reverse 0, 1, 5, 20 V, against the depletion approximation with its 2 V_T term | ≤ 1e-3 | 2.1e-4, 9.0e-5, 2.8e-5, 7.8e-6 (h = 5 nm; second order): met |
| G3 | Ideal diode law of a long diode, ni = 1e18, 0.10–0.30 V, fit in ln I | I_0 within 1e-2; `|m - 1|` ≤ 5e-3 | -1.6e-3; 1.4e-4: met |
| G4 | Current conservation at every point | `|sum I|` ≤ 1e-12 max I + 64 eps (sum of term magnitudes) | at most 0.13 of the bound: met |
| G5 | Zero current at zero bias, 2D diode with a partial top contact | ≤ 1e-10 I_s | 1.2e-15 I_s on the structured mesh: met. **meshine mesh: registered, not met (the mesh is refused as not Delaunay, which is the correct behaviour)** |
| G6 | Resistor limit, uniform n bar, 0.01, 1, 10 V | within 1e-10 | Newton 9.9e-15, 2.2e-16, 4.4e-16: met; Gummel 1.4e-12 at 0.01 V: met. **Gummel at 1 and 10 V: registered, not met (no convergence within 500 iterations). meshine mesh: registered, not met (refused)** |
| G7 | Observed order, 2D diode with a smooth implant, h to h/8, 0.4 V and -2 V | ≥ 1.8 | current 2.05 and 3.09, potential 2.01 and 2.03: met |
| G8 | scipy `solve_bvp` (tol 1e-8) on the same 1D equations, long diode (inputs chosen post hoc) | current ≤ 1e-3, psi ≤ 1e-4 V, both falling | 0.3 V: 1.9e-5 and 2.4e-6 V, falling as h^2: met. **-2, 0, 0.6 V: registered, not met (solve_bvp does not reach tol 1e-8: residuals 1.5e-6, 7.8e-4, 0.96); against those solutions the differences still fall as h^2 (current 7.1e-6 at -2 V, 2.1e-5 at 0.6 V)** |
| G9 | Stored DEVSIM 2.13.1 values on the same nodes (see below) | current ≤ 1e-6, psi ≤ 1e-6 V | 1.1e-7 (at -2 V), 4.6e-11, 1.3e-13; 1.2e-15 V: met |
| G10 | MOS capacitor, 10 nm oxide, eps_ox 3.9 and 11.7, phi_ms 0 and -0.9 V, against the Poisson–Boltzmann first integral; SRH lifetimes added post hoc | ≤ 1e-3 V on the finest mesh, falling | accumulation, depletion and weak inversion: 2.2e-7 to 9.6e-4 V, falling as h^2: met. **eps_ox 11.7 at -1 V: 1.6e-3 V, registered, not met. Strong inversion (gate 1 and 2 V; with phi_ms -0.9 V from 0.5 V): registered, not met (did not converge)**. Under A8 and 2.1 (post hoc): eps_ox 3.9 at 1 V, ramped from 0 V, converges with 2.2e-3, 6.0e-4, 1.5e-4 V (the finest by the floor rule), but ramped through -1, 0 and 0.5 V the finest level fails at 0.98 V (largest residual 129 eps); 2 V still fails from 0.98–1.27 V |
| G11 | Refusals | named errors | 28 cases: met |
| G12 | OpenBLAS Haswell, SkylakeX (and Sandybridge) kernels | G1–G9 tests pass | 38 tests each: met. macOS and Windows: by the Platform tests run |
| G14 | Bias step 0.05 against 0.0125 V | 1e-8 in every current, 1e-8 V_T in psi | 0.3 and 0.5 V: 1.9e-9 at most, psi 1.6e-15 V_T: met. **-1 V leakage: 7.7e-7, registered, not met (a 2.9e-15 A/m difference, 7000 times below its rounding scale)** |
| J1–J6 | Injections | each fails its gate | J1 central differences: G9 fails (1.4e-1); J2 Einstein × 1.01: G1 fails; J3 hole recombination dropped: G4 fails; J4 log contact potential: G1 fails; J5 Delaunay check off: G11 fails. **J6 barycentric volumes: G9 passes (7.1e-7), registered, not met**; the A3 volume check catches it (post hoc) |
| E1–E4 | A8 evidence (post hoc), with amendment 2.1 | E1 1e-9 V, 1e-8, and a common +10 V offset to 1e-8; E2 1e-6; E3 refused for its residual; E4 1e-9 | E1, E3, E4: met. E2 at 1.3 V: charge 1.7e-12, surface potential 1.3e-12 V: met. **E2 at 2.0 V: registered, not met (does not converge)** |

**Causes and next steps.**
- Strong inversion (G10, E2 at 2 V): the updates stall at 2e-7 to 3e-6 of V_T while every residual is at rounding, and
  the finer the mesh, the earlier it fails. Neither scaling the Newton columns by n and p nor solving for the
  quasi-Fermi updates removes it. The next step is a formulation in the quasi-Fermi potentials throughout.
- Small currents (G14 at -1 V, the scatter at -2 V): a contact current from the contact residual cancels majority
  fluxes, so its precision is the reported rounding scale. A weighted-residual current over the whole device is the
  next step.
- meshine meshes (G5, G6): meshine's final mesh keeps edges that are not Delaunay. The fix belongs to meshine.
- Gummel at high current (G6): its decoupled iteration converges slowly; Newton is the default.
- G8: solve_bvp's collocation does not reach tol 1e-8 at -2, 0 and 0.6 V, in the quasi-Fermi form (the minority
  carriers reaching the contacts give `ln p` a thin layer there) or in Slotboom variables. A graded 1D finite-volume
  reference with its own error estimate is the next step.
- J6: on the stored strip the barycentric and Voronoi volumes differ only per row, and the bottom-row potential
  and current move by 7.1e-7. A strip with a spacing ratio of 1.5 in each layer would show the difference.
- G10 at -1 V with eps_ox 11.7: strong accumulation needs finer cells at the interface; the error falls as h^2
  (1.2e-2, 4.8e-3, 1.6e-3 V).

**Reference tools.**
- scipy's `solve_bvp` runs live in the G8 test.
- DEVSIM 2.13.1 (Apache-2.0; its wheel bundles LGPL-2.1 AMD and UMFPACK) ran once, in its own environment, from the
  hash-pinned requirements beside its generator in `tests/galerkin/reference_values/devsim/`. Its constants are set
  to `scipy.constants`, and it used scipy-openblas32 0.3.34.481.7 for BLAS and LAPACK. Only its numbers are stored.
  The comparison is same-discretization: one row of right triangles is the same box scheme as DEVSIM's 1D box
  method.
