# 2D semiconductor devices (`semiconductor.steady2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/semiconductor2d.md)

[Documentation home](../../README.md)

The type solves steady drift–diffusion in a planar device, per metre of depth, through the public function
[`galerkin.semiconductor.solve_drift_diffusion`](../galerkin/semiconductor.md):
- Poisson's equation with electron and hole continuity;
- Boltzmann statistics, full ionisation and a constant mobility per region;
- SRH and Auger recombination;
- impact ionisation (Chynoweth's local model), in the regions a document lists;
- the Scharfetter–Gummel box method on P1 triangles.

The kind calls only that function and reads only its result classes, so a change of the engine's internal
variables does not change a document.

```python
from simcase import Document, run

diode = run(Document.load("examples/simcase/semiconductor_pn_diode.json"))
diode.currents()["anode"]["inward_current"]   # A/m per point, the equilibrium first; 9.59e-3 A/m at 0.6 V
diode.summary()["contacts"]["anode"]["below_rounding"]
diode.save("out/diode")                       # summary.json, fields.npz and iv.csv
```

A name that starts with "=", "@", a tab or a carriage return is refused (`E-NAME-FORMULA`), because a spreadsheet reads such a cell as a formula; the CSV holds every name exactly as written. A name may start with "+" or "-" (`+x`, `-x face`), and a spreadsheet may read that as a formula too: import the name column as text.

Shipped examples:
- [`semiconductor_pn_diode.json`](../../../examples/simcase/semiconductor_pn_diode.json): an abrupt silicon pn
  diode, 2 µm × 0.1 µm, 1e16 cm⁻³ on both sides, with SRH. The anode is swept over −0.5, 0, 0.2, 0.4 and 0.6 V.
- [`semiconductor_mos_capacitor.json`](../../../examples/simcase/semiconductor_mos_capacitor.json): a p-type
  1e17 cm⁻³ body under a 10 nm oxide (ε_r 3.9). The gate on top (φ_ms = 0 V) is swept over −1, −0.5, 0 and
  0.3 V against an ohmic body contact at the bottom. Its currents are all under their rounding bounds: a
  capacitor carries no steady current. A 20 nm silicon layer of 0.5 nm cells under the oxide resolves the
  accumulation layer at −1 V, and the surface potential is within 0.33 mV of the Poisson–Boltzmann first integral
  at every point. The strip is 0.025 µm wide (the physics is one-dimensional), and its per-depth quantities
  belong to that width. Until 2026-12-23 it was 0.05 µm wide with 10 nm cells there, and 20.6 mV off at −1 V.

## Geometry and grid

The geometry is a version 1 block with one `2d` component:
- `domain` and a `background` material;
- `rect` features, each with a `material` and an optional `element_size`;
- `segment` features on a side of the domain, which become contacts through `boundary_tags`
  (`{"tag": t, "select": {"boundary": {"feature": <segment>}}}`).

The sides `left`, `right`, `bottom` and `top` are boundaries of their own. A region is the background or a rect
by its name; a later rect wins where rects overlap. Any other feature type is refused (`E-SHAPE`), and so is a
rect that leaves the domain.

The mesh is a **tensor grid**, not simcase's region mesh:
- **Grid lines:** the domain's sides, every rect edge and every segment end.
- **Divisions:** between two consecutive lines there are ⌈length / h⌉ equal divisions. They are counted in
  exact rationals from the document's numbers: 0.9 µm at 0.03 µm is 30, where doubles give
  0.9/0.03 = 30.000000000000004 and so 31. h is the smallest `element_size` of the rects that span the
  interval and of the background, falling back to `mesh.element_size`.
- **Node positions:** the interval's ends land exactly on their lines, as galerkin's `layered_rectangle_mesh`
  places them. Each cell is split along one diagonal, as `rectangle_mesh` does.
- **Band refinement:** an `element_size` refines its rect's whole band in x and y.
- **Size limit:** a grid of more than 50,000 nodes is refused before it is built (`E-DOMAIN` at
  `mesh.element_size`).

Why a tensor grid: the box method needs a mesh that is Delaunay for it. Right triangles on axis lines are
Delaunay for it. The engine takes meshine's region meshes too now; this document type does not build them.

## Materials

- **Every material:** `relative_permittivity`. A complex value is refused unless its imaginary part is 0: the
  solve is static.
- **Semiconductor:**
  - `intrinsic_carrier_concentration` (`1/cm^3` or `1/m^3`);
  - `electron_mobility` and `hole_mobility` (`cm^2/(V s)` or `m^2/(V s)`);
  - for SRH, `electron_lifetime` and `hole_lifetime`;
  - for Auger, `electron_auger_coefficient` and `hole_auger_coefficient`;
  - for impact ionisation, `electron_impact_ionisation_coefficient` and `hole_impact_ionisation_coefficient`
    (Chynoweth's `a`, `1/cm` or `1/m`, 0 or more) and `electron_impact_ionisation_critical_field` and
    `hole_impact_ionisation_critical_field` (`b`, `kV/cm` or `V/m`, positive). There are no defaults: published
    silicon sets come from different fits over different field ranges, so the document gives the numbers.
- **Insulator:** `relative_permittivity` only. A carrier property on an insulator's material would not be read
  and is refused (`E-UNREAD`).

## Physics keys

- `temperature`: required, no default.
- `statistics`: required. Only `"boltzmann"` is taken; `"fermi_dirac"` is refused by name (`E-STATISTICS`).
- `insulator_regions`: a list of region names.
- `recombination`: required, in one of two forms:
  - a list from `["srh", "auger"]` applies to every semiconductor region; `[]` means no recombination;
  - an object `{"srh": [regions], "auger": [regions]}` names the regions of each mechanism.

  Each listed mechanism needs its coefficients in the materials of its regions (`E-KEY-MISSING`). A coefficient
  that no listed mechanism reads is refused (`E-UNREAD`).
- `impact_ionisation`: a list of semiconductor region names; absent or `[]` means none. The regions' materials
  need the four coefficients (`E-KEY-MISSING`), and a material whose regions are not listed may not give them
  (`E-UNREAD`). An unknown region is `E-SELECTION-UNKNOWN`, an insulator region `E-UNREAD`. A region not listed
  has none (`a = 0`). Past breakdown the engine can converge to a current held by the series resistance and space
  charge, after very many iterations; a bias point stops after the engine's iteration limit (11,000), as
  `E-SOLVE-STOPPED`. See the engine's [limits](../galerkin/semiconductor.md#limits).
  With a gate contact it takes `alpha` at the field along each carrier's current, so a channel at a small drain
  voltage generates nothing (the engine's amendment 3).
- **`W-AVALANCHE-BREAKDOWN`** (after the solve, at `physics.<name>.impact_ionisation`): a bias point's
  multiplication estimate (`1 / (1 - e int G / I)`) exceeds 1e3, so the point is past avalanche breakdown. The
  current there is limited by the series resistance and space charge, and Chynoweth's local model is outside its
  range. It names the first such point and the last one below. `--strict` stops on it; `accept` acknowledges it.
- **`W-AVALANCHE-CONTACT`** (after the solve, at `physics.<name>.contacts`): an element left out of the generation
  next to an ohmic contact holds `alpha h` above 1e-2, so the depleted region reaches the contact (reach-through) and
  the multiplication in those cells is not counted.
- **`W-AVALANCHE-MESH`** (after the solve, at `mesh.element_size`): fewer than 5 cells lie across the ionisation
  length `1/alpha` at the peak field, so the multiplication is not resolved.
- **`W-AVALANCHE-SHARP-CORNER`** and **`I-AVALANCHE-SHARP-CORNER`** (after the solve, at
  `physics.<name>.impact_ionisation`; registered): a junction corner of the rect doping (a grid node where the
  net doping's sign makes a 1-against-3 or diagonal pattern in the four cells around it; a straight edge of two rects,
  a node beside an insulator cell and the outer border are not corners) ionises at a point whose multiplication
  estimate is at least 1.1, with alpha in the corner's elements at least half of the device's largest. W- when the
  corner's cells are larger than the Debye length of its lighter side (from the net doping of the lighter region next
  to the corner, which the message names): the breakdown voltage was off by about 2 % at 1.7 Debye lengths in the
  case measured (a square p+ corner, 1e24 into 3e22 m^-3, breakdown about 16.5 V: 0.3 V at 40 nm); refine the corner.
  I- when they are smaller: a real corner is rounded and breaks down at a higher voltage, so the sharp value is a
  pessimistic model of the device. Once per run, at its first such point; `--strict` stops on W- (not on I-) and
  `accept` acknowledges it. Documents describe doping by rects and 1D profiles only, so a junction corner in a
  document is sharp; the engine's [rounded-junction results](../galerkin/semiconductor.md#impact-ionisation) give
  rounded ones.
- **Doping** — one of these, not both (`E-CONTRACT`):
  - `doping`: a region table `{region: {"donor_concentration", "acceptor_concentration"}}`.
    - A semiconductor region left out is refused: no zero is assumed, so write `"0 1/cm^3"`.
    - An insulator's doping would not be read and is refused (`E-UNREAD`).
  - `doping_profile`: an erf junction with `type: "erf_junction"`, `peak_net_concentration`, `junction`,
    `transition_length`, `axis` (`"x"` or `"y"`) and `donors` (`"above"` or `"below"`). The net doping is
    N erf((s − s_j)/a), donors where it is positive.
- `contacts: {name: {...}}`:
  - `type`: `"ohmic"` or `"gate"`;
  - `boundary`: a side or a tag;
  - `voltage`: one value or a list;
  - for a gate, `gate_work_function_from_midgap`: required (`"0 V"` is a midgap gate). It is the gate's work
    function minus the semiconductor's intrinsic level (over q): the flat band is at
    `V_g = gate_work_function_from_midgap + psi_bulk`, `psi_bulk = (kT/q) asinh((N_D - N_A)/(2 ni))`. From a textbook
    `phi_ms` (flat band at `V_g = phi_ms`), write `phi_ms - psi_bulk`; in a 1e17 cm^-3 p body at 300 K,
    `psi_bulk` is -0.417 V. The earlier key `work_function_difference` is refused with this conversion
    (`E-KEY-UNKNOWN`).

  The voltage lists are the bias sweep, and all of them have one length (`E-BIAS-LENGTHS`). A single value holds
  through the sweep.
- `method`: `"newton"` (default) or `"gummel"`. `bias_step`: default `"0.05 V"`.
- `accept`: acknowledges a warning, as in the other kinds.

**The sweep.** The engine solves the equilibrium first, with every contact at 0 V. It then ramps all the contacts
together to each point, by steps of at most `bias_step`.

**Refusals** before any solve, each by code and path:
- **Contacts:**
  - `E-CONTACT-MATERIAL`: an ohmic contact with a node on no semiconductor, or a gate touching a
    semiconductor; a connected semiconductor part (joined across cell edges) that touches no ohmic contact, by its
    regions; and semiconductor cells that meet only at a corner (the two diagonal cells semiconductor, the other
    two not), by their regions and the point, since the mesh would conduct through that one node: join them
    across an edge or separate them;
  - `E-CONTACT-SPAN`: a segment that is not part of one side, two contacts that share a node or name one
    boundary, a tag named after a side on a segment that is not that whole side, or one tag on two segments.
- **`E-VALUE-FORM`:** a contact's `voltage` given as an empty list.
- **`E-HETEROJUNCTION`:** two semiconductor regions with different ni that share a grid node, a corner included,
  at `materials.<m>.intrinsic_carrier_concentration`. The message names both regions and the node in
  `length_unit`. The engine does not model heterojunctions.
- **The engine's own `ValueError`s:** `E-VALUE`, with its words kept.

**A sweep that stops.** When a bias step fails after the engine's 8 halvings, the run raises `E-SOLVE-STOPPED` at
`physics.<entry>.contacts`. No result is returned. The words give:
- the failing point with each contact's voltage;
- the last point that converged ("the equilibrium" when none did);
- the engine's message.

**`W-DEGENERATE`.** It is added at `physics.<entry>.doping` when any doping is at or above 1e25 m⁻³. That is
where Boltzmann statistics stop being valid in silicon near 300 K; the engine has no density-of-states input to
check other materials. It is a warning, not a refusal: the threshold is silicon's.

**`W-DEBYE-MESH`.** It is added when a semiconductor region's largest cell spacing exceeds the extrinsic Debye
length of its doping. It names the region, the spacing and L_D, and sits at the element size that sets the
spacing: `mesh.element_size`, the background's or the rect's. It is a warning, not a refusal; `accept`
acknowledges it. The rule and the measured errors are under [Limitations](#limitations).

**`W-DEBYE-MESH` from the solved density.** After the solve, the engine compares, at every node where the bias
has made a layer (`n + p > 2 |N_D − N_A|`), the width of the cells along the potential gradient with the local
Debye length `sqrt(ε k T / (q² (n + p)))`. A run where that ratio exceeds 0.25 at some point gets one
`W-DEBYE-MESH`, naming the first such point, where it is, and a cell size across the layer that would do. It sits
at the element size of the region there. The threshold was chosen from the engine's MOS table (post hoc), then
checked on three MOS cases held out before they ran: every surface potential off by more than 1 mV was warned,
and no case on 0.05 nm cells was. Points between 0.3 and 0.9 mV are warned too. It is a resolution check, not an
error bound. `accept` acknowledges it, as the doping one.

## Results

`SemiconductorRunResult` holds the engine's sweep (`sweep`), the mesh and the grid. Its points are the
equilibrium first, then each bias point.

**Fields** at the nodes, one row per point:
- `electric_potential`;
- `electron_concentration` and `hole_concentration`;
- `electron_quasi_fermi_potential` and `hole_quasi_fermi_potential`;
- `recombination_rate`.

The carrier fields are NaN on insulator nodes, as the engine gives them.

**The summary, per contact and point:**
- the voltage;
- the inward electron, hole and total current (A/m, or A with a `depth`);
- `rounding_bound`, the engine's rounding scale for that current: the rounding of its flux terms plus its share
  of the residual the solve left;
- `below_rounding`, true when |I| ≤ the bound, or when every ohmic contact is held at the same voltage at that point
  (the exact terminal currents are then zero, so any computed current is error).

A current under its bound is rounding noise, not leakage. In the shipped pn diode the equilibrium and 0 V
currents (about 1e-45 and 1e-39 A/m) are flagged for both reasons; the −0.5 V leakage of 1.28e-11 A/m is 4e11 times
its bound of 3.1e-23 A/m. The MOS capacitor's body is its only ohmic contact, so its current (at most 2.5e-45 A/m) is
flagged at every point by the second reason. The summary also gives:
- the current imbalance and its bound (the rounding scales plus 1e-12 of the largest current);
- the potential range;
- the Newton iterations.

**`iv.csv`** has one row per point. For each contact it gives the voltage, the current, the rounding bound and
the flag.

## Validation

[Published problems as documents](published_problems.md) compares this page's documents with published values.

`tests/simcase/test_semiconductor2d.py` and `tests/simcase/test_crosscheck_semiconductor2d_devsim.py` hold the
checks registered before implementation (2026-12-22, with one amendment). Measured on Linux x86-64, Python
3.12, one BLAS thread, 2026-12-22. Every number below is the same under `OPENBLAS_CORETYPE=SkylakeX` and
`Haswell`, except S3 (H2)'s −2 V anode ratio (2.49e11 and 2.51e11). (With the first solver, S5's current at 0.6 V
differed: 1.46e-13 and 1.94e-13; it is now 5.7e-14 under both.)

| Check | Case | Threshold | Measured |
|---|---|---|---|
| S1 | the run against `solve_drift_diffusion` on a mesh the test builds: (a) an abrupt pn strip at two biases; (b) a 2D diode with a partial top contact and a 0.9 µm interval at 0.03 µm, two contacts biased with different lists; (c) a MOS capacitor, 10 nm oxide, φ_ms = −0.3 V | nodes equal; SHA-256 of every field and the bits of every current equal | equal, all three |
| S2 | µm against m; `1/cm^3` against `1/m^3`; `cm^2/(V s)` against `m^2/(V s)`; ns against s; mV against V | byte-identical | identical, all five |
| S3 | the current balance at every point of S1(a, b) and S4; a `depth` of 1 µm | \|Σ I\| ≤ 1e-12 max\|I\| + the rounding bound; depth × the per-depth current exactly | met at every point; exact |
| S3 (H2) | the abrupt strip at −2 V | the flag equals \|I\| ≤ bound (or equal ohmic voltages) | \|I\|/bound 2.5e11 (anode) and 1.5e12 (cathode), not flagged; 0.26 at the equilibrium, flagged [first solver: 325, 105; 0.0098] |
| S4(a) | G1, equilibrium at 1e22 and 1e24 m⁻³ | n p/ni² − 1 ≤ 1e-9; built-in potential ≤ 1e-12 V; currents ≤ 1e-10 I_s | met |
| S4(b) | G2, depletion width at 1e23 m⁻³ | ≤ 1e-3 of the depletion approximation with its 2 V_T term | 2.1e-4 (0 V), 9.0e-5 (1 V), 2.8e-5 (5 V) |
| S4(c) | G3, the long diode's ideal law, 0.10–0.30 V, SRH in the far regions only (the `recombination` object form) | I_0 within 1e-2, \|m − 1\| ≤ 5e-3 | −1.6e-3; 1.4e-4 |
| S4(d) | G10, MOS surface potential, the galerkin test's finest mesh | ≤ 1e-3 V | 2.5e-4 V (−1 V), 6.3e-7 V (0 V), 4.3e-7 V (0.5 V) |
| S5 | DEVSIM 2.13.1's erf-graded diode (the stored record) as a µm document, 100 µm × 0.1 µm, 10 rows | current ≤ 1e-6 relative; ψ ≤ 1e-6 V at every node | 3.1e-8 at −2 V [1.0e-7], ≤ 1e-10 elsewhere; 3.4e-14 V |
| S5 | the same: bottom-row x against the record's | ≤ 1 ulp | **2 ulp: registered, not met.** 303 of 601 differ |
| S6 | every refusal by code and path with no solve started; `E-VALUE`; `E-SOLVE-STOPPED` (the MOS gate at 2 V with the engine held to one Newton iteration after the first point; the quasi-Fermi engine reaches 2 V on that mesh); `W-DEGENERATE` and accepting it; `W-DEBYE-MESH` on coarse table, rect and erf-profile grids and accepting it, none on fine grids or the two examples | all | all 20, and the five cases |

S5's coordinate criterion assumed that the record's nodes come from the nearest doubles of the µm numbers.
The record's 49 µm layer end is 4.9000000000000005e-05 m, 1 ulp above the nearest double, so the equal spacings
inside the first layers round differently. The count is reported, not asserted. The current and potential
criteria hold on these nodes.

Injected faults, each run against its registered check. Each is caught:
- K1, `1/cm^3` read as `1/m^3`: S2. S4(a) is written in `1/m^3` and cannot see it.
- K2, the doping table applied by region order: S1(b), whose table is not in region order.
- K3, the work-function difference with the wrong sign: S1(c). G10 is at φ_ms = 0 V and cannot see it.
- K4, a contact span one grid line too long: S1(b).
- K5, the erf profile with donors and acceptors swapped: S5.
- K6, the heterojunction refusal removed: S6.
- K7, the depth applied twice: S3.
- K8, the first bias point reported as the equilibrium: S1(a).
- K9, the division count from doubles in the document's µm numbers: S1(b). The same count from doubles in metres
  gives 9e-7/3e-8 = 30 exactly, so that variant is right by chance.
- K10, two contacts' voltage lists swapped: S1(b).

## Limitations

- **The grid must resolve the Debye length (`W-DEBYE-MESH`).** The grid is not adapted, and a grid coarser
  than the Debye length or the depletion width gives wrong currents with no error.
  - **The rule.** A semiconductor region is warned when its largest cell spacing, along x or y over the cells it
    holds, exceeds L_D = √(ε k T / (q² N)). N is the region's |N_D − N_A|, or the largest |net| of a
    `doping_profile` at the nodes of its cells, and at least 2 n_i. L_D is 40.9 nm at 1e16 cm⁻³ and 4.09 nm at
    1e18 cm⁻³ in silicon at 300 K.
  - **Why the largest spacing.** A document's element sizes are the same along x and y, and where a junction lies
    in a 2D device is known only after the solve. The rule therefore does not look for the direction normal to a
    junction or a contact. A spacing that is coarse only along a junction is warned too.
  - **Measured.** A symmetric abrupt silicon pn strip, 2 µm long with one row of cells, SRH with 1 µs lifetimes,
    300 K. The anode current's error against a 0.5 nm grid (`h` 1 nm agrees with it to 1e-4 or better):

    | Doping (cm⁻³) | h (µm) | h / L_D | −0.5 V | 0.3 V | 0.6 V | `W-DEBYE-MESH` |
    |---|---|---|---|---|---|---|
    | 1e16 | 0.5 | 12 | +225 % | +67 % | +31 % | yes |
    | 1e16 | 0.05 | 1.2 | +1.5 % | +0.97 % | +0.51 % | yes |
    | 1e16 | 0.01 | 0.24 | −0.01 % | +0.02 % | +0.02 % | no |
    | 1e18 | 0.5 | 122 | +3729 % | +1486 % | +77 % | yes |
    | 1e18 | 0.05 | 12 | +284 % | +137 % | +3.6 % | yes |
    | 1e18 | 0.01 | 2.4 | −21 % | +21 % | +0.22 % | yes |
    | 1e18 | 0.004 | 0.98 | −2.4 % | +4.0 % | +0.04 % | no |
    | 1e18 | 0.002 | 0.49 | +0.10 % | +0.46 % | +0.01 % | no |

    No warning is not a bound on the error: at 0.98 L_D the error is still up to 4 %. Solve again on a finer grid
    and compare the currents.
- **Strong inversion needs fine cells at the oxide.** The shipped
  [`semiconductor_mos_capacitor.json`](../../../examples/simcase/semiconductor_mos_capacitor.json) sweeps the gate
  only to 0.3 V, in depletion. Swept on to 2 V it converges (it stopped at 1.05 V before the engine's Newton solve
  took the symmetric elimination order; the threshold voltage is about 1.3 V, 2 φ_F = 0.83 V plus 0.48 V, the
  depletion charge over the oxide capacitance). The surface potential is within 1e-3 V only with cells of about
  0.1 nm at the interface. The doping's `W-DEBYE-MESH` does not see the layer; the one from the solved density
  (below) does.
  See the engine's [limits](../galerkin/semiconductor.md#limits).
- **n_i does not follow the temperature.** `intrinsic_carrier_concentration` is an input of the material and is
  used as written. `temperature` sets only the thermal voltage k T / q (and so L_D). Changing the temperature
  does not change n_i, the mobilities or the lifetimes; give the values of the temperature solved.
- **Tensor grid only.** Simcase's region mesher (meshine) is not used: the engine refused its meshes when this
  type was written, and takes them now. Curved shapes and polygons cannot be described, and a refinement covers its whole
  band in x and y.
- **No current-density fields.** The engine's public result has contact currents only; a density would have to
  be rebuilt from its internal fluxes, which the kind does not read.
- **No mesh-size setting.** The 50,000-node limit is fixed. A `max_nodes` setting (registered with a default of
  50,000): registered, not met.
- **Impact ionisation in a short channel at a high drain voltage** comes out too high: the local field model does
  not see that carriers need a distance to heat up. See the engine's [limits](../galerkin/semiconductor.md#limits).
- **Engine limits.** Boltzmann statistics only (`W-DEGENERATE` gives silicon's threshold); constant mobility; one
  temperature; steady state; no heterojunctions or tunnelling.
- **Studio:** the [2D physics page](workspace.md#semiconductors-on-the-2d-page) runs it, with the sweep as its slider, n and p on a log scale and the current–voltage graph; Studio's other routes refuse it.
- **No study loops.** The study is `{"type": "single"}`; the bias sweep is the contacts' voltage lists.
