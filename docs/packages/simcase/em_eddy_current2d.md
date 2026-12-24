# 2D eddy currents at a frequency (`em.eddy_current2d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/em_eddy_current2d.md)

[Documentation home](../../README.md)

New to this? Start with the [guided example](em_eddy_current_tutorial.md).

`em.eddy_current2d` solves time-harmonic eddy currents in long solid conductors, per metre of depth, on the material
regions of one version 1 `2d` component. At each frequency it gives the fields and the loss for the document's currents and
applied field, and the series impedance matrix of the conductors. It calls
[`galerkin.eddy_current`](../galerkin/eddy_current.md) (`solve_eddy_current`, `impedance_matrix`) on the region mesh of
the heat documents. Studio's [2D magnetics](workspace.md#2d-magnetics) page opens,
edits values of and runs it.

**Every current and field is a peak value, not rms.** 1 A in the document loses R′/2 per metre; for 1 A rms write
1.414 A. `em.eddy_current3d` and `em.induction_heating3d` use the same rule.

**0 Hz is the limit of a slow sine.** The loss and energy are still averages over a sine of that amplitude, R′I²/2, and a phase does not
scale the current. A direct current of the same value has twice the loss and energy; the summary and the log say so. The matrices
at 0 Hz are the direct-current R′ and L′.

```python
from simcase import Document, run

bars = run(Document.load("examples/simcase/eddy_current_busbar_pair.json"))
bars.frequency                         # (F,) Hz
bars.joule_power_per_depth             # (F,) W/m, the time average
bars.magnetic_flux_density             # (F, triangles, 2) T, complex peak phasors
bars.impedance.resistance_per_length   # (F, n, n) Ohm/m
```

[`eddy_current_busbar_pair.json`](../../../examples/simcase/eddy_current_busbar_pair.json) is two 4 × 4 mm copper bars in a
40 mm flux-wall box, carrying 1 A there and back, at 50 Hz and 2 kHz.

## Keys

| Key | Meaning |
|---|---|
| `physics.<n>.frequency` | one value or `{"unit": "Hz", "values": [...]}`, ≥ 0 Hz, at most 200 |
| `physics.<n>.conductors` | `{name: {"region": r, "current": I}}`, required; without `current` the conductor carries no net current. Every conducting region is named |
| `physics.<n>.prescribed_magnetic_vector_potential` | `{boundary: "0 Wb/m"}`, the flux walls |
| `physics.<n>.return_conductor` | instead of walls: the name of the conductor that carries minus the sum of the other currents |
| `physics.<n>.applied_magnetic_flux_density` | `{"x": B, "y": B}` or one of the two: a uniform field from outside, carried by the walls |
| `physics.<n>.element_order` | 1 (default) or 2 (straight edges) |
| `physics.<n>.core_loss` | optional: the loss law of each core region; see [Core loss](#core-loss) |

**Phase.** A current or field is one value (phase 0) or `{"amplitude": "1 A", "phase": "90 deg"}`: in time
amplitude · cos(2πft + phase), the phasor amplitude · exp(−i phase) of the exp(−iωt) convention. The sine drives of
`em.transient_eddy2d` are amplitude · **sin**(2πft + phase). Phase differences are the same in both types; for the same absolute
phase add 90° there.

**Applied field.** The walls stand for the far boundary: keep them well away from the conductors and from magnetic material.
Sides that are not walls must be normal to the field. The results are totals, applied field included. See
[Uniform applied field](../galerkin/eddy_current.md#uniform-applied-field).

Materials give `electrical_conductivity` (default 0 S/m) and a real `relative_permeability` (default 1). The study is
`{"type": "single"}`.

## Results

`fields.npz` holds the mesh and, with the frequency as first axis, `magnetic_vector_potential` per node, `magnetic_flux_density` and
`current_density` per triangle, `electric_field` and `current` per conductor, the mean loss and energy per metre, and the
impedance, resistance and inductance matrices per metre. Impedance entry (i, j) is the voltage per metre of conductor i for 1 A in
conductor j, Z′ = R′ − iωL′; a return conductor is left out of the matrix. With a component `depth`, `summary.json` also gives
`joule_power` in W and `magnetic_energy` in J.

**Mesh against skin depth.** For each conductor the summary and the log give the skin depth at the highest frequency and the
number of elements per skin depth at the surface: the skin depth over the longest edge of the triangles there. Below 1 the
run warns with `W-SKIN-DEPTH` (`accept` it at `mesh.element_size`; `--strict` ends with 3). Aim for at least 2, and compare with a finer mesh.
The surface here is where a conductor meets another region. Sides on the outer boundary of the model are not counted, so a conductor that
ends there can be too coarse without a warning.

`W-SATURATION` names iron of a constant permeability whose largest |B| in a period is above 2 T ([the limit](em_magnetostatics2d.md#iron-past-saturation)).

## Core loss

The optional `core_loss` block adds the magnetic loss of named regions with [`galerkin.core_loss`](../galerkin/core_loss.md), after the
solve; no field changes. This type and [`em.transient_eddy2d`](em_transient_eddy2d.md#core-loss) take it.
[`eddy_current_core_loss.json`](../../../examples/simcase/eddy_current_core_loss.json) is an example.

```json
"core_loss": {"regions": {"core": {"law": "steinmetz",
  "reference_core_loss_density": "1e4 W/m^3", "reference_frequency": "50 Hz", "reference_magnetic_flux_density": "1 T",
  "frequency_exponent": 1.4, "flux_density_exponent": 2.0}}}
```

| Law | Coefficients |
|---|---|
| `steinmetz` | `reference_core_loss_density`, `reference_frequency`, `reference_magnetic_flux_density` (peak), `frequency_exponent`, `flux_density_exponent` |
| `bertotti` | `reference_hysteresis_loss_density`, `reference_excess_loss_density`, `reference_frequency`, `reference_magnetic_flux_density` (peak), `flux_density_exponent`, and `electrical_conductivity` and `thickness` of one lamination |

- Take the coefficients from your own measurement or a data sheet; the package ships none. Multiply W/kg by the mass density.
- **Sheets thinner than the skin depth.** The classical part of `bertotti` assumes a flux density that is even across a sheet. At the highest
  frequency the run compares `thickness` with the skin depth from the sheet's `electrical_conductivity` and the material's
  `relative_permeability`. Above one skin depth `W-LAMINATION-THICK` says by how much the classical part is too large, and the frequency below which the
  law fits: 0.16 % at 1 skin depth, 14 % at 3.1 and 3.3 times at 9.8. The loss is not corrected, because the hysteresis and excess parts leave
  out the uneven flux as well. Give the material the permeability of the steel; with the default of 1 the skin depth comes out far too long and nothing is
  warned about; the log and the summary say that it was 1. `accept` it at `core_loss.regions.<region>.thickness`.
- A sheet thicker than its region is wide (the shorter side of the box around the region) raises the same warning: usually a thickness in the
  wrong unit. Sheets stacked along the depth of a narrow region can be that thick; the classical part, that of a wide sheet, is then too large.
- The permeability is constant, so the core never saturates: the log and `summary.json` give the largest flux density in the core regions. Electrical
  steel saturates near 2 T and ferrite near 0.4 T; a value above that is no result.
- The core's material has `electrical_conductivity` 0. A region that conducts is refused: its eddy loss is already in the Joule loss, and
  both laws contain eddy loss too.
- The loss is reported beside `joule_power`, never added to it. No stacking factor is applied.
- `fields.npz` gains `core_loss_density` (W/m³ per triangle), its three parts when every law is `bertotti`, and `core_loss_per_depth`;
  `summary.json` gains `core_loss` with the total and each region's.

## Validation

[Published problems as documents](verification_documents.md) compares this page's documents with published values.

`tests/simcase/test_em_eddy2d.py` holds the checks, registered on 2026-12-23 before the code. The criteria of P1 and P2 were chosen
knowing what the existing engine gives on these meshes. Measured on Linux:

| Check | Threshold | Measured |
|---|---|---|
| D1 every array against direct engine calls in SI: walls, return conductor, applied field with phases, P2 at three frequencies | SHA-256 identical | identical |
| D2 the same document in other units | SHA-256 identical | identical |
| D3 the saved files against the run | equal | equal |
| P1 R′ of a round wire against the Bessel form, δ/a = 1 and 0.5, 0.2 mm elements on a 1 mm radius | ≤ 5e-3; ≥ 3 times smaller per halving | 2.7e-3, 3.7e-3; 3.4 to 4.2 times |
| P2 loss of a plate in a parallel applied field against the closed form | ≤ 3e-3; ≥ 3 times smaller per halving | 2.0e-3; 4.0 times |
| P7 two conductors 90° apart against `em.transient_eddy2d` | loss and conductor field ≤ 1e-2 | 1.7e-4, 1.1e-3 (1.6 with the opposite sign of phase) |
| A1 the loss of 1 A peak against R′/2 | ≤ 1e-9 | pass |
| A3 the warning below one element per skin depth | raised, and only then | pass |
| R refusals, 23 cases | code and path | all |

Core loss, `tests/simcase/test_em_core_loss_document.py`:

| Check | Threshold | Measured |
|---|---|---|
| D1 the loss arrays against direct engine calls: both laws here, and in time planar and axisymmetric | SHA-256 identical | identical |
| D5 the field arrays with and without the block | SHA-256 identical | identical |
| P5 a uniform applied field against the law times the area, both laws | ≤ 1e-9 | 6.7e-16 |
| P6 a settled sine in `em.transient_eddy2d`, 100 steps per period, against this type | ≤ 1e-2 | 2.6e-4 |

Thick sheets, `tests/simcase/test_em_core_loss_lamination.py`, registered on 2026-12-23 before the code:

| Check | Threshold | Measured |
|---|---|---|
| L1 the factor of the warning against a sheet solved on a mesh, 1, 3.11 and 9.8 skin depths thick | ≤ 1e-2 | 6.9e-8, 5.0e-6, 5.0e-5 |
| L2 the warning at one frequency: silent at 0.99 skin depths, raised at 1.01 | as stated | pass |
| L3 the warning in time for a settled sine: silent at 0.95, raised at 1.05; its factor at 3.11 against L2's | ≤ 1e-2 | equal to the digits printed |
| L4 the factor of a triangular flux density against its series, 200 steps per period, 1 and 3 skin depths | ≤ 1e-2 | 2.1e-3, 4.2e-3 |
| L5 a sheet thicker than its region: registered as a refusal, a warning since the independent review | told | pass |
| L6 the loss arrays against direct engine calls | SHA-256 identical | identical |

A5, a wire of 1 µm and of 1 m radius against 1 mm at the same δ/a to 1e-9: registered, not met. R′a² differs by up to 9e-4, because
the mesher's rounding gives another mesh at these scales. Added after that result: both stay within P1's 5e-3 of the Bessel form
(4.6e-3, 3.7e-3), and scales of 1/512 and 1024, where the mesh is the same, agree to 1e-9.

## Limitations

- Linear materials, no B-H curve; no stranded coils (axisymmetric: [`em.eddy_current_axisymmetric`](em_axisymmetric.md)).
- No voltage drive: use the impedance matrix.
- Second-order elements have straight edges, so a round conductor stays a polygon.
