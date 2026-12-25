# Induction heating of a body of revolution (`em.induction_heating_axisymmetric`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/em_induction_heating_axisymmetric.md)

[Documentation home](../../README.md)

`em.induction_heating_axisymmetric` finds the steady temperature of a body of revolution heated by the eddy currents of coaxial
coils or of a uniform axial field. **The coupling is one way: the temperature does not change the electrical conductivity or any
other property.** Where the conductivity changes much over the temperature range, the loss is that of the values you give; a
temperature table or model is refused.

Both steps use one mesh of a version 1 `axisymmetric` component:
[`solve_axisymmetric_eddy_current`](../galerkin/eddy_current_axisymmetric.md) at one frequency, then
[`solve_steady_induction_heat`](../galerkin/induction_heating.md) with the induced loss of each triangle as the heat source. Command
line and Python; Studio's [2D magnetics](workspace.md#2d-magnetics) page runs it. For a `3d` component see [`em.induction_heating3d`](em_induction_heating3d.md).

**Currents and fields are peak values, not rms.** For 10 A rms write 14.14 A; reading a peak as an rms value doubles the heat.

```python
from simcase import Document, run

rod = run(Document.load("examples/simcase/induction_rod_axisymmetric.json"))
rod.joule_power              # W, the induced loss
rod.region_power             # W per region
rod.temperature              # (N,) K
rod.eddy_current, rod.thermal    # galerkin's two results
```

[`induction_rod_axisymmetric.json`](../../../examples/simcase/induction_rod_axisymmetric.json) is a 0.5 mm slice of a 1 mm copper rod in a
long solenoid, 10 A peak at 17.5 kHz, with the outside at 300 K.

## Keys

| Key | Meaning |
|---|---|
| `physics.<n>.frequency` | one value, > 0 Hz |
| `physics.<n>.coils` | `{name: {"region": r, "turn_count": N, "current": I}}`, stranded coils; their material has no conductivity |
| `physics.<n>.applied_magnetic_flux_density` | `{"z": B}`: a uniform axial field, with the coils or instead of them; needs a wall |
| `physics.<n>.prescribed_magnetic_vector_potential` | `{boundary: "0 Wb/m"}`, flux walls; optional without an applied field |
| `physics.<n>.prescribed_temperature` | `{boundary: temperature}` |
| `physics.<n>.inward_heat_flux` | `{boundary: W/m²}`, positive into the body |
| `physics.<n>.convection` | `{boundary: {"heat_transfer_coefficient": h, "ambient_temperature": T}}` |

At least one temperature or positive convection coefficient is needed. Sides without a condition are insulated, and magnetically they are
natural (zero tangential H). `I` and `B` are one value or `{"amplitude", "phase"}` as in
[`em.eddy_current2d`](em_eddy_current2d.md#keys). Coils and conducting bodies are regions of the component; every region that conducts
carries induced currents without being named.

Every material gives a constant `thermal_conductivity`, air included, because heat is solved on the whole mesh. Heat
crosses the air between body and coil by conduction. A void feature (`material: null`) gives the body a surface of its own for convection, but
its border also has zero tangential H: a void between the coil and the body keeps the field out, and a run in which nothing is heated is
refused. `electrical_conductivity` defaults to 0 S/m and a real `relative_permeability` to 1.

## Results

`fields.npz` holds the mesh, the potential, flux density and current density as complex peak phasors, `joule_power_density` per
triangle, `temperature` per node, `heat_flux` per triangle and the nodal heat rates in W over the full revolution. `summary.json`
gives `joule_power` in total and per region, the heat generated and the heat leaving (equal in a steady state), the lowest and
highest temperature, and for each conducting region the skin depth and the elements per skin depth at its surface. Below one element the
run warns with `W-SKIN-DEPTH` ([how it is counted](em_eddy_current2d.md#results)). `W-SATURATION` names iron of a constant permeability above 2 T ([the limit](em_magnetostatics2d.md#iron-past-saturation)).

## Validation

[Published problems as documents](verification_documents.md) compares this page's documents with published values.

`tests/simcase/test_em_induction_heating_axisymmetric.py` holds the checks, registered on 2026-12-23 before the code. The
criteria of P3 were chosen knowing what the existing engine gives on these meshes. Measured on Linux:

| Check | Threshold | Measured |
|---|---|---|
| D1 every array against direct engine calls in SI: a coil; an applied field with convection and a flux | SHA-256 identical | identical |
| D2, D3 other units; the saved files | identical | identical |
| P3 rod in a long solenoid: Joule power (Bessel) and centre temperature rise (quadrature) | ≤ 1.2e-2, then ≤ 3e-3 one halving finer; ≥ 3 times smaller per halving | 8.3e-3, 7.0e-3; 1.9e-3, 1.6e-3; 4.0 to 4.4 times |
| P4 heat out against heat generated | ≤ 1e-9 | 1.3e-12 |
| A3 the warning below one element per skin depth | raised | pass |
| R refusals, 24 cases, temperature-dependent properties among them | code and path | all |

A5, the rod at 1 µm and 1 m radius against 1 mm at the same δ/a to 1e-9: registered, not met. Power and temperature rise differ by up to
1.1e-3, because the mesher's rounding gives another mesh at these scales. Added after that result: both scales stay within P3's 1.2e-2 of the
closed forms (at most 7.8e-3), and scales of 1/64 and 1024, where the mesh is the same, agree to 1e-9.

## Limitations

- One way, constant properties, steady state, and nothing melts: too large a current gives a temperature no solid reaches. The log and `summary.json` say so beside the temperatures; check the maximum against the melting points. Temperature-dependent conductivity in 3D: [3D induction heating](../galerkin/induction_heating_3d.md) (Python).
- The coils are stranded: they carry no loss, and their winding resistance is not modelled.
- No radiation, and no heat source besides the induced loss. Linear magnetic materials; P1 triangles.
