# Transient heat, then thermal stress at every time, on a 3D component (`mechanics.transient_thermoelastic3d`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/mechanics_transient_thermoelastic3d.md)

[Documentation home](../../README.md)

`mechanics.transient_thermoelastic3d` solves transient heat conduction on one `3d` component exactly as
[`thermal.transient3d`](thermal_transient3d.md) does, then quasi-static, small-strain thermoelasticity on the same
mesh at the temperature of every study time, the first included. The solid takes the material constants, the
stress-free temperature and the supports of [`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md). The
coupling is one-way: the deformation adds no heat and changes no thermal property. Linear tetrahedra only, since
the 3D transient heat is P1. The kind is headless.

Face names: for a `layers` body, `left` and `right` are the sides at x min and max, `bottom` and `top` the sides at y min and max, and `z0` and `z1` the ends at z min and max ([face names of a layers body in 3D](geometry_document.md#face-names-of-a-layers-body-in-3d)).

```json
{
  "openphysics": "0.3",
  "name": "Heated strip, stress history",
  "geometry": {"version": 1, "components": {"c": {
    "dimension": "3d", "length_unit": "mm",
    "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 4},
    "background": {"material": null},
    "features": [{"name": "stack", "type": "layers", "z0": 0,
                  "layers": [{"name": "l0", "thickness": 4, "material": "steel"}]}]}}},
  "materials": {"steel": {"thermal_conductivity": "50 W/(m K)", "volumetric_heat_capacity": "3.6e6 J/(m^3 K)",
                          "youngs_modulus": "200 GPa", "poisson_ratio": 0.3,
                          "linear_expansion_coefficient": "12 ppm/K"}},
  "physics": {"s": {"type": "mechanics.transient_thermoelastic3d", "initial_temperature": "300 K",
                    "stress_free_temperature": "300 K", "prescribed_temperature": {"z0": "300 K"},
                    "heat_source_density": "2e8 W/m^3", "heat_source_window": ["0 s", "0.3 s"],
                    "supports": {"left": "roller", "right": "roller", "bottom": "roller", "top": "roller",
                                 "z0": "roller"}}},
  "study": {"type": "transient", "time": {"unit": "s", "values": [0, 0.1, 0.2, 0.3, 0.5, 1.0]}},
  "mesh": {"element_size": "0.5 mm"}
}
```

```python
from simcase import Document, run
result = run(Document.load("strip.json"))
result.time, result.temperature          # (S,) s, (S, N) K
result.displacement, result.stress       # (S, N, 3) m, (S, T, 3, 3) Pa
result.reaction_force_by_support()       # {support: (S, 3) N}
result.save("out/")                      # summary.json, fields.npz, model.json, log.txt
```

## Keys

Every key of [`thermal.transient3d`](thermal_transient3d.md#keys) (geometry, mesh routes, `initial_temperature`,
`prescribed_temperature`, `heat_source_density`, `heat_source_window`, `inward_heat_flux`, `convection`,
`radiation`, the transient `study` with 2 to 200 times), plus:

| Key | Meaning |
|---|---|
| `materials.<m>.youngs_modulus`, `poisson_ratio`, `linear_expansion_coefficient` | as for [`mechanics.thermoelastic3d`](mechanics_thermoelastic3d.md#keys); every used material gives them with `thermal_conductivity` and `volumetric_heat_capacity` |
| `physics.<name>.stress_free_temperature` | required, above 0 K |
| `physics.<name>.supports` | required: `{boundary: "fixed" \| "roller"}`, the [static kind's supports](mechanics_thermoelastic3d.md#supports) and rigid-motion rule |
| `physics.<name>.accept` | `{"W-P1-LOCKING": "reason"}`: acknowledges the warning of [too few elements in bending](mechanics_elasticity3d.md#warning-of-too-few-elements-in-bending) (`W-P1-LOCKING`) |

`element_order`, loads (`traction`, `gauge_pressure`, `body_force_density`, `force`,
`gravitational_acceleration`) and `prescribed_displacement` are refused by name. A refusal of the heat stage
names this kind and keeps `thermal.transient3d`'s path and code.

## Run

1. Mesh once on the route of `thermal.transient3d`.
2. Before any solve: the static kind's size bound, the stored-output bound below, the supports, and the
   rigid-motion rule.
3. Solve the heat with the inputs `thermal.transient3d` builds, so the temperatures are that kind's to the bit
   (`galerkin.transient_heat3d.solve_transient_heat_3d`, consistent capacity, backward Euler).
4. Build one `galerkin.thermoelasticity3d.ThermoelasticOperator3D` and solve it at the temperature of every study
   time. On the direct path (the static kind's rule) the elastic system is factored once for the whole run; each
   time's result equals a fresh `solve_thermoelasticity_3d` to the bit.

Each time passes the static kind's checks: a temperature below 0 K or a nonfinite field is refused, and the free
residual must be at most 1e-8 of that time's thermal load scale.

**Stored-output bound.** S times × (6 N + 19 T) values (displacement and reaction 3 N each, strain and stress 9 T
each, von Mises T) at most 5e7, about 400 MB. A larger run is refused before any solve with `E-MESH-COUNT` at
`mesh.element_size`, in these words (card 1's 12 times under a bound lowered to 1,000 for the test): "mesh.element_size:
12 times × (301 nodes × 6 + 1,132 tetrahedra × 19) = 279,768 stored displacement, reaction, strain and stress
values; the limit is 1,000. Use fewer study times or a larger mesh.element_size."

## Results

Format `mechanics.transient_thermoelastic3d-result-v1`, layout `transient-thermoelastic3d-p1-node-tet-regions-v1`.
`fields.npz` holds the arrays of `thermal.transient3d` (`time`, `temperature`, the heat rates, `stored_heat`; the
fixed-temperature nodes as `thermal_prescribed_node_ids` with `prescribed_temperature`) and, time first:
`displacement` (S, N, 3), `strain` and `stress` (S, T, 3, 3), `von_mises_stress` (S, T), `reaction_force`
(S, N, 3), with the held pairs `prescribed_node_ids` and `prescribed_components`.

`summary.json` has the keys of `thermal.transient3d`'s summary, plus, one value per time:
`maximum_displacement`, `maximum_von_mises_stress`, `maximum_von_mises_stress_by_region`,
`reaction_force_by_support` (`{support: {"unit": "N", "values": [[Fx, Fy, Fz], …]}}`, the
[static rule](mechanics_thermoelastic3d.md#reaction-force-per-support) at each time), `reaction_force` and
`maximum_residual_force`; `rounding`, the largest over the times; and `peak_von_mises_stress` (its value, time, tetrahedron, region and centroid),
`stress_free_temperature`, `supports` and `mechanical_reaction_sign`. The reaction of a fixed bolt hole is not the force of its bolt: see [the force in the bolts of a bracket](mechanics_connections3d.md#the-force-in-the-bolts-of-a-bracket).

## Validation

Registered before the implementation (2026-12-15); `tests/simcase/test_mechanics_transient_thermoelastic3d.py` and
`tests/simcase/test_crosscheck_skfem_transient_thermoelastic3d.py` hold them.

**Case T** (closed form). A 2 × 2 × 4 mm steel box (k 50 W/(m K), C 3.6e6 J/(m³ K), E 200 GPa, ν 0.3,
α 12 ppm/K), initially 300 K, T = 300 K on z0, z1 insulated, rollers on the four sides and z0, stress free at
300 K, a uniform source Q = 2e8 W/m³ from t = 0. With κ = k/C, τ = H²/κ = 1.152 s and λ_n = (2n − 1)π/(2H):

    θ(z, t) = Q/k (H z − z²/2) − Σ_n b_n sin(λ_n z) exp(−κ λ_n² t),   b_n = 2Q / (k H λ_n³).

The first term is the steady solution (θ(0) = 0, θ'(H) = 0). The rest solves the source-free equation with the
same boundary conditions, whose modes are sin(λ_n z), and starts at minus the steady profile. Two integrations by
parts, with θ_s(0) = θ_s'(H) = 0 and θ_s'' = −Q/k, give its sine coefficients
(2/H) ∫₀ᴴ θ_s sin(λ_n z) dz = 2Q/(k H λ_n³). The test sums 400 terms. Every omitted term is at most b_n, since
|sin| ≤ 1 and each exponential ≤ 1, so the truncation error is at most (32/π³) Σ_{n>400} (2n − 1)⁻³ = 4.0e-7 of
the steady maximum QH²/(2k) at any z and t ≥ 0.

The test checks the series itself first: the heat-equation residual by finite differences, θ(0) = 0, θ'(H) = 0 and
θ(·, 0) = 0. Case Tw switches the source off at 0.3τ, with θ_w(t) = θ(t) − θ(t − 0.3τ) after it. The solid at each
time is a laterally constrained slab: σ_xx = σ_yy = −Eαθ/(1 − ν), σ_zz = 0, u_z = ∫₀ᶻ αθ(1 + ν)/(1 − ν) dz (the
series integrated term by term), and x0 carries F = −∫σ_xx dA. The errors e_T, e_u, e_σ and e_F are those of the
[stage-1 layered case](mechanics_thermoelastic3d.md#ten-node-tetrahedra-element_order-2), at each listed time.

| Check | Gate | Measured |
|---|---|---|
| TT0: the temperatures and heat rates of `thermal.transient3d` on the same heat keys (card 1 with a window, case T) | identical bytes | identical |
| TT1: the run against `solve_transient_heat_3d` and `ThermoelasticOperator3D` called directly, a fresh `solve_thermoelasticity_3d` per time, and the run on the mesh and its read-back (card 1) | identical bytes at every time | identical |
| TT2: case T at {0.05, 0.1, 0.2, 0.5, 1}τ, h 0.25 mm, dt τ/160, both routes | e_T ≤ 2e-2, e_σ ≤ 5e-2, e_u ≤ 2e-2, e_F ≤ 2e-2 | e_T ≤ 1.6e-2, e_σ ≤ 3.6e-2, e_u ≤ 1.1e-2, e_F ≤ 1.1e-2 (largest at 0.05τ) |
| TT2: dt τ/20 … τ/160 at 0.2τ, extrude route | slope of e_T ≥ 0.8; slope of e_σ ≥ 0.8 | e_T 0.96; **e_σ 0.26, registered, not met** |
| TT2d (registered 2026-12-22 after that slope): the same runs compared with each other, dt against dt/2 at 0.2τ on the one mesh, largest difference over the finest run's largest value | both orders in [0.8, 1.2], for the temperature rise and for the stress | 0.911, 0.951; 0.911, 0.951 |
| TT2w: case Tw at 0.2, 0.5 and τ | e_T ≤ 2e-2, e_σ ≤ 5e-2; the window's effect at 0.5τ over 10 e_σ | ≤ 7.9e-3, ≤ 3.0e-2; 38.7 e_σ |
| TT3: the last of 41 times up to 50τ against `mechanics.thermoelastic3d` (case T, card 1) | u, σ, reactions ≤ 1e-6 | ≤ 4.9e-13 |
| TT4: scikit-fem 12.0.2 P1 with its own backward Euler, then elasticity at every time, same mesh (card 1, case T) | T, u, σ, reactions per time ≤ 1e-9 | case T ≤ 1.1e-13; **card 1 1.0, registered, not met** (see below); post hoc ≤ 6.0e-13 |
| TT5: no source, every boundary at the stress-free temperature | exact zeros | exact |
| TT6: element_order 2, an unknown support or flux name, loose supports, a missing E, a non-transient study, the output bound | refused before any solve, with code and path | met |
| TT7: case T, 161 times | one factorization | one |

- e_σ at 0.2τ falls from 5.3e-2 to 3.1e-2 as dt goes from τ/20 to τ/160, and levels off. At h = 0.25 mm the
  spatial error of linear tetrahedra (3.0e-2 at τ) is larger than the time error, so the slope measured against the
  closed form flattens. The registration expected this and kept the gate. Compared on one mesh (TT2d), the
  stress converges in time at first order, as the temperature does. e_T, whose spatial error is smaller,
  falls at slope 0.96.
- In TT4 the registered rule divides each time's difference by that time's largest reference value. Card 1 has no
  source before 0.1 ms. There the run's temperature rise is exactly 0 (the solve works on the rise), while
  scikit-fem's is 2e-12 K of rounding (it solves for the absolute 300 K), so those four times give 1.0. After that
  result a run-wide normalisation was added, by the largest reference value over all times (post hoc, gate 1e-9).
  It gives at most 6.0e-13 for card 1 and 3.9e-14 for case T.
- Discriminating power was registered as four defects, injected at the verdict and not committed. Each failed
  registered gates:
  - elastic solves one time behind the heat: TT1, TT2 and TT4 (injected again on 2026-12-22: TT1 and TT2 fail; TT2d
    does not detect it, its orders are 0.989 and 0.995, since a lag of one step is itself first order);
  - every time at the initial temperature: TT1, TT2, TT2w, TT3 and TT4;
  - the source window ignored: TT0, TT1 and TT2w;
  - the first time's reactions reported for every time: TT2, TT3 and TT4.

## Limitations

- One-way coupling: no thermoelastic heat (the Studio CAD route's coupled loop has it), no temperature-dependent
  constants, small strain.
- Linear tetrahedra only; bending-dominated parts lock as in [the static kind](mechanics_thermoelastic3d.md#limitations).
- The [fatigue life](fatigue_life.md) of the stored thermal cycle is on request (`results.fatigue`).
- No loads besides the thermal strain; supports hold zero displacement only.
- The deflection of a thin part that buckles is not solved; `W-THERMAL-BUCKLING` names the time at which it does
  ([Buckling of a thin part](mechanics_thermoelastic3d.md#buckling-of-a-thin-part)).
- The quasi-static solid neglects inertia: valid while the heat time scale is long against the structure's lowest
  period.
- The stored history grows with times × mesh; the bound above refuses what would exceed about 400 MB of arrays.
- Headless; Studio does not run this kind.
