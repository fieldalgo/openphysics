# Induction heating: eddy-current loss density to steady heat

**English** | [한국어](../../locales/ko/pages/packages/galerkin/induction_heating.md)

New here? Start with the guided example: [First induction heating calculation: a rod in a coil](induction_heating_tutorial.md).

An [axisymmetric eddy-current solve](eddy_current_axisymmetric.md) returns the time-averaged
induced loss of each element as `joule_power_density` (W/m³). `galerkin.induction_heating`
hands that loss to a steady axisymmetric heat solve on the same mesh as an element heat source:
one-way induction heating of a body of revolution by coaxial coils. The conductivity of the
eddy-current solve does not depend on temperature here, and nothing is iterated.

```python
import numpy as np
from galerkin import Mesh, rectangle_mesh
from galerkin.eddy_current_axisymmetric import solve_axisymmetric_eddy_current
from galerkin.induction_heating import solve_steady_induction_heat

base = rectangle_mesh(0.04, 0.04, 40, 40)                  # the (r, z) half plane in metres
r, z = base.nodes[base.triangles].mean(axis=1).T
regions = np.select([r < 0.01, (r > 0.014) & (r < 0.018) & (np.abs(z - 0.02) < 0.01)], [0, 1], default=2)
top = base.boundary_edges["top"]
edges = {**base.boundary_edges, "surface": top[base.nodes[top, 0].max(axis=1) < 0.0101]}   # the billet's end face
mesh = Mesh(base.nodes, base.triangles, base.boundary, edges, regions, ["billet", "coil", "air"])
f, h = 1000.0, 20.0
sigma = {"billet": 5.8e7, "coil": 0.0, "air": 0.0}
k = {"billet": 50.0, "coil": 1.0, "air": 0.03}
wall = {int(n): 293.15 for n in mesh.boundary["right"]}

eddy = solve_axisymmetric_eddy_current(mesh, frequency=f, electrical_conductivity=sigma,
                                       coils={"coil": ("coil", 20)}, current={"coil": 50.0},
                                       prescribed_magnetic_vector_potential={"right": 0.0})
heat = solve_steady_induction_heat(mesh, eddy_current_result=eddy, thermal_conductivity=k,
                                   prescribed_temperature=wall, convection={"surface": (h, 293.15)})
heat.thermal.temperature        # (N,) K
```

## Loss density

On each element `e`,

```text
q_e = 1/2 omega^2 sigma_e int_e |A_phi|^2 2 pi r dS / int_e 2 pi r dS
```

the volume mean of `1/2 sigma |E_phi|^2` (`E_phi = -i omega A_phi`) over the element's ring,
computed with the exact cubic moments of the conductivity mass that the solve assembles. Its
volume integral `sum_e q_e V_e` is `joule_power` to rounding. It is 0 where `sigma = 0` and at
0 Hz. Like `joule_power` it is the induced loss only: the stranded coils carry no eddy currents
and their winding resistance is not modelled, and an impressed `current_density` contributes no
loss of its own. The field is piecewise constant, so it converges to the pointwise loss density in
L2 at first order, while its element means converge at second order (validation below).

Adding `joule_power_density` changed no other output of the eddy-current solver: every array and
number of `solve_axisymmetric_eddy_current` and `coil_impedance_matrix` was compared byte for
byte with the previous version on Linux (four cases: a cylinder with `mu_r` 1 and 100, a coil over
a plate, a manufactured solution with a callback and a region-table impressed current) and was
identical.

## Coupling

`solve_steady_induction_heat(mesh, *, eddy_current_result, thermal_conductivity,
prescribed_temperature, inward_heat_flux=None, convection=None)`

| Argument | Meaning |
|---|---|
| `mesh` | The mesh of the eddy-current solve, or an exact copy. Other coordinates, connectivity or regions are refused; nothing is interpolated. |
| `eddy_current_result` | An `AxisymmetricEddyCurrentResult`. Its `joule_power_density` becomes an `ElementHeatSource`. |
| `thermal_conductivity` | `k > 0` in W/(m K): a scalar or a region table over every region. The heat equation is solved on the whole mesh, air and coils included; give them the conductivity the model needs. |
| `prescribed_temperature` | `{node: K}`. |
| `inward_heat_flux`, `convection` | `{edge tag: W/m², positive in}` and `{edge tag: (h, ambient K)}` as in `galerkin.thermal.solve_steady_heat` with `coordinate_system="axisymmetric"`. Untagged edges off the axis are insulated; the axis is a symmetry line. |

It returns a frozen `SteadyInductionHeatResult`: `eddy_current` (an owned copy of the
eddy-current result), `thermal` (the `AxisymmetricSteadyHeatResult`), `generated_heat_rate`
and `outward_heat_rate` (W over the full revolution). The solve checks that the heat it received
equals `joule_power` and that the heat leaving the boundary equals it, each to `1e-10`
relative. Its thermal fields equal those of `solve_steady_heat` called with
`ElementHeatSource(mesh, eddy.joule_power_density)`, bit for bit.

`ValueError` (`TypeError` for text): a result of another type, a different mesh, a non-mapping
`inward_heat_flux`, and every refusal of the steady heat solve.

## Validation

Cases and criteria were registered before results (pre-registration of 2026-12-16). Tests:
`tests/galerkin/test_induction_heating.py` (references in
`tests/galerkin/induction_heating_cases.py`), `test_crosscheck_skfem_induction_heating.py`.
The five-level convergence test is marked slow (about 3 to 5 s per case).

The case is X-E1 of the [eddy-current validation](eddy_current_axisymmetric.md#validation): a
cylinder of radius `a = 1 mm` (`sigma = 5.8e7 S/m`) in the uniform axial field of a long winding,
10 A in one turn per 0.5 mm. In `exp(-i omega t)` with `k^2 = i omega mu sigma`,
`J_phi = H0 k J1(kr)/J0(ka)` and the loss density is `p(r) = |J_phi|^2/(2 sigma)`. `J_phi` comes
from `refsol.eddy_current_axisymmetric.coil_on_cylinder_fields`. The loss per unit length inside
radius `s` has a closed form from the Lommel integral (`J1` at `k` and its conjugate):
`W(s) = pi |H0|^2 |k|^2 I(s)/(sigma |J0(ka)|^2)` with
`I(s) = -s Im(k J1'(ks) conj J1(ks))/(omega mu sigma)`. With `k_th = 50 W/(m K)` in the cylinder
and `0.5` outside, the outer wall `r = 3 mm` at 300 K and insulated ends, the steady radial
temperature is `T(r) = T_wall + W(a)/(2 pi k_o) ln(R_o/max(r, a)) + [r < a] int_r^a W(s)/(2 pi k_c s) ds`.
The last integral is evaluated by adaptive quadrature. The closed forms agree with each other:
`W(a)` equals refsol's impedance loss and the quadrature of `p` to `1e-10`, and `T` satisfies its
differential equation.

Five levels, each halving every mesh size; the element length at the cylinder surface is
`delta/2` on the coarsest level (`delta/h = 2` to `32`). Errors at the finest level, with the last
observed order:

| Criterion | `mu_r` 1, `delta/a` 0.3 | 1, 1 | 100, 0.3 | Registered |
|---|---|---|---|---|
| I1 element-mean loss density, relative L2 | `5.835e-5`, 2.006 | `1.038e-5`, 2.004 | `1.713e-4`, 1.999 | `<= 5e-3`, `>= 1.8`: met |
| I2 loss density vs `p(r)`, relative L2 | `1.312e-2`, 0.999 | `9.189e-3`, 1.000 | `1.312e-2`, 0.999 | `<= 3e-2`, `>= 0.9`: met |
| I4 total loss vs refsol | `7.252e-5`, 2.006 | `1.110e-5`, 2.003 | `1.330e-4`, 1.996 | `<= 2e-3`, `>= 1.8`: met |
| H1(a) temperature, whole mesh, relative L2 | `7.352e-5`, 2.006 | `1.545e-5`, 2.005 | `1.322e-4`, 1.996 | `<= 1e-3`, `>= 1.8`: met |
| H1(b) temperature in the cylinder / `(T(0) - T(a))` | `4.512e-2`, 2.006 | `2.206e-3`, 2.005 | `8.727e-2`, 1.996 | `<= 2e-3`, `>= 1.8`: **not met** (order met) |
| H1(c) nodal max / `(T(0) - T_wall)` | `7.555e-5` | `1.548e-5` | `1.408e-4` | `<= 1e-3`: met |

H1(b) is registered, not met. At `delta/a = 0.3` the cylinder is nearly isothermal (0.033 K
across it of a 21.4 K rise), and its error is mostly the offset that the total-loss error (I4)
carries through the low-conductivity gap: `7e-5` of 21.4 K is 1.6 mK, 5 % of the in-cylinder
span. The bound was registered without that scale in mind; it is unchanged.

| Check | Criterion | Measured |
|---|---|---|
| I3: `sum q_e V_e` vs `joule_power`, every case and level, the coil-over-plate and manufactured meshes; `q = 0` where `sigma = 0`; `q >= 0` | `<= 1e-12` | `<= 3.4e-16`; yes; yes |
| H2: generated heat vs `joule_power`; outward vs generated (wall; convection with an inward flux) | `1e-12`; `1e-10` of the boundary scale | `<= 3.4e-16`; `<= 2.6e-11` |
| H3: coupled thermal fields vs `solve_steady_heat` with the element source | bit-identical | identical |
| X: scikit-fem 12.0.2 (BSD-3-Clause), its own assembly of the eddy-current forms, loss density and heat forms on the same mesh (`mu_r` 1, `delta/a` 0.3, level 1) | `1e-10` | `4.9e-14` (loss density), `6.4e-12` (temperature) |
| B: every earlier output of the eddy-current solver, byte for byte | identical | identical (Linux) |

The scikit-fem comparison is code-to-code evidence with the same author on both sides, not
convergence evidence. One reference self-check changed after the first run: the registration
checked the temperature's differential equation by central differences, whose rounding at
`T ~ 300 K` swamps any usable step; the test now uses the exact derivatives of the Chebyshev
interpolant (the engine criteria are untouched).

## Limitations

- One way, steady: `sigma` and `mu_r` do not depend on temperature, and there is no transient
  coupling yet (`galerkin.transient_heat` takes no element heat source).
- Axisymmetric only; 3D eddy-current loss heats 3D heat through [3D induction heating](induction_heating_3d.md).
- The heat source is the induced loss only: winding resistance, hysteresis and the loss of an
  impressed `current_density` are not included.
- Same mesh only. Resolve the skin depth for the loss (`delta/h >= 2` at the surface on the
  coarsest validation level) and the thermal gradients for the temperature.
