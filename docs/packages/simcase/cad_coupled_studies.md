# Temperature-dependent materials and coupled studies

**English** | [한국어](../../locales/ko/pages/packages/simcase/cad_coupled_studies.md)

[Documentation home](../../README.md) · [Build a model](../../modeling/index.md) ·
[Studio CAD workspace](workspace.md) · [CAD document version 14](cad_document_v14.md)

A CAD document of version 14 can give a material's electrical conductivity, Young's modulus and
thermal expansion as a table against temperature, and couple the solves through it: the electric and
heat solves of a Joule study, and the heat and structural solves of a thermo-structural study. This
page explains what a table means, how a coupled solve iterates and when to relax it, and what a coupled
run records. The [CAD document version 14 contract](cad_document_v14.md) is the normative text; the
Studio screens are described in the [workspace guide](workspace.md).

## Material tables

`electrical_conductivity`, `young_modulus` and `thermal_expansion` take either a number or a table of 2
to 64 points, `kelvin` first, then `values`:

```json
{"id": "mat0", "name": "Heater alloy", "thermal_conductivity": 15.0,
 "density": 8000.0, "specific_heat": 450.0,
 "electrical_conductivity": {"kelvin": [250.0, 600.0], "values": [50000.0, 400000.0]}}
```

Temperatures are in kelvin, strictly increasing within 1 to 5000 K, and the values are in the
property's unit and range (S/m, Pa, 1/K). Other properties, such as the thermal conductivity, the
density and Poisson's ratio, stay numbers. A table is linear between its points and is evaluated at
each tetrahedron's mean nodal temperature. Nothing is extrapolated: a temperature below the first point
or above the last is refused with `CAD_MATERIAL_RANGE`, naming the material, the property, the body,
the temperature and the table's range. To hold a value beyond a point, add a last point with the same
value.

The same rule, written with NumPy for the table above:

```python
import numpy as np

kelvin = np.array([250.0, 600.0])
sigma = np.array([5.0e4, 4.0e5])          # S/m


def conductivity(temperature):
    t = np.asarray(temperature, dtype=float)
    outside = t[(t < kelvin[0]) | (t > kelvin[-1])]
    if outside.size:
        raise ValueError(f'{outside[0]:g} K is outside the table, {kelvin[0]:g} to {kelvin[-1]:g} K')
    return np.interp(t, kelvin, sigma)


nodes = np.array([290.0, 300.0, 305.0, 305.0])   # one tetrahedron's nodal temperatures
mean = nodes.mean()
print(f'mean {mean:g} K -> sigma {conductivity(mean):.6g} S/m')
print(conductivity([250.0, 425.0, 600.0]))
try:
    conductivity(610.0)
except ValueError as error:
    print('refused:', error)
```

```text
mean 300 K -> sigma 100000 S/m
[ 50000. 225000. 400000.]
refused: 610 K is outside the table, 250 to 600 K
```

A table is used only where a solve gives a temperature: the conductivity in a Joule study, Young's
modulus and the thermal expansion in a thermo-structural study. An electric study whose conducting body
has a conductivity table, or a structural study whose body has a Young's modulus table, is refused
before meshing with `CAD_MATERIAL_RANGE` and reason `no_temperature`. A sweep of a property that holds
a table is refused at its parameter.

**Thermal expansion.** The thermal strain is the integral of the coefficient from the reference
temperature, not the coefficient at the temperature times the rise. On one segment of a linear table
the integral is the coefficient at the midpoint times the rise:

```python
import numpy as np

alpha_kelvin = np.array([250.0, 500.0])
alpha_values = np.array([2.2e-6, 3.4e-6])    # 1/K


def thermal_strain(t_ref, t):
    # the integral of the piecewise-linear table from t_ref to t (exact: trapezoids on the knots)
    knots = np.union1d(alpha_kelvin, [t_ref, t])
    knots = knots[(knots >= min(t_ref, t)) & (knots <= max(t_ref, t))]
    a = np.interp(knots, alpha_kelvin, alpha_values)
    area = np.sum(0.5 * (a[1:] + a[:-1]) * np.diff(knots))
    return area if t >= t_ref else -area


strain = thermal_strain(293.15, 400.0)
mean_alpha = np.interp(0.5 * (293.15 + 400.0), alpha_kelvin, alpha_values)
print(f'strain {strain:.6e}, product with alpha(T) {np.interp(400.0, alpha_kelvin, alpha_values) * (400.0 - 293.15):.6e}')
print(f'equal to the mean coefficient times the rise: {np.isclose(strain, mean_alpha * (400.0 - 293.15), rtol=1e-14)}')
```

```text
strain 2.846014e-04, product with alpha(T) 3.120020e-04
equal to the mean coefficient times the rise: True
```

The study's reference temperature must lie within a thermal expansion table.

## Coupling a study

A `joule` or `thermo_structural` study takes `coupling`. Every field is optional; a field left out takes
its default:

| Field | Default | Range | Meaning |
|---|---|---|---|
| `tolerance_k` | 1e-6 K | 1e-12 to 1 K | the largest temperature change between iterations at convergence |
| `iterations` | 50 | whole number 1 to 200 | the most iterations (per time step of a transient run) |
| `relaxation` | 1 | above 0, at most 1 | the fraction of each new temperature taken, `T_k + ω (T* − T_k)` |
| `thermoelastic` | false | true or false | thermo-structural only: the structure's strain heats or cools the transient heat solve |

```json
{"id": "study9", "name": "Heater at 5 V", "kind": "joule",
 "coupling": {"tolerance_k": 1e-8, "iterations": 20, "relaxation": 0.5}}
```

**Joule and heat.** When a conducting body of a Joule study has a conductivity table, the run iterates:
evaluate σ at the current temperature, solve the potential, solve the heat with that Joule power, and
repeat until the temperature changes by at most `tolerance_k` and σ by at most 10⁻⁸ relative. The run
keeps the last iteration's temperature together with the σ and potential that produced it, so the
power equals the sum of the bodies' Joule heat and the heat balance holds. Without a table the
coupling has no effect and the study solves as in version 13.

**Heat and structure.** A thermo-structural study with tables on Young's modulus or the thermal
expansion evaluates them at the heat solve's temperature. With `thermoelastic` over a transient heat
study, the rate of volume change also enters the heat equation as a source, `−T₀ β tr(ε̇)` with
`β = E α / (1 − 2ν)` and `T₀` the reference temperature, and each time step iterates between the heat
and the structure. The heat capacity of that equation is the one at constant strain,
`ρc_ε = ρc − 3 T₀ α β`, where `ρc` is density times specific heat; a body whose `ρc_ε` is not positive
is refused. Over a steady heat study the term is zero and the coupling changes nothing.

A run that does not converge within `iterations` is refused with `CAD_COUPLING`, giving the iteration
count, the last changes and, for a transient run, the time step. No record is saved.

## When to relax

Each iteration of the heat–structure loop multiplies the temperature error by a factor that depends on
how the body is held: the coupling number `δ = T₀ β² / (ρc_ε (λ + 2μ))` when the body cannot expand
sideways (uniaxial strain), and `−3 T₀ α β / ρc_ε` when it expands freely. For metals both are a few
hundredths and the loop converges in a few iterations. The synthetic material of the contract's case R8
(E = 1 GPa, ν = 0.25, α = 10⁻³ 1/K, T₀ = 300 K, ρc = 3.8 MJ/(m³·K)) is chosen to be strongly coupled:

```python
import math


def factors(E, nu, alpha, T0, rho_c):
    lam_2mu = E * (1 - nu) / ((1 + nu) * (1 - 2 * nu))   # lambda + 2 mu
    beta = E * alpha / (1 - 2 * nu)
    rho_c_eps = rho_c - 3 * T0 * alpha * beta           # capacity at constant strain
    uniaxial = T0 * beta**2 / (rho_c_eps * lam_2mu)     # the coupling number delta
    free = -3 * T0 * alpha * beta / rho_c_eps
    return rho_c_eps, uniaxial, free


# case R8's synthetic material, and aluminium near room temperature
for name, args in [('R8', (1e9, 0.25, 1e-3, 300.0, 3.8e6)),
                   ('aluminium', (70e9, 0.33, 23e-6, 293.15, 2700 * 896))]:
    rho_c_eps, uniaxial, free = factors(*args)
    print(f'{name}: rho c_eps {rho_c_eps:.4g} J/(m3 K), uniaxial {uniaxial:.3g}, free {free:.3g}')

# the error factor of one relaxed iterate, T_k + omega (T* - T_k), for the two restraints of R8
for omega in (1.0, 1 / 1.9, 2 / 2.4):
    rates = {name: abs(1 - omega + omega * f) for name, f in (('free', -0.9), ('uniaxial', 0.5))}
    steps = {name: math.ceil(math.log(1e-6 / 10.0) / math.log(r)) for name, r in rates.items()}
    print(f'relaxation {omega:.3f}: factor free {rates["free"]:.2f}, uniaxial {rates["uniaxial"]:.2f}; '
          f'iterations from 10 K to 1e-6 K: free {steps["free"]}, uniaxial {steps["uniaxial"]}')
```

```text
R8: rho c_eps 2e+06 J/(m3 K), uniaxial 0.5, free -0.9
aluminium: rho c_eps 2.323e+06 J/(m3 K), uniaxial 0.0273, free -0.0412
relaxation 1.000: factor free 0.90, uniaxial 0.50; iterations from 10 K to 1e-6 K: free 153, uniaxial 24
relaxation 0.526: factor free 0.00, uniaxial 0.74; iterations from 10 K to 1e-6 K: free 1, uniaxial 53
relaxation 0.833: factor free 0.58, uniaxial 0.58; iterations from 10 K to 1e-6 K: free 30, uniaxial 30
```

The iteration counts are those of a single factor from a 10 K error; a model lies between the two
restraints and its first error depends on the time step. Without relaxation, a free body of the R8
material does not converge within the default 50 iterations. A relaxation near
`1 / (1 + 3 T₀ α β / ρc_ε)` (0.526 here) suits a body that expands freely, but slows a restrained one;
where both occur, a value between the two balances them. The relaxation applies to the temperature at
which the structure is solved, so it damps the thermoelastic heat as well. With ω = 1 the record holds
exactly the converged temperature and its structure.

## What a coupled run records

A run of a document without a table or coupling writes exactly the record of version 13. A coupled run
writes a new record kind:

| Study | Record |
|---|---|
| Joule with a conductivity table | `cad-joule-v3` |
| Thermo-structural with a table, over a coupled Joule heat study, or with `thermoelastic` over a transient heat study | `cad-structural-v3` |

Both add `coupling` to the values, after the heat part: the iteration count and the temperature change
of each iteration (steady) or of the last iteration of each time step (transient), with the change of
σ when the conductivity has a table and the relative displacement change when the thermoelastic heat is
coupled. In a transient run with a conductivity table, σ and so the Joule heat change at every time
step: each conducting body keeps its Joule heat per time step, and each step's heat balance uses that
step's value. `cad-structural-v3` adds the smallest and largest thermal strain over the tetrahedra; with the
thermoelastic heat, each body's thermoelastic heat per time step enters the heat balance, and the
temperature, displacement and stress fields are kept at every saved time of the heat study. A summary
adds `coupling/iterations` and the thermal strain extremes. A coupled record compares only with another
coupled record; a record with a table and one without are of different kinds.
