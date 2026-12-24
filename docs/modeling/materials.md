# Choose material data and its valid range

**English** | [한국어](../locales/ko/pages/modeling/materials.md)

[Documentation home](../README.md)

Choose a material record for the physical quantity, wavelength and temperature of
interest. A material name alone does not specify all coefficients needed by an
OpenPhysics calculation. This guide connects the [physmat API](../packages/physmat/overview.md)
to the [region model](../packages/galerkin/multimaterial.md).

## Inspect the record before using it

```python
import physmat
from physmat.units import q

si = physmat.material("Si")
vacuum_wavelength = q("1550 nm", "vacuum_wavelength")    # 1.55e-06 m
print(si.source)
print(si.valid_vacuum_wavelength)                         # (low, high) in m
print(si.refractive_index(vacuum_wavelength=vacuum_wavelength))

conductivity = si.properties["thermal_conductivity"]
print(conductivity.unit, conductivity.source)
thermal_conductivity = si.property("thermal_conductivity", temperature=300.0)
print(thermal_conductivity)
```

`physmat` takes SI values: the vacuum wavelength in **metres**, whatever a
`simcase` document's geometry unit, and temperatures in kelvin; a string raises
`TypeError`, so convert text with `physmat.units.q`. The built-in Si record covers
1.357–11.04 µm (`valid_vacuum_wavelength` gives it in m); 1.55 µm is inside it.
Outside the model's range `refractive_index` raises `physmat.OutOfRange`; the
public API has no switch to extrapolate, and extrapolation would not be validated
anyway. Inspect the citation and the range of the selected record; different
records for the same substance can describe different samples or measurement
conditions.

The Si conductivity above is 148 W/(m K), a handbook value at 300 K. Its source is
attached to the property, separately from the optical model's source. The
`temperature` is required, but a constant `Property` returns the same constant at
every temperature. It does not create a
temperature law or establish a valid temperature interval. Callable properties
are possible, but each solver decides which coefficient forms it accepts.

## Keep the physical quantities separate

| Input | Meaning and unit | What to check |
|---|---|---|
| Optical `n`, `k` | Refractive index and extinction coefficient, dimensionless | Wavelength range, dispersion and absorption convention |
| Thermal conductivity | W/(m K) | Sample, temperature and isotropic/anisotropic assumption |
| Density and specific heat | kg/m³ and J/(kg K) | Their product is volumetric heat capacity, J/(m³ K) |
| Electric conductivity | S/m | Electrical model and any explicit temperature law |
| Young's modulus, Poisson ratio, expansion | Pa, dimensionless, 1/K | Mechanical assumptions and stress-free reference temperature |

Optical extinction `k` is not thermal conductivity, and optical permittivity does
not supply a DC electric conductivity. `physmat` also has thermal, mechanical and
electrical properties. Some document kinds read them by name, and the others need
the numbers copied ([next section](#put-a-library-material-into-a-document)). Missing properties raise `KeyError`; do not
replace them with an unrelated optical value.

## Put a library material into a document

First see what the library has. Names are matched exactly, and there are four lists:

```python
import physmat

print(physmat.names())                      # optical records: SiO2, Si, Cu, H2O, ...
print(physmat.thermomechanical_names())     # one constant per property, at 293.15 K: copper, silicon, liquid_water, ...
print(physmat.temperature_table_names())    # tables over temperature: copper_vs_temperature, ...
print(physmat.electrical_names())           # electrical conductivity at 293.15 K: copper_electrical, ...
for key, prop in physmat.material("copper").properties.items():
    print(key, prop.value, prop.unit, prop.relative_uncertainty)
```

The same substance can be in all four, and the names differ: `Cu` is the optical record, `copper` the constants,
`copper_vs_temperature` the tables, `copper_electrical` the conductivity. A document can name records of the first three. For heat and mechanics start with the constants.

**Some physics take the name itself.** Write `"physmat:copper"` where a region names its material; nothing goes into `materials`.

| Physics type | Read from the library |
|---|---|
| `em.modes2d` | `refractive_index` |
| `thermal.steady2d`, `thermal.steady3d`, `thermal.buoyant2d` | `thermal_conductivity` |
| `thermal.transient_buoyant2d` | `thermal_conductivity`, `mass_density`, `specific_heat_capacity` |
| `mechanics.frame3d`, `mechanics.frame_modes3d`, `mechanics.frame_buckling3d` | `youngs_modulus`, `poisson_ratio`, `mass_density`, `linear_expansion_coefficient` |
| `fsi.steady2d`, `fsi.transient2d` | `youngs_modulus`, `poisson_ratio`, `mass_density` |

In a buoyant flow and in `fsi` this is for the solids; a fluid needs a record of its own.

To try it, copy [layered_wall.json](../../examples/simcase/layered_wall.json) to `copper_wall.json`, change `"material": "high_k"` to
`"material": "physmat:copper"` in the `left_layer` shape, and run it:

```sh
python -m simcase run copper_wall.json -o copper_wall
```

The log names the value used, 396.9 W/(m K) at 293.15 K. The wall's right side is at 319.990 K, as the series resistance
0.01/396.9 + 0.03/1 + 1/50 m² K/W gives.

A document that names a record is told when the values do not hold where it uses them. The result does not change:

- `I-LIBRARY-TEMPERATURE`: a constant is used more than 1 K from its own temperature (293.15 K, or 300 K for the handbook values of the
  optical records). Steady heat looks at the solved temperatures of the regions that use the material, buoyant flow at its
  `reference_temperature`.
- `W-LIBRARY-TEMPERATURE`: 100 K or more away, or outside the range of the substance's own tables, which for water is 273.15–368.15 K. An end of the tables that
  leaves out the constant's own temperature does not count: those of silicon and molybdenum start at 298.15 K. The
  records do not know melting points.
- `W-LIBRARY-DIRECTION`: the value holds along one direction, as the ordinary-ray index of `LiNbO3` does, and the physics uses it in every
  direction.

If a warning describes what you mean, accept it on the physics entry, with your reason:
`"accept": {"W-LIBRARY-DIRECTION": "a thin film, heat crosses it"}`. With `--strict` a warning that is not accepted ends the run with exit code 3.

**Every other physics refuses the name** (`E-CONTRACT`; most electromagnetic kinds take `physmat:vacuum` only). There, copy
the numbers into a record of the document. This prints them, with the keys and units that physics reads and the source of each:

```sh
python -m simcase material physmat:copper --for mechanics.elasticity3d
python -m simcase material physmat:copper --for mechanics.elasticity3d --into model.json --name cu -o model_with_copper.json
```

The second line writes a copy of `model.json` with the entry as `materials.cu`, and never over an existing file. Give that name,
`cu` without `physmat:`, as the region's material. The command does not fill in what it does not have:

- A property the record lacks is named, with the records of the same substance that give it, and nothing is printed or
  written (exit code 2). `--keys youngs_modulus,mass_density` takes only the properties you name. You need it where a physics
  lists optional properties, or those of a fluid and a solid together.
- A temperature table needs `--temperature "350 K"`. A constant holds at its own temperature, and is refused more than 1 K away from it.
- A refractive index needs `--wavelength "1550 nm"`, and is refused at a temperature more than 1 K from its data's.
- A static permittivity (water's is the only one in the library today) goes to static physics such as `em.electrostatics2d` only.
  A permittivity or loss tangent stated at a frequency needs `--frequency "1 GHz"`, inside the record's range.
- Some values hold along one direction, and a document takes one number for all directions. The refusal gives the word to accept
  that with, for example `--direction in_plane`, or `--direction crystal_110,unknown` where the values differ:

| Word | Values |
|---|---|
| `in_plane`, `through_thickness` | FR-4, polyimide and PET film |
| `ordinary_ray` | the refractive index of `Al2O3`, `MgF2`, `LiNbO3` and `TiO2`; the library has no extraordinary index |
| `crystal_110` | Young's modulus of `Si`. `silicon` gives an average over the directions |
| `unknown` | the material has directions and the source does not name one: thermal conductivity of the films and of `Al2O3` (sapphire), Poisson ratio of `Si` |

- A thermal expansion or specific heat that its source gives as a mean over a range of temperature says so in `source`.
- `volumetric_heat_capacity` is density times specific heat of the record; its `source` says so.
- Several records can fill one entry, as the electrical conductivity of copper is in a record of its own. A property that two of them
  give is refused, not chosen; leave it out with `--keys`, or name other records. So are records of different materials:

```sh
python -m simcase material physmat:copper physmat:copper_electrical --for joule.steady3d
```

A single property can also name a table, for example
[`"thermal_conductivity": "physmat:copper_vs_temperature"`](../packages/simcase/thermal_conductivity_table.md#physmats-tables),
where the physics reads one.

`simcase material` also turns the result of a
[3D homogenization](../packages/simcase/homogenization.md#use-the-result-as-a-material) into a material: give it the results folder instead of a name.

## Assign data to the model

For optical JSON, use a built-in material name or the supported custom constant
`n`/`k` or Sellmeier definition. Document wavelength and Sellmeier length inputs
follow the [simcase unit contract](../packages/simcase/overview.md), each value
with its unit; direct `physmat` calls take metres, and
`physmat.constant_model` and `physmat.sellmeier_model` build the same two model
forms from SI values.

For heat, use the explicit conductivity and heat-capacity fields in the
[region heat contract](../packages/simcase/thermal_regions2d.md). Verify each
shape's material and the background, including uncovered space and overlapping
shape priority. Follow the [two-material wall tutorial](../packages/simcase/layered_wall_tutorial.md)
to inspect the saved region assignment and flux.

For temperature-dependent Joule heating, give `electrical_conductivity` as the
`linear_resistivity` model of the [Joule contract](../packages/simcase/electric_joule.md)
(`reference_conductivity`, `reference_temperature`, `resistivity_temperature_coefficient`
and its `valid.temperature` range, each with its unit), or supply the law to the
[Python workflow](../packages/galerkin/temperature_joule_tutorial.md).
An optical thermo-optic coefficient does not enable an automatic coupled solve.

## Preserve enough information to reproduce the choice

Keep the material source, selected record, coefficients, units, wavelength or
temperature interval and any fit settings with the model. A Drude–Lorentz fit's
error describes its fit samples; check the intended band separately. Mesh
convergence cannot correct an unsuitable material model. Vary uncertain material
coefficients separately from the [numerical convergence checks](../validation/convergence.md).
