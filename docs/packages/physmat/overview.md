# physmat — material properties for physics solvers

**English** | [한국어](../../locales/ko/pages/packages/physmat/overview.md)

[English / 한국어 documentation and translation status](https://github.com/fieldalgo/openphysics/blob/main/docs/README.md)

Optical dispersion first (complex refractive index and permittivity versus
wavelength), with a slot for the thermal and mechanical constants a
multiphysics solver will need later. Independent of any solver: numpy + scipy,
and PyYAML if you read the refractiveindex.info database.

```python
import numpy as np, physmat

si = physmat.material("Si")       # exact names (physmat.names()): no case folding, no aliases
si.refractive_index(vacuum_wavelength=1.55e-6)        # (3.4777+0j): n + i k, the vacuum wavelength in m
si.relative_permittivity(vacuum_wavelength=1.55e-6)   # (n + i k)^2, exp(-i w t) convention: Im >= 0 is loss
si.source                         # 'C. D. Salzberg and J. J. Villa, J. Opt. Soc. Am. 47, 244 (1957) ...'
si.valid_vacuum_wavelength        # (1.357e-06, 1.104e-05) m: evaluating outside raises OutOfRange
si.property("thermal_conductivity", temperature=300.0)   # 148.0 W/(m K); the temperature in K is required
physmat.material("Cu").property("thermal_conductivity", temperature=77.0)   # 544: Hust & Lankford 1984, RRR 100

au = physmat.material("Au")       # Johnson & Christy 1972 table
au.refractive_index(vacuum_wavelength=np.array([6e-7, 8e-7]))   # arrays too; at 800 nm 0.154 + 4.908j

# your own material: an optical model of a form a document accepts, in SI
glass = physmat.Material("my glass", physmat.constant_model(refractive_index=1.5))
silica = physmat.Material("my silica", physmat.sellmeier_model(
    strength=[0.6961663, 0.4079426, 0.8974794],                 # Malitson 1965, fused silica
    resonance_wavelength=[0.0684043e-6, 0.1162414e-6, 9.896161e-6],   # m (or resonance_wavelength_squared, m²)
    valid_vacuum_wavelength=(0.21e-6, 3.71e-6)))
```

The refractiveindex.info database is a separate download: put your folder in the path, or call
`physmat.rii.Database.download()`.

```python
# the full refractiveindex.info database (3500+ records, CC0 1.0)
db = physmat.rii.Database("/path/to/refractiveindex.info-database")   # or Database.download()
db.search("silicon nitride")                  # -> entries (shelf, book, page, name)
rec = db.load("main/Si3N4/Luke")
physmat.Material("Si3N4 (Luke)", rec.dispersion).refractive_index(vacuum_wavelength=1.55e-6), rec.references
```

## SI arguments

Every quantity argument is a keyword-only name of the quantity registry in its SI
unit: `vacuum_wavelength` in m (a number or an array), `temperature` in K,
`absolute_pressure` in Pa, mole fractions and other dimensionless values as numbers.
A quantity given as a string raises `TypeError` ("SI numbers only; convert with
physmat.units.q('1550 nm', 'vacuum_wavelength')"); convert text with
[`physmat.units.q`](units.md). There are no dimensional defaults: a property needs
its `temperature` (`property("density", temperature=293.15)`), and the four Ciddor
air conditions are required.

The optical models compute in micrometres, as their sources and the
refractiveindex.info database state them. `refractive_index` and
`relative_permittivity` convert the vacuum wavelength to that micrometre double with
the decimal rule, `float(Fraction(repr(x)) * 10**6)` for each element, and evaluate
the model unchanged. For a value written with at most 15 significant digits this is
the micrometre double of its exact decimal value (`1.45e-06` m gives 1.45 µm, where
`1.45e-06 * 1e6` would give 1.4500000000000002), so a wavelength written in nm, µm or
m gives the same result. `valid_vacuum_wavelength` gives the model's range in m by
the same rule. There is no public switch to extrapolate past the range.

The models themselves, the micrometre and electronvolt helpers (`ev_to_um`,
`um_to_ev`, `HC_EV_UM`), the Drude–Lorentz fitter `fit_drude_lorentz`, the Ciddor
equations in °C and ppm and the Hust–Lankford model are the internal namespace
`physmat.kernels` ("internal, consistent units"): not part of the API, and free to
change in any release. `simcase` calls them with its own micrometre doubles and
therefore pins `physmat` to its own version. The library's property keys
(`density`, `specific_heat`, `thermal_expansion`, `thermo_optic_dn_dT`, ...), their
unit strings and the datum fields keep today's names until the materials step after
0.0.2.

## Units and the quantity registry

`physmat.units` is the quantity registry and exact unit converter of the
OpenPhysics units convention: `physmat.units.q("200 GPa", "youngs_modulus")`
gives `2e11` (Pa), and `"10 mPa"` for a pressure is refused by name. It uses
only the Python standard library. `simcase` reads its documents with it, and the
functions on this page take SI values under its names
(`si.refractive_index(vacuum_wavelength=q("1550 nm", "vacuum_wavelength"))`).
See [physmat.units](units.md).

## Built-in materials

Names are exact (`physmat.material("SiO2")`); the other names in parentheses are
kept on each record as `aliases`, as data only.

| name | model | source |
|---|---|---|
| vacuum (air) | n = 1 | definition |
| standard_air (standard air, Ciddor air) | Ciddor equations 0.3–1.69 µm; n(λ) at a chosen temperature, pressure, humidity and CO2 | Ciddor 1996, computed from the published equations (no stored data) |
| SiO2 (silica, fused silica) | Sellmeier 0.21–6.7 µm | Malitson 1965, via refractiveindex.info (CC0) |
| Si (silicon) | Sellmeier 1.357–11.04 µm | Salzberg & Villa 1957, via refractiveindex.info (CC0) |
| Si_visible | n,k table 0.25–1.45 µm | Green 2008, via refractiveindex.info (CC0) |
| Si3N4 (silicon nitride) | Sellmeier 0.31–5.5 µm | Luke et al. 2015, via refractiveindex.info (CC0) |
| GaAs, InP, Ge | Sellmeier | Skauli 2003, Pettit & Turner 1965, Burnett 2016, via refractiveindex.info (CC0) |
| Al2O3 (sapphire), MgF2, CaF2, LiNbO3, TiO2 | Sellmeier / formula 4 | Malitson & Dodge 1972, Dodge 1984, Malitson 1963, Zelmon 1997, DeVore 1951, via refractiveindex.info (CC0) |
| Au, Ag, Cu | n,k table 0.19–1.94 µm | Johnson & Christy 1972, via refractiveindex.info (CC0); Cu thermal conductivity λ(T): Hust & Lankford 1984, RRR 100 |
| Al | n,k table 0.2–12 µm | Rakić 1995, via refractiveindex.info (CC0); thermal conductivity λ(T): Hust & Lankford 1984, RRR 100 |
| H2O (water) | n,k table 0.2–200 µm | Hale & Querry 1973, via refractiveindex.info (CC0) |

Room-temperature density, thermal conductivity, specific heat, Young's
modulus, Poisson ratio, thermal expansion and thermo-optic coefficient are
attached to Si, SiO2, Si3N4 and the metals as handbook-level starting values;
each carries its `source` string. Check them before relying on them. The
exception is the thermal conductivity of Cu and Al, which is a function of
temperature from a published equation ([below](#thermal-conductivity-of-metals-versus-temperature-hust--lankford-1984)).

Each record also states the temperature of its optical data,
`Material.datum_temperature` in K, as its refractiveindex.info record gives it (the
pinned database revision of `tools/rii-revision.txt`). Where the source says only
"room temperature" or gives none, `datum_temperature` is `None` and
`datum_assumed` is True, so that a reader can report the assumption (units
convention, answer 3.8). `vacuum` has neither: n = 1 holds at every temperature.
`ciddor_air(...)` states the `temperature` it is built for.

| Datum | Records |
|---|---|
| 288.15 K (15 °C) | `standard_air` |
| 292.15 K (19 °C) | `MgF2` |
| 293.15 K (20 °C) | `SiO2`, `Al2O3` |
| 294.15 K (21 °C) | `LiNbO3` |
| 295 K | `Ge` (database conditions) |
| 295.15 K (22 °C) | `GaAs` |
| 297.15 K (24 °C) | `CaF2` |
| 298.15 K (25 °C) | `H2O` |
| 299.15 K (26 °C) | `Si` |
| 300 K | `Si_visible` |
| assumed ("room temperature" or none stated) | `Si3N4`, `InP`, `TiO2`, `Au`, `Ag`, `Cu`, `Al` |

## Thermal and mechanical records (sourced, 293.15 K)

`physmat.thermomechanical_names()` lists 28 records of common packaging and structural
materials with **no optical model**: density, thermal conductivity, specific heat,
Young's modulus, Poisson's ratio and linear thermal expansion coefficient, each a
constant at the reference temperature **293.15 K** (fluids at 101.325 kPa).
`physmat.material` finds them by their exact names, as it finds the optical records.

```python
cu = physmat.material("copper")
cu.property("thermal_conductivity", temperature=293.15)   # 396.9 W/(m K)
e = cu.properties["youngs_modulus"]
e.value, e.unit, e.reference_temperature                  # 1.235e11, 'Pa', 293.15
e.source                                                  # primary citation and its URL
e.condition                                               # the source's own condition ('room temperature')
e.cross_check                                             # second source, its value, the relative spread
e.relative_uncertainty                                    # 0.0597
cu.description                                            # grade, anisotropy, what the single value means
```

A steady heat document names them as `"physmat:copper"`
([heat regions](../simcase/thermal_regions2d.md)); the summary shows the value with its
reference temperature and uncertainty, and the result equals the same document with the
number typed in a local record, bit for bit.

**Two records with similar names are different records.** `Si` and `Cu` (and SiO2, Al,
Au, Ag, H2O) are the optical records, with handbook-level constants that are kept
unchanged; `silicon`, `copper`, `fused_silica`, `aluminum`, `gold`, `silver` and
`liquid_water` are the sourced thermal and mechanical records, without an optical model.

**How a value entered.** Every value has a primary source (NIST public data, peer-reviewed
measurements, standards or handbooks cited for the single fact, manufacturer datasheets
for processed and generic materials, labelled as such) and an independent second source.
Their relative spread `s` (for Poisson's ratio the absolute difference) is compared with
a tolerance per material class and property, fixed before any value was collected:

| class | ρ | k | c_p | E | ν (absolute) | α |
|---|---|---|---|---|---|---|
| R reference fluids | 0.5 % | 2 % | 1 % | | | |
| M metals with a specification | 1 % | 10 % | 3 % | 5 % | 0.02 | 5 % |
| A processed alloys (solder, structural steel) | 2 % | 15 % | 5 % | 15 % | 0.03 | 10 % |
| C ceramics, semiconductors, glass | 2 % | 15 % | 5 % | 10 % | 0.03 | 15 % |
| G generic polymers and composites | 5 % | 30 % | 15 % | 30 % | 0.05 | 30 % |

Within the tolerance the primary value enters (never an average); between one and two
tolerances it enters flagged *wide* (its `cross_check` says so); beyond two tolerances, or
without an independent second source, it does not enter and the record lacks that
property. `relative_uncertainty` is the larger of `s` (for ν, `s` over the value) and the
primary source's own stated uncertainty; where both sources give the same number and the
primary states none it is 0, which says only that the two sources agree, not that the
value is exact. Of the 132 values decided for the first 23 records, 90 entered, 15 entered *wide* and 27 did
not enter. Of the 30 decided for the five records added later (tungsten to pet), 18 entered, 3 entered *wide*
and 9 did not enter.

| name | class | ρ kg/m³ | k W/(m K) | c_p J/(kg K) | E GPa | ν | α 10⁻⁶/K |
|---|---|---|---|---|---|---|---|
| `copper` | M | 8960 | 396.9 | 389.1 | 123.5 w | 0.35 | 16.57 |
| `aluminum` | M | 2699 | 237 | 897.1 | 71 | 0.345 | 23 |
| `aluminum_6061_t6` | M | 2700 | 154.3 | 942.9 w | 70.36 | 0.33 | 22.64 |
| `gold` | M | 19320 | 318 | 129.1 | – | – | 14.1 |
| `silver` | M | 10500 | 429 | 235 | – | – | 19.2 |
| `nickel` | M | 8902 | 90.9 | 442.6 | 197 | 0.296 w | 12.6 w |
| `tin` | M | 7310 | – | 222 | – | – | 20.5 w |
| `sac305` | A | 7370 | 61 | – | – | – | 21.9 |
| `stainless_steel_304` | M | 7945 | 15.12 | – | 199.5 | 0.287 | 15.38 |
| `structural_steel` | A | 7850 | 53.33 w | – | 210 | 0.3 | 12.16 |
| `ti6al4v` | M | 4424 | 7.363 w | 564.8 | 113.8 | 0.342 w | – |
| `silicon` | C | 2329 | 148 | 712.1 | 162.7 | 0.2228 | 2.555 |
| `fused_silica` | C | 2203.3 | 1.367 | 772 | 72.7 | 0.16 | 0.5239 |
| `alumina_96` | C | 3700 | 24 | 780 | 320 | 0.23 | 7.2 |
| `aluminum_nitride` | C | 3300 | 170 | 734.3 | 320 | 0.21 | 4.6 |
| `silicon_carbide` | C | 3160 | – | 715 w | 415 | 0.16 | – |
| `fr4_in_plane` | G | 1850 | 0.8512 | 976.8 w | 25.81 | – | 11.76 |
| `fr4_through_thickness` | G | 1850 | 0.5958 w | 976.8 w | – | – | 42.72 |
| `polyimide` | G | 1420 | 0.1907 w | – | 2.5 w | 0.34 | – |
| `epoxy_mold_compound_generic` | G | 2020 | 0.9 | – | 27 | – | – |
| `underfill_generic` | G | – | – | – | 11.5 w | – | 25 |
| `dry_air` | R | 1.20457 | 0.02587 | 1006 |  |  |  |
| `liquid_water` | R | 998.207 | 0.598 | 4184 |  |  |  |
| `tungsten` | M | 19300 | 173 | 132.4 | – | – | 4.49 |
| `molybdenum` | M | 10220 | 138 | 246 | – | – | 5.07 w |
| `brass_c26000` | M | – | 121.2 | 376.8 | 110.3 | – | 19.98 |
| `zirconia_3y` | C | 6070 | 3 w | – | 200 | 0.3 | 10.5 w |
| `pet` | G | 1390 | 0.1548 | 1172 | – | – | 17 |

`w`: entered *wide*. `–`: not entered (no primary or no independent second source, or the
sources differ by more than twice the tolerance; the data file keeps the numbers and the
reason under `not_entered`). The fluids carry thermal properties only.

**The five later records.** `tungsten` and `molybdenum` take density from NIST SRD 126 (second: LANL),
thermal conductivity from Ho, Powell & Liley 1972 at 298.2 K, thermal expansion from NBS Monograph 29 at 293 K
(second for both: WebElements), and specific heat from White & Collocott 1984 at 300 K (tungsten) or NBS
Monograph 21 at 300 K (molybdenum), second the single NIST-JANAF value at 298.15 K. Their Young's modulus and
Poisson's ratio are not entered: no primary source was reached, only WebElements' values (kept in
`not_entered`). `brass_c26000` (cartridge brass CuZn30) takes the Copper Development Association's alloy page,
second the Wieland M30 data sheet; its density is not entered (8.53 against 8.82 g/cm³, 3.3 %), nor its
Poisson's ratio (one source). `zirconia_3y` takes the Kyocera Fineceramics Europe FZM/K and Morgan Nilcra 3Y-TZP
data sheets; its specific heat is not entered (400 against 500 J/(kg K)), its conductivity compares 3.0 W/(m K)
at 20 °C with 2.5 at 100 °C and its expansion coefficients are means over 20–1000 °C and 25–400 °C (both
*wide*). `pet` (biaxially oriented film) takes DuPont Teijin's Mylar bulletin H-37232-3, second Mitsubishi
Polyester Film's Hostaphan data; its modulus and Poisson's ratio have one source each and are not entered. The
brass, zirconia and PET values are producers' typical values; the brass and zirconia expansion coefficients
are means over a range, stated in `condition`.

**What a single value means, and its limits.**

- Each value is a constant: `property(key, temperature=T)` returns it at every `T`. It is
  the value at about 293 K (the source's condition, from 290 to 300 K, is in `condition`).
  Several properties change strongly with temperature: the thermal conductivity of
  silicon falls by about 30 % from 300 K to 400 K, and polymers, laminates, mold
  compounds and underfills change abruptly at their glass transition (the values are
  below Tg). Use a local record (or a temperature table where a document takes one) away
  from room temperature.
- Some expansion coefficients are means over a range (alumina_96 and aluminum_nitride
  40–400 °C, sac305 20–100 °C), stated in `condition`; the others are instantaneous values
  at 293 K.
- Isotropic values only. `silicon` gives the isotropic polycrystalline (Voigt–Reuss–Hill)
  average of the single-crystal constants, not a crystal direction; FR-4 is two records,
  in-plane and through-thickness. Tin is anisotropic (averaged values) and becomes grey
  tin below 286.2 K.
- Generic and processed materials (`sac305`, `structural_steel`, `fr4_*`, `polyimide`,
  `epoxy_mold_compound_generic`, `underfill_generic`, `alumina_96`, `aluminum_nitride`,
  `silicon_carbide`) depend on grade, filler and process; their sources name the products,
  and laminate and mold compound moduli are flexural or DMA storage moduli. Solder moduli
  depend strongly on strain rate and microstructure: the SAC305 sources disagreed beyond
  the tolerance, so no modulus entered.
- FR-4: the conductivities are those of the laminate without copper, along it (0.851) and across it (0.596 W/(m K)).
  Boards differ across the thickness: the sources read give 0.4 to 0.59; lower values are reported, but their
  original could not be read. The specific heat may be about 10 % too high for a printed-board laminate, and 29 %
  if its second source, itself in doubt, is right.
- The specific heat of `aluminum_6061_t6` is probably about 5 % too high: the fit states an error of 5 % and the
  second source gives 896 J/(kg K). The conductivity of `structural_steel` is the design equation of
  EN 1993-1-2, not a measurement; carbon steels lie on both sides of it. Each record's `remarks` in the data
  file say the same with the sources.
- Nickel's modulus depends on its magnetic state (the value is for the demagnetized state).

## Temperature tables (sourced, linear, not extrapolated)

`physmat.temperature_table_names()` lists records whose properties are a source's own table
versus temperature: `copper_vs_temperature` and `aluminum_vs_temperature`, thermal and electrical
conductivity of well-annealed high-purity metal from 150 K to the melting point, with copper's specific heat
from 300 K to 1300 K; `silicon_vs_temperature`, specific heat from 298.15 K to 1600 K; and
`tungsten_vs_temperature`, thermal conductivity from 150 K to 3400 K, specific heat from 300 K to
3000 K and electrical conductivity from 200 K to 3600 K. They have new names, so
`copper`, `aluminum` and every other record keep their values and meanings; `physmat.material`
finds them by their exact names.

```python
k = physmat.material("aluminum_vs_temperature").properties["thermal_conductivity"]
k(temperature=500.0)            # 236.0 W/(m K): a tabulated point
k(temperature=[300.0, 336.6])   # linear between the source's points
k.value.range_k                 # (150.0, 933.52): the only temperatures it answers for
k.value.points                  # the source's points in SI (K, W/(m K))
k(temperature=1000.0)           # OutOfRange: a temperature table is not extrapolated
k.source, k.cross_check, k.relative_uncertainty
```

- **Model.** Linear in temperature between the source's own points; at a tabulated temperature
  the value is the printed one. Outside the first and last point it raises `physmat.OutOfRange`
  and a NaN raises `ValueError`. There is no option to extrapolate or clamp.
- **Values.** Each point is the printed value converted with the decimal rule
  (`float(Fraction(text) * Fraction(scale))`, here W/(cm K) × 100). A molar specific heat keeps the
  printed J/(mol K) with the exact scale 1000/M, M being the molar mass the source uses (63.54 g/mol for
  copper and 183.85 g/mol for tungsten as White & Collocott state them, 28.0855 g/mol for silicon as Desai
  does). Every table was read twice, from the page image and from an independent OCR pass or the
  PDF's text layer; each disagreement was settled on a 300 dpi zoom.
- **How a table entered.** As for the constants: a second source is compared at the table's
  temperatures inside its own range with the class tolerance above; within the tolerance it enters,
  up to twice it enters *wide*, beyond that or without an independent second source it does not
  enter (the data file keeps the numbers under `not_entered`). `relative_uncertainty` is the larger
  of the largest spread and the source's stated uncertainty. A second source that is itself a table
  is compared only at the temperatures both sources print (at least three), never interpolated.

| name | property | source | range | second source, largest spread | stated uncertainty |
|---|---|---|---|---|---|
| `copper_vs_temperature` | k | Ho, Powell & Liley 1972, recommended values, p. 332 | 150–1357.6 K, 31 points | Hust & Lankford 1984, RRR 100: 2.41 % at 150 K (partly dependent) | ±2 % near room temperature, ±4 % low and high (4 % used) |
| `aluminum_vs_temperature` | k | Ho, Powell & Liley 1972, recommended values, p. 305 | 150–933.52 K, 23 points | Hust & Lankford 1984, RRR 100: 3.81 % at 150 K, compared up to 900 K (partly dependent) | ±5 % below room temperature, ±2–3 % above |
| `copper_vs_temperature` | σ | Matula 1979, total resistivity, Table 2, p. 1161 | 150–1357.6 K, 20 points | Hust & Lankford 1984 resistivity, RRR 100: 4.48 % at 1357.6 K (partly dependent) | 0.5–1 % to 500 K, 4 % above |
| `aluminum_vs_temperature` | σ | Desai, James & Ho 1984, resistivity corrected for expansion, Table 1, p. 1133 | 150–933.52 K, 13 points | Hust & Lankford 1984 resistivity, RRR 100: 6.51 % at 300 K, compared up to 900 K (partly dependent) | ±1 % below 400 K, ±2 % above |
| `copper_vs_temperature` | c_p | White & Collocott 1984, Table 2, p. 1252 | 300–1300 K, 16 points | NIST-JANAF Cu(cr) at 11 common temperatures: 0.26 % at 400 K (partly dependent) | as much as 2 % above 800 K; none stated below |
| `silicon_vs_temperature` | c_p | Desai 1986, Table 5, p. 979 | 298.15–1600 K, 22 points | NIST-JANAF Si(cr) at 15 common temperatures: 1.10 % at 500 K (partly dependent) | ±3 % |
| `tungsten_vs_temperature` | k | Ho, Powell & Liley 1972, recommended values, p. 408 | 150–3400 K, 59 points | Hust & Lankford 1984, RRR 100: 3.14 % at 173.2 K (partly dependent) | ±5 % below 300 K, ±3 % to 1500 K, ±5 % to 3000 K, ±10 % above |
| `tungsten_vs_temperature` | c_p | White & Collocott 1984, Table 4, p. 1255 | 300–3000 K, 23 points | NIST-JANAF W(cr) at 23 common temperatures: 3.11 % at 2600 K, *wide* (partly dependent) | none stated (fit rms 1.1 %) |
| `tungsten_vs_temperature` | σ | Desai, Chu, James & Ho 1984, resistivity corrected for expansion, Table 5, p. 1094 | 200–3600 K, 31 points | Hust & Lankford 1984 resistivity with its ρ_c term, RRR 100: 2.87 % at 200 K (partly dependent) | ±3 % to 300 K, ±2 % to 2500 K, ±3 % above |

**Electrical conductivity.** The tables store the printed resistivity ρ (10⁻⁸ Ω m) and give σ = 1/ρ,
with ρ linear in temperature between the printed points (`interpolation` `"reciprocal_of_linear"`):
linear in the quantity the source prints. Linear in σ instead would miss the printed points by up to
5.1 % (copper) and 15.7 % (aluminum) in a leave-one-out test, against 0.33 % and 0.80 % in ρ. The
class tolerance for electrical conductivity (metals, 10 %) is this file's own, fixed before any
comparison. Hust and Lankford's resistivity equation (NBSIR 84-3007, Eq. 1.2.5) is evaluated with the
exponent P₂ − P₄: as printed (P₂ + P₄, with P₄ = +1.14 and +1.26) it gives a constant resistivity at
every temperature, which contradicts the report's own curves (Figs. 2.3.7 and 3.3.7); this reading
was chosen after a first comparison with the printed form had failed (199 %) and is labelled so.
For tungsten the equation also has the report's correction term ρ_c = 0.7×10⁻⁸ ln(T/560)
exp(−(ln(T/1000)/0.6)²) Ω m (Section 5.3), added to the intrinsic resistivity. Before the tungsten
table was compared, it was registered that this reading must reproduce at least two values read
from the report's own Fig. 5.3.7: at RRR 100 it lies within the band read from the figure at 200,
300, 500, 1000 and 2000 K, while the printed P₂ + P₄ lies within it at none. Tungsten's table ends at
3600 K, the last solid point below the melting point (3660 K); below 200 K its source's values hold for
one residual resistivity. simcase's Joule kinds that evaluate sigma at a temperature read these tables
through a local record, `"electrical_conductivity": "physmat:copper_vs_temperature"`, as physmat gives
them ([Joule heating](../simcase/electric_joule.md)).

The printed aluminum values dip to 2.35 W/(cm K) at 223–250 K and rise to 2.40 at 350–400 K
before falling to the melting point; the table keeps them as printed. Below 150 K (aluminum) and
100 K (copper) the source's values hold only for one specimen's residual resistivity, so the
tables start at 150 K; so does tungsten's (its values below 200 K hold for one residual resistivity). The
tungsten conductivity table keeps the printed 1.73 W/(cm K) at 298.2 K and 1.74 at 300 K as printed. The
specific-heat tables cite NIST-JANAF only as comparison values at the temperatures both sources print; the
JANAF tables are not reproduced. Copper's specific-heat table starts at 300 K, its source's first point in
the entered range, so it does not answer at 293.15 K.

**Limitations: tables not entered because no independent second source was found.** A table
enters only with an independent second source, as the constants do; a single source is not
entered, not even flagged. Not entered for that reason: silicon's thermal conductivity versus
temperature (Ho, Powell & Liley 1972, 300–1000 K, ±5 %; its numbers are kept under
`not_entered` in the data file), silicon's thermal expansion versus temperature (Swenson 1983)
and copper's thermal expansion above 560 K (NIST SRM 736; 293–560 K is [entered](#further-metals)). The SAC solder modulus versus
temperature and polymer properties across the glass transition are not in this release.

A steady heat document names a table as `"physmat:copper_vs_temperature"`; simcase hands its
points to the solver as the same [temperature table](../simcase/thermal_conductivity_table.md)
a local record gives. In any heat document, steady or transient, a local record can also take
one property from a table, `"thermal_conductivity": "physmat:aluminum_vs_temperature"`, and give its
other properties itself ([one property from physmat](../simcase/thermal_conductivity_table.md#one-property-from-physmat)).
Only printed-point tables are read this way.

### Structural alloys

`structural_alloy_tables.json` holds the alloy records, read by the same loader and listed by
`physmat.temperature_table_names()` after the element tables. A property is either the source's
printed points (as above) or its **printed equation**: the coefficients as printed (strings), the
form (a polynomial in T), the stated range and the exact scale to SI. The equation is evaluated on
demand, refused outside its stated range (`OutOfRange`) and never joined with another source. A
closed list of exact rules turns the printed quantity into physmat's: `identity`;
`alpha_from_mean_coefficient` (a mean coefficient B from T_ref gives the instantaneous
α = B + (T − T_ref) B′); `alpha_from_density` (a density D with room-temperature D₀ gives the strain
(D₀/D)^(1/3) − 1 of a free isotropic solid and α = −D′ D₀^(1/3) / (3 D^(4/3))). Where a source
states no uncertainty, the class tolerance is shown, labelled as such. A pair enters only with an
independent second source; one that takes its values from the primary, or appears in the
primary's own reference list, is shared and does not count.

A density may also be a **value at a stated temperature**: the printed value, the exact scale and
the source's temperature. It is returned as a constant with that `reference_temperature`, like the
constant records above; its temperature dependence is not represented. A source that gives no number
for its temperature (for example "room temperature") keeps that text, which is never turned into a
number. Such a source may be the second source only. The two values are compared as the constants
are, with no correction for the different temperatures.

| name | property | source | range | second source, largest spread | stated uncertainty |
|---|---|---|---|---|---|
| `stainless_steel_316l_vs_temperature` | c_p | Pichler, Simonds, Sowards & Pottlacher 2020 (NIST SRM 1155a, AISI 316L, DSC), Table 7 (CC BY 4.0) | 473–1253 K, 40 points | Kim 1975, ANL-75-55, Eq. (7) (an estimate fitted to older data, thermochemical calorie): 3.47 % at 893 K, *wide* (independent) | ±2.1 % (largest printed k = 2 value relative to its point) |
| `inconel_718_vs_temperature` | c_p | Agazhanov, Samoshkin & Kozlovskii 2019, Eq. (1), printed equation (bar, heat treatment not stated; DSC) (CC BY 3.0) | 300–500 K (stated 298–800 K) | Pawel & Williams 1985, ORNL/TM-9616, Table 5 (aged condition), compared at 300, 400, 500 K: 2.43 % at 300 K (independent) | 2–3 % (3 % shown) |
| `inconel_718_vs_temperature` | k | same paper, Eq. (9), calculated by the authors from their measured diffusivity, c_p and density | 300–500 K (stated 298–800 K) | same table, at 300, 400, 500 K: 9.12 % at 400 K (independent) | 3–5 % (spread shown) |
| `inconel_718_vs_temperature` | density | Pawel & Williams 1985, Table 5: 8.24 Mg/m³ at 293 K (aged condition), a value at a stated temperature | 293 K only | Agazhanov et al. 2019: 8.17 ± 0.08 g/cm³ at an unstated room temperature: 0.85 % (temperatures differ, not adjusted) | not stated (spread shown) |

Kim recommends the same values for Type 316 and 316L, so the table also stands for 316 within its
spread. Kim's values are estimates: least-squares fits to older measurements, extrapolated to the
melting range.

For Inconel 718, the c_p and k equations are stated for 298–800 K, but the second source prints
300, 400 and 500 K only, so the tables are entered at 300–500 K; 298–300 K and 500–800 K rest on one
source and are listed under `not_entered`, and a temperature there is refused (`OutOfRange`). The
equations cover the low-temperature phase only. The paper places the onset of a phase transformation at 760 K on heating and the first DSC peak at
823.15 K, and its equations end at 800 K. The second source is the aged condition, and it notes
that aged material conducts about 2 % more. The k spread of 9.12 % is close to the class tolerance
(10 %), and the second source is higher at all three temperatures. A transient heat run with this
record covers 300–500 K: galerkin's transient heat solve takes k(T) as a `ThermalConductivityModel`
over that range and refuses an initial or prescribed temperature outside it; it takes the volumetric
heat capacity as a constant, so ρ c_p enters at one chosen temperature (the density is the 293 K
constant). simcase's transient heat kinds read no whole library material. A local record's property
reference to this record is refused by name, since its k is an equation and is not sampled into a table.

**Registered, not entered.** Each item keeps its numbers under `not_entered` in the data file:

- 316L thermal expansion, 500–1675 K: Pichler's density fit (the wire's length is held in pulse
  heating, so D₀/D is the volume ratio) against Kim's Eq. (24). The spread is 20.96 % at 500 K,
  falling to 0.37 % at 1650 K, beyond twice the class tolerance (10 %) below 1100 K.
- 316L thermal conductivity, 304L c_p, k and α (Kim, 300–1700 K): no independent second source.
- E(T) of 304 and 316 above 300 K: no openly reusable printed source found.
- All 4–300 K data of 304, 316, 5083, 6061-T6, Ti-6Al-4V, OFHC copper, Inconel 718 and Invar
  (the NIST cryogenic material pages, fit equations kept verbatim): the second sources found
  (NBS Monograph 29, NIST Monograph 177, *LNG Materials and Fluids*, the Battelle superconducting
  machinery handbook, TPRC) are in those pages' own reference lists.
- Carbon steel, aluminium 5083 and 6061, Ti-6Al-4V, Invar and copper above 300 K: no printed table
  from a US-government or openly licensed source; producer data sheets are not used.
- Inconel 718 c_p and k at 298–300 K and 500–800 K: one source (Agazhanov et al. 2019); the
  second source covers 300–500 K.
- Inconel 718 thermal expansion: the second source prints strain (% expansion) at three
  temperatures, not α; an α from it would be a derivative of a table. The high-temperature phase
  (Agazhanov et al. Eqs. (3), (5), (10), 1070-1473 K) has no second source.
- E(T) of Inconel 718, Ti-6Al-4V and 316L: one openly licensed source each (Rehmer et al. 2023,
  Sci. Data, CC BY 4.0, data workbooks); no independent second source found.
- 304 c_p and k from Tuli, Dutta & Mukherjee 2026 (CC BY 4.0): fitted model output whose form is
  printed only as an image, and whose independence from Kim cannot be decided.
- Ti-6Al-4V (the openly licensed papers are on additively manufactured material), 6061, carbon
  steel, copper E and α: no pair under the rules.

Two checks of the sources against their own printed values are registered, not met. Neither
changes an entered value: Kim's Eq. (24) reproduces his Table 7 within half the last printed digit
at 12 of 14 temperatures (0.561 digit off at 800 K, 0.500 at 1200 K; Table 7 was computed from
densities and Eq. (24) fitted to it), and Pichler's Table 6 V/V0 is not D₀/D to 5×10⁻⁴ (up to
1.44×10⁻³ at 1000 K; the column rises linearly by 0.008 per 100 K).

Terms. Pichler et al.: an official NIST contribution, not subject to copyright in the United States,
and CC BY 4.0. ANL-75-55: a contractor report whose notice claims no copyright. The NIST cryogenic
pages are not Standard Reference Data; NIST's statement for non-SRD data (17 U.S.C. §105) is kept with
their numbers. Agazhanov et al.: CC BY 3.0 (attribution to the authors, title, journal citation and
DOI). ORNL/TM-9616: a report of a US Department of Energy contractor laboratory whose notice claims no
copyright.

### Further metals

`metal_tables.json` holds five more element records and adds properties to the records above, read by the same
loader. New records are listed after the alloys. An addition appends a property to an existing record and never
replaces one. A table is entered only over the span of the temperatures compared, inside one solid phase and, for
iron, below the Curie point. Class M tolerances: specific heat 3 %, thermal expansion
5 %.

| name | property | source | range | second source, largest spread | stated uncertainty |
|---|---|---|---|---|---|
| `iron_vs_temperature` | c_p (alpha phase) | Desai 1986, Table 2 | 298.15–1000 K, 18 points | NIST-JANAF Fe(cr): 0.21 % at 500 K (partly dependent) | ±2 % |
| `molybdenum_vs_temperature` | c_p | Desai 1987, Table 14 | 298.15–2800 K, 34 points | NIST-JANAF Mo(cr): 0.98 % at 1900 K (partly dependent) | ±2 % |
| `magnesium_vs_temperature` | c_p | NASA/TP-3287/REV1 (2001), Table III.28 | 298.15–900 K, 10 points | NIST-JANAF Mg(cr): 0.38 % at 298.15 K (partly dependent) | not stated (3 % shown) |
| `lead_vs_temperature` | c_p | same report, Table III.38 | 298.15–600 K, 8 points | NIST-JANAF Pb(cr): 1.12 % at 600 K (partly dependent) | not stated (3 % shown) |
| `zinc_vs_temperature` | c_p | same report, Table III.51 | 298.15–600 K, 5 points | NIST-JANAF Zn(cr): 0.79 % at 600 K (partly dependent) | not stated (3 % shown) |
| `aluminum_vs_temperature` (added) | c_p | same report, Table III.2 | 298.15–900 K, 8 points | NIST-JANAF Al(cr): 2.75 % at 900 K (partly dependent) | not stated (3 % shown) |
| `copper_vs_temperature` (added) | α | NIST SRM 736 certificate (1990) | 293–560 K, 15 points | Hidnert 1922, length equation of hot-rolled electrolytic copper, 16–300 °C: 1.76 % at 560 K (independent) | ±0.03×10⁻⁶ 1/K |
| `tungsten_vs_temperature` (added) | α | NBS SRM 737 certificate (1976) | 180–750 K, 17 points | Hidnert & Sweeney 1925, length equation, −105 to 502 °C: 4.96 % at 180 K (independent) | ±0.03×10⁻⁶ 1/K |

"Partly dependent" means that two groups evaluated partly the same measurements and neither took the other's values.
The structural alloys above use a stricter reading: there, a source that only appears in the primary's reference list
does not count as a second source. For iron, Desai is also a co-author of the Hultgren compilation on which JANAF's
values rest above 400 K. All pairs were registered before the differences were computed. Molybdenum's printed value
at 1900 K lies below a smooth curve through its neighbours, and the table's own enthalpies suggest a misprint; it is
kept as printed.

The second sources for α print a length, L = L₀ (1 + a t + b t²) with t in °C. The exact rule
`alpha_from_length_polynomial` gives α = a + 2 b t; the different reference lengths (0 °C and 293 K) change α by less
than 0.05 % and are not adjusted. The certificates reach further (copper 20–800 K, tungsten 80–1800 K), but outside the
ranges above they are the only source, so those parts are not entered. As for every record, a spread is the
difference divided by the mean of the two values. Tungsten's 4.96 % at 180 K is close to the 5 % tolerance; divided
by the primary value instead it would be 5.09 %, just outside.

**Registered, not entered.** Each item keeps its reason under `not_entered`:

- Titanium c_p (alpha phase), 298.15–1100 K: NASA/TP-3287/REV1 Table III.46 against NIST-JANAF is registered, not met.
  The largest spread is 13.29 % at 1100 K, beyond twice the class tolerance (6 %); it is 3.28 % at 800 K and at most
  1.91 % at the other eight temperatures. The registered range is not shortened after the comparison.
- Iron thermal conductivity: registered, not met. The second source's equation (Hust & Lankford 1984) had to reproduce
  its report's own Table 4.4.1 within 0.5 W/(m K) at 30 points before any comparison; one misses (78.48 against 79 at
  300 K, RRR 100). The pair with Ho, Powell & Liley was not compared.
- Iron electrical conductivity: no source with established copying terms to compare Hust & Lankford's equation with.
- Magnesium oxide and aluminum oxide c_p: USGS Bulletin 2131 and NIST-JANAF rest on the same measurements.

Terms. The SRM certificates and the Bureau of Standards papers are works of the U.S. Government (17 U.S.C. 105).
NASA/TP-3287/REV1: the NASA Technical Reports Server marks it public use permitted. The Desai articles
(*J. Phys. Chem. Ref. Data* **15**, 967 and **16**, 91; © the U.S. Secretary of Commerce, assigned to the American
Institute of Physics and the American Chemical Society) are quoted as the other tables: one column of selected rows,
with page and table. NIST-JANAF appears only as comparison values at the temperatures both sources print.

### Fluids at 1 atm

`fluid_tables.json` holds air and liquid water at 1 atm, read by the same loader and listed last.
Each property is the source's printed points (linear between them, refused outside them), entered only
with an independent second source compared at the temperatures both print. A property may have several second
sources, each judged by the same rule; a second source may be one printed point at a stated temperature, compared
there only. The key `dynamic_viscosity` (Pa s) is new, with a class R tolerance of 2 %, stored in that file. Class R
tolerances otherwise: density 0.5 %, thermal conductivity 2 %, specific heat 1 %. Nothing reads these tables
automatically: the flow engines take constant properties (see the example below). The 293.15 K constants
`dry_air` and `liquid_water` are unchanged.

| name | property | source | range | second source, largest spread | stated uncertainty |
|---|---|---|---|---|---|
| `dry_air_vs_temperature` | density | NBS Circular 564 (Hilsenrath et al. 1955), Table 2-2, 1 atm | 200–1000 K (10 K to 800 K, then 50 K) | NASA TP-1906 (Gordon 1982) Table 1A, the ideal-gas law with NASA's molar mass: 0.23 % at 200 K | not stated (0.5 % shown) |
| `dry_air_vs_temperature` | c_p | Circular 564, Table 2-3, 1 atm | 200–1000 K | TP-1906 (JANAF 1977 ideal gas): 0.16 % at 310 K | not stated (1 % shown) |
| `dry_air_vs_temperature` | dynamic viscosity | Circular 564, Table 2-8 | 200–1000 K | TP-1906 (Hanley & Ely 1973 via a mixture rule): 3.02 % at 1000 K, *wide* | "within 2 percent" (spread shown) |
| `liquid_water_vs_temperature` | density | Thiesen 1904, NBS Circular 19 (1924), Table 31 | 273.15–314.15 K | Chappuis 1907, same Circular, Table 32: 0.001 % | not stated (0.5 % shown) |
| `liquid_water_vs_temperature` | dynamic viscosity | Bingham & Jackson 1918, Table 6 (1 °C steps) | 278.15–368.15 K | Hardy & Cottington 1949: 0.30 % at 95 °C (possibly not independent: their scale is set to Bingham & Jackson's 1.0050 cP at 20 °C, which is not compared); Swindells, Coe & Godfrey 1952, an absolute measurement at 20 °C: 0.31 % | not stated (2 % shown) |
| `liquid_water_vs_temperature` | c_p | Osborne, Stimson & Ginnings 1939, Table 6 | 278.15–368.15 K | Barnes 1909 (as printed in the same paper, Table 9): 0.28 % at 95 °C | not stated (1 % shown) |
| `liquid_water_vs_temperature` | static relative permittivity | Malmberg & Maryott 1956, J. Res. NBS 56, Table 2 (5 °C steps) | 283.15–363.15 K | Fernández et al., bridge measurements printed in JPCRD 24, 33 (1995): 0.20 % at 10 °C, over ten temperatures | ±0.05 (0.09 %; the spread is shown) |

For the air density, the second source is the ideal-gas law with NASA's molar mass (28.9651 g/mol), so this pair
checks only Circular 564's molar mass and its small non-ideality at 1 atm. The air c_p is compared with ideal-gas
values; the real-gas part at 1 atm is not corrected for. Temperatures are the sources' own (hydrogen scale, ITS-27,
IPTS-48) and are not converted to ITS-90. The water densities are in grams per millilitre of the 1901 litre
(1 ml = 1.000028 cm³) and converted exactly.

The permittivity of water is in `dielectric_tables.json`, which adds `relative_permittivity` to the water record, with a
class R tolerance of 0.5 %. It is the **static** value: it gives no loss, and it does not hold at microwave
frequencies, where the permittivity of water falls and its loss rises. The source also prints 0–5 °C and 95–100 °C, which
are not entered because the second source has no partner there or the source has no measurement. Both sources had been
seen before the tolerance was registered. The two sources' temperatures were paired on ITS-90 to within 0.005 K. The
equation in the text of the 1956 paper has a misprint (0.4008 for 0.40008, as its abstract prints it), so the table is
stored, not the equation. No simulation document reads this table: evaluate it and give the number.

```python
water = physmat.material("liquid_water_vs_temperature").properties
float(water["relative_permittivity"](temperature=298.15))     # 78.304
water["relative_permittivity"](temperature=373.15)            # OutOfRange: the table ends at 363.15 K
```

**Registered, not entered.** Each item keeps its reason, and its numbers where there are any, under `not_entered`:

- Air thermal conductivity, 200–600 K: Circular 564 Table 2-9 against TP-1906 is registered, not met. The
  largest spread is 4.85 % at 500 K, beyond twice the class tolerance (4 %) at 400–600 K; Circular 564 states its
  conductivity "within 4 percent".
- Water thermal conductivity: no pair under the rules (NSRDS-NBS 8, a 1966 contractor compilation in the NSRDS
  series, is not used; Jakob 1920 could not be fetched).
- Water density above 41 °C: one source (Thiesen); the steam-table values of 1939 are a refit of the same data.
- A MIL-PRF-23699 turbine oil and glycol-water: no usable pair (one usable property, or one open source).

Four checks of the sources against their own equations are registered, not met. None changes an entered value:
Circular 564's viscosity equation misses its table by more than half the last printed digit at 20 of 65 entered
temperatures (worst 1.3 digits at 780 K), its conductivity equation at 6 of 41 (worst 0.87 digit at 230 K);
Bingham & Jackson's Eq. (10), in the form they print, misses their Table 6 at 42 of 91 entered points (worst
4.8 digits at 6 °C, 0.03 %); Osborne et al.'s equation misses their Table 6 at 3 of 91 points (by 0.51 digit).

Terms. NBS and NIST publications by employees are not subject to copyright in the United States, and NIST grants
reprinting of its technical series; Circular 19 (1924) and the 1918 Bulletin are also in the US public domain by
age. NASA TP-1906: NASA's copyright determination is "public use permitted". NIST Standard Reference Data (the
Chemistry WebBook) is copyrighted and is not used here.

Example: the engines take constants, so evaluate the tables at a film temperature and pass the numbers. Thermal
conductivity of air and water is not entered: give it from your own source.

```python
import physmat

air = physmat.material("dry_air_vs_temperature").properties
T_film = 0.5 * (400.0 + 300.0)                                   # wall and free stream, K
mu = float(air["dynamic_viscosity"](temperature=T_film))         # Pa s
rho = float(air["density"](temperature=T_film))                  # kg/m^3
cp = float(air["specific_heat"](temperature=T_film))             # J/(kg K)

# flow2d (flow.navier_stokes2d): a document material of constants
materials = {"air": {"dynamic_viscosity": f"{mu!r} Pa s", "mass_density": f"{rho!r} kg/m^3",
                     "source": "physmat dry_air_vs_temperature at 350 K"}}

# conjugate heat (galerkin.conjugate_heat.solve_conjugate_heat): rho c_p per region
volumetric_heat_capacity = {"fluid": rho * cp, "solid": 0.0}

water = physmat.material("liquid_water_vs_temperature").properties
water["density"](temperature=320.0)     # OutOfRange: the water density table ends at 314.15 K
```

## Nonlinear material data (sourced, refused outside the source's range)

`physmat.nonlinear_names()` lists records whose properties are nonlinear material data: 16
magnetization curves of non-oriented electrical steels (`electrical_steel_<grade>`, property
`magnetization_curve`) and the Ogden constants of Treloar's natural rubber
(`natural_rubber_treloar_1944`, property `hyperelastic_ogden`). They have new names; no other
record changes. `physmat.material` finds them by their exact names. Each property's `value` is an
object (`physmat.MagnetizationCurve`, `physmat.OgdenConstants`), not a function of temperature; it
holds at the source's condition (`condition`).

```python
curve = physmat.material("electrical_steel_m270_35a").properties["magnetization_curve"]
c = curve.value
c.points                                  # [(2500.0, 1.6031...), (5000.0, 1.6963...), (10000.0, 1.8126...)]: (H A/m, B T)
c.flux_density(magnetic_field=4000.0)     # linear in H between the points
c.field_strength(magnetic_flux_density=1.65)   # the exact inverse, linear in B
c.flux_density(magnetic_field=1000.0)     # OutOfRange: below the first point; nothing is extrapolated
curve.cross_check, curve.relative_uncertainty

rubber = physmat.material("natural_rubber_treloar_1944").properties["hyperelastic_ogden"].value
rubber.moduli, rubber.exponents           # mu_p (Pa), alpha_p
rubber.shear_modulus                      # sum(mu_p alpha_p) / 2 = 414 kPa
rubber.uniaxial_nominal_stress(stretch=2.0)    # incompressible, Pa; refused outside stretch 1 to 7.6
```

- **Magnetization curves.** The sources print the typical peak polarization J at 50 Hz and peak field
  strengths 2500, 5000 and 10000 A/m; physmat stores B = J + mu0 H, computed exactly from the printed
  decimals and rounded once (`polarization` keeps J). `flux_density` is linear in H between the
  points and `field_strength` is its exact inverse. Below 2500 A/m and above 10000 A/m both raise
  `physmat.OutOfRange`: the knee and the low-field part of the curve are **not** in the sources'
  tables and are not entered. These are AC (50 Hz) typical values, not a DC normal curve, and the
  sheets do not restate the test method or direction.
- **Ogden constants.** Ogden's (1972) three-term fit to all three of Treloar's (1944) tests, printed
  in kg cm⁻² (kilogram-force; × 98066.5 to Pa, exact). `uniaxial_nominal_stress` is the
  incompressible uniaxial nominal stress, refused outside stretch 1 to 7.6 (the range of Treloar's
  uniaxial data; neither fit paper prints its range). It is one historical compound, not a generic
  rubber.
- **How a record entered.** As for the constants and the temperature tables: an independent second
  source is compared at points fixed before any comparison, with a class tolerance of this file
  (B: flux density at the same field strength, 10 %; H: incompressible uniaxial nominal stress at
  stretch 1.25, 1.5, ... up to the common range, 10 %). Within the tolerance a record enters; up to
  twice it enters flagged *wide* in `cross_check`; beyond that, or without an independent second
  source, it does not enter and the data file keeps the numbers under `not_entered`.
  `relative_uncertainty` is the largest spread.

| name | primary J at 2500, 5000, 10000 A/m (T) | second | largest spread |
|---|---|---|---|
| `electrical_steel_m270_35a` | 1.60, 1.69, 1.80 | 1.54, 1.65, 1.77 | 3.81 % at 2500 A/m |
| `electrical_steel_m300_35a` | 1.53, 1.62, 1.74 | 1.55, 1.65, 1.78 | 2.26 % at 10000 A/m |
| `electrical_steel_m330_35a` | 1.56, 1.65, 1.77 | 1.56, 1.66, 1.78 | 0.60 % at 5000 A/m |
| `electrical_steel_m310_50a` | 1.53, 1.62, 1.74 | 1.57, 1.66, 1.79 | 2.81 % at 10000 A/m |
| `electrical_steel_m330_50a` | 1.53, 1.62, 1.74 | 1.58, 1.67, 1.79 | 3.21 % at 2500 A/m |
| `electrical_steel_m350_50a` | 1.58, 1.67, 1.78 | 1.58, 1.67, 1.79 | 0.56 % at 10000 A/m |
| `electrical_steel_m400_50a` | 1.59, 1.67, 1.79 | 1.58, 1.67, 1.79 | 0.63 % at 2500 A/m |
| `electrical_steel_m470_50a` | 1.59, 1.67, 1.79 | 1.58, 1.67, 1.79 | 0.63 % at 2500 A/m |
| `electrical_steel_m530_50a` | 1.61, 1.70, 1.81 | 1.59, 1.68, 1.80 | 1.25 % at 2500 A/m |
| `electrical_steel_m600_50a` | 1.63, 1.71, 1.82 | 1.63, 1.72, 1.83 | 0.58 % at 5000 A/m |
| `electrical_steel_m700_50a` | 1.62, 1.71, 1.82 | 1.64, 1.72, 1.84 | 1.22 % at 2500 A/m |
| `electrical_steel_m800_50a` | 1.63, 1.71, 1.82 | 1.65, 1.74, 1.85 | 1.73 % at 5000 A/m |
| `electrical_steel_m400_65a` | 1.57, 1.66, 1.78 | 1.58, 1.68, 1.79 | 1.19 % at 5000 A/m |
| `electrical_steel_m470_65a` | 1.60, 1.69, 1.80 | 1.59, 1.68, 1.80 | 0.63 % at 2500 A/m |
| `electrical_steel_m600_65a` | 1.62, 1.71, 1.82 | 1.60, 1.69, 1.80 | 1.24 % at 2500 A/m |
| `electrical_steel_m800_65a` | 1.64, 1.73, 1.84 | 1.65, 1.74, 1.85 | 0.61 % at 2500 A/m |

Primary: SIJ Acroni technical data sheets SIWATT M…-1/1-2023-EN, typical values. Second: Cogent Power
(Surahammars Bruks AB), *Electrical Steel Non Oriented Fully Processed*, "Typical magnetic properties
at 50 Hz", p. 6. Two producers' measurements of the same EN 10106 grade.

`natural_rubber_treloar_1944` entered **wide**: Ogden (1972) as tabulated by Twizell and Ogden
(1983, Table 1) against the independent fit of Connolly, Mackenzie and Comlekci (2017, Table 2,
column "Abq", read in Abaqus's form W = Σ 2μᵢ/αᵢ² (…), which the paper does not print): largest
spread 10.00 % at stretch 7.5 over 26 stretches. Their other converged fit ("H-J") gives 4.43 %; the
more conservative column was chosen, after both had been compared. Both fit the same data, so the
agreement says the constants represent Treloar's data, not that a second rubber was measured.

**Using them in galerkin.** physmat does not import galerkin; the user hands the numbers over.

```python
import numpy as np
from galerkin.magnetostatics import BHCurve
from galerkin.hyperelasticity3d import Ogden

b, h = physmat.material("electrical_steel_m400_50a").properties["magnetization_curve"].value.bh_points()
steel = BHCurve(magnetic_flux_density=np.r_[0.0, b], magnetic_field=np.r_[0.0, h])

rubber = physmat.material("natural_rubber_treloar_1944").properties["hyperelastic_ogden"].value
model = Ogden(rubber.terms)            # with youngs_modulus = 2 * rubber.shear_modulus * (1 + nu)
```

- `BHCurve` needs the origin, which the sources do not give: the segment from (0, 0) to the first
  point is the user's choice (a straight line here, a relative permeability of about 500), and galerkin
  interpolates H(B) with PCHIP and continues beyond the last point with slope mu0, where physmat
  refuses. A field below 2500 A/m therefore runs on an assumed curve.
- galerkin's `Ogden` is compressible and takes the shear modulus from the Young's modulus and Poisson
  ratio given to the solver; the record is incompressible and gives no Poisson ratio. A unit cube in
  homogeneous uniaxial stretch 1.5 with nu = 0.4999 gives the record's nominal stress within
  0.004 % (the test requires 1 %). galerkin does not refuse a stretch outside 1 to 7.6.

**Not entered** (numbers and reasons in the data file's `not_entered`): the full typical curves of
the EN 10106 grades (only one producer's full tables were found), AK Steel M-19 (its only printed
table may not be incorporated in software without authorization), low-carbon steel and pure iron
(no public table pair); Treloar's Mooney–Rivlin constants (the two fits found differ by 169 % as
printed); generic rubbers by hardness (no source pair for one compound); and every plastic flow curve:
OFHC copper (Johnson & Cook 1983 against Bonora et al. 2015: about 119 % at plastic strain 0.02),
aluminium 6061-T6 (no fit with a stated plastic strain range) and SAC305 (no two open room-temperature
flow curves; published Anand sets differ by an order of magnitude). physmat therefore has no flow-curve
kind; `galerkin.plasticity3d` keeps taking its yield stress and hardening modulus directly.

## Electrical and dielectric records (sourced, room temperature)

`physmat.electrical_names()` lists records of electrical conductivity σ (S/m), relative
permittivity ε_r and loss tangent tan δ (dimensionless) at room temperature, each with its source,
condition, `relative_uncertainty` and an independent cross-check. The names end in `_electrical`, so
`copper`, `copper_vs_temperature` and every other record keep their values and meanings.

```python
cu = physmat.material("copper_electrical")
s = cu.properties["electrical_conductivity"]
s.value, s.unit                  # 59594755.66150179 S/m: 1 / (1.678e-8 Ohm m), Matula 1979 at 293 K
s.condition, s.cross_check       # the source's condition; WebElements, relative spread 2.47 %
physmat.material("tungsten_vs_temperature").property("electrical_conductivity", temperature=1500.0)
```

- **How a value entered.** As for the thermal and mechanical constants: a primary and an independent
  second source, the relative spread |a − b| / mean against a class tolerance fixed before any value was
  collected (σ: metals 5 %, solders 10 %; ε_r: ceramics and glass 5 %, polymers and laminates 10 %;
  tan δ: 50 %). Within the tolerance a value enters, up to twice it enters *wide*, beyond that it does
  not enter and the data file keeps its numbers and reason under `not_entered`.
- **Conversion.** A source that prints a resistivity is stored as printed with its exact scale, and σ is
  `float(1 / (Fraction(printed) * Fraction(scale)))`, one rounding. A conductivity printed in %IACS uses
  100 %IACS = 58 MS/m exactly. Loading refuses a stored value that is not the conversion of the printed
  one.
- **Frequency.** ε_r and tan δ are compared only when both sources state the same frequency (within 10 %).
  The property's `condition` names the frequency. A source stating no frequency is not used, and loading
  refuses a pair at different frequencies. A loss tangent printed only as "< x" is not used.

| name | σ (S/m) | source | second source, relative spread |
|---|---|---|---|
| `copper_electrical` | 5.959×10⁷ | Matula 1979, Table 2, 293 K | WebElements: 2.47 % |
| `aluminum_electrical` | 3.774×10⁷ | Desai, James & Ho 1984, Table 1, 293 K | WebElements: 1.87 % |
| `gold_electrical` | 4.517×10⁷ | Matula 1979, Table 5, 293 K | WebElements: 0.63 % |
| `silver_electrical` | 6.301×10⁷ | Matula 1979, Table 11, 293 K | WebElements: 2.67 % |
| `tungsten_electrical` | 1.894×10⁷ | Desai, Chu, James & Ho 1984, Table 5, 293 K | WebElements: 2.25 % |
| `molybdenum_electrical` | 1.873×10⁷ | Desai, Chu, James & Ho 1984, Table 3, 293 K | WebElements: 2.95 % |
| `brass_c26000_electrical` | 1.624×10⁷ | Copper Development Association, 28 %IACS at 20 °C | Wieland M30, 16 MS/m: 1.49 % (possibly not independent) |
| `stainless_steel_304_electrical` | 1.395×10⁶ | Flynn, NBS Report 9869 (1968), one AISI 304 sample, 20 °C, ±0.5 % | Swiss Steel 1.4301 sheet, 20 °C: 1.80 % |
| `ti6al4v_electrical` | 5.848×10⁵ | NASA-CR-123775 materials data handbook (1972), 20 °C | Aerospace Specification Metals sheet, temperature not stated: 4.01 % (possibly not independent) |

WebElements gives no source per value, so it may share the evaluations' underlying measurements; each
cross-check says so.

**Limitations: values not entered.** Each is kept under `not_entered` in `electrical.json` with its reason:

- **Source terms restrict copying (not used):** the 1 MHz ε_r of 96 % alumina, aluminum nitride and fused
  silica. One source of each has terms of use that restrict copying its content. No number from such a
  source is copied into physmat; only the other source's value is kept. For stainless steel 304 and
  Ti-6Al-4V, producer sheets with such terms were replaced by NBS and NASA reports.
- **No primary evaluation reached:** nickel and tin (only a web compilation).
- **Spread beyond twice the tolerance:** SAC305 solder, 23.9 % between two producers' sheets against
  2 × 10 %.
- **Loss tangent:**
  - 96 % alumina and aluminum nitride: the second source prints a "dielectric loss factor" without
    saying whether it is tan δ or ε_r tan δ.
  - Fused silica: a single source.
- **Package polymers, single source or none at a stated frequency:** FR-4 (Isola 370HR, 1 GHz), polyimide
  film (DuPont Kapton HN, 1 kHz), epoxy mold compound (Resonac CEL-9220HF10, 1 MHz), solder mask (Taiyo
  PSR-4000 D10ME, 1 MHz), underfill, and PTFE (two copies of one origin).

There is no frequency dependence, no temperature dependence of ε_r or tan δ, no anisotropy and no
semiconductor conductivity here. simcase does not read these records: its electromagnetic materials
come from local records.

## Air (Ciddor 1996)

`vacuum` is n = 1. `standard_air` is moist air after P. E. Ciddor,
"Refractive index of air: new equations for the visible and near infrared",
*Appl. Opt.* **35**, 1566–1573 (1996), implemented from the published equations:
dispersion of standard dry air with the CO2 correction, dispersion of water
vapour, the BIPM 1981/91 moist-air density (saturation vapour pressure,
enhancement factor, compressibility Z) and the density-ratio mixing rule.

```python
std = physmat.material("standard_air")                # 15 °C, 101325 Pa, 0 % RH, 450 ppm CO2
std.refractive_index(vacuum_wavelength=6.33e-7)       # 1.00027653
lab = physmat.ciddor_air(temperature=293.15, absolute_pressure=101325.0,
                         relative_humidity=0.5, co2_mole_fraction=450e-6)   # 20 °C; all four required
lab.refractive_index(vacuum_wavelength=6.33e-7)       # 1.00027137
lab.property("density", temperature=293.15)           # 1.19925 kg/m³, BIPM 1981/91 (temperature in K)
warm = physmat.ciddor_air(temperature=298.15, absolute_pressure=101325.0,
                          relative_humidity=0.5, co2_mole_fraction=450e-6)  # the same air at 25 °C
physmat.ciddor_air(temperature=293.15, absolute_pressure=101325.0, relative_humidity=None,
                   co2_mole_fraction=450e-6, vapor_pressure=1200.0)   # the water as its partial pressure in Pa
```

The conditions are `temperature` in K, `absolute_pressure` in Pa,
`relative_humidity` as a fraction (or `vapor_pressure`, the partial pressure of
water vapour in Pa, with `relative_humidity=None`) and `co2_mole_fraction`
(450e-6 is 450 ppm). Ciddor's equations take °C and ppm; `ciddor_air` derives them
with the decimal rule, `Fraction(repr(T)) − 273.15` and `Fraction(repr(x)) · 10⁶`, so
233.15 K is exactly −40 °C (`233.15 − 273.15` would give −39.99999999999997) and
`ciddor_air(temperature=288.15, ...)` is the `standard_air` record bit for bit. The
material's `datum_temperature` is the given `temperature`. Ciddor states the
equations for 0.3–1.69 µm, 233.15–373.15 K (−40 to +100 °C), 80–120 kPa, 0–100 % RH
and a CO2 mole fraction of 0–0.002 (0–2000 ppm) with an uncertainty of 2–5e-8 in n
under laboratory conditions (NIST estimates about 2e-8 at k = 2, up to 1e-7 at the
extremes). Wavelengths outside the range raise `OutOfRange`; conditions outside
the ranges raise when the material is built unless `strict=False`, which
extrapolates the formulas. The density `Property` is the BIPM equation at the
material's pressure, humidity and CO2 as a function of temperature in kelvin. It
raises `OutOfRange` outside 233.15–373.15 K, and extrapolates only for a material
built with `strict=False`.
The humidity model uses Ciddor's Davis (1992) saturation vapour pressure over
water; below 0 °C NIST uses a different, over-ice formula, so humid sub-zero air
differs at the 1e-9 level.

## Thermal conductivity of metals versus temperature (Hust & Lankford 1984)

The `thermal_conductivity` property of Cu and Al, and
`physmat.metal_thermal_conductivity` for Cu, Al and W, evaluate the equation of
J. G. Hust and A. B. Lankford, *Thermal conductivity of aluminum, copper, iron,
and tungsten for temperatures from 1 K to the melting point*, NBSIR 84-3007, National Bureau of Standards (1984),
[doi:10.6028/NBS.IR.84-3007](https://doi.org/10.6028/NBS.IR.84-3007). One
equation per metal, with the residual resistivity ratio RRR = ρ(273 K)/ρ(0 K) as
the purity parameter (report Eqs. 1.1.3–1.1.6 and 1.2.2; T in K, λ in W/(m K)):

```
λ    = 1 / (W0 + Wi + Wi0)
W0   = β / T,            β = ρ0 / L0,   ρ0 = ρi,273 / (RRR − 1),   L0 = 2.443e-8 V²/K²
Wi   = P1 T^P2 / (1 + P1 P3 T^(P2+P4) exp(−(P5/T)^P6)) + Wc(T)
Wi0  = P7 Wi W0 / (Wi + W0)
```

W0 is the electron–defect (residual) resistivity, Wi the intrinsic
electron–phonon resistivity, Wi0 their interaction term and Wc a small empirical
correction; the parameters P1–P7 and Wc are the report's (Sections 2.1, 3.1, 5.1;
for copper P7 = 0.838/βr^0.1661 with βr = β/0.0003), ρi,273 = 15.4, 24.8 and
48.4 nΩ m for Cu, Al and W (Section 1.5). No table of the report is stored.

```python
cu = physmat.material("Cu")
cu.property("thermal_conductivity", temperature=np.array([4.0, 20.0, 77.0, 300.0]))   # 628, 2420, 544, 397 (RRR 100)
physmat.metal_thermal_conductivity("Cu", temperature=20.0, residual_resistivity_ratio=300.0)   # 5073: purer copper
physmat.metal_thermal_conductivity("W", temperature=300.0, residual_resistivity_ratio=100.0)   # 175.6
physmat.MINIMUM_TEMPERATURE                                         # 1.0 K: the validity starts at 1 K
```

- **RRR 100 in the library** for Cu and Al: a column of the report's own tables,
  the OFHC-copper grade of the NIST cryogenic fits (Hust & Lankford put commercial
  copper wire at RRR 50–500), and within 2 % of the handbook 300 K constants it
  replaces (Cu 397 vs 401, Al 234 vs 237, W 176 vs 174 W/(m K)).
  `metal_thermal_conductivity` takes the purity as `residual_resistivity_ratio`
  (required); below ~100 K the value depends strongly on it (Cu at 20 K: 843,
  2408, 5054 W/(m K) for RRR 30, 100, 300). The metal name is exact: `"Cu"`, `"Al"`
  or `"W"`.
- **Validity**: `MINIMUM_TEMPERATURE` (1 K) to the melting point (Cu 1357.77 K, Al 933.47 K, W 3695 K),
  annealed bulk specimens; the report represents its primary data within about
  ±15 % (Cu; 20 % for unannealed specimens), random deviations without an RRR trend
  (Al) and ±7 % (W), and notes that the copper fit becomes progressively less valid
  below RRR 20. Temperatures outside the range raise `OutOfRange` unless
  `strict=False`. RRR must exceed 1 (`ValueError`); outside the RRR range of the
  fitted data (Cu 20–1800, Al 13–16800, W 30–170) the function raises `OutOfRange`
  unless `strict=False`, which extrapolates (the report's own tables extend to
  RRR 3000, 10000 and 300).
- **Checks** (`tests/physmat/test_conductivity_temperature.py`, pre-registered
  gates): the report's Tables 2.4.1 (Cu) and 3.4.1 (Al) are reproduced within
  1.5 % (one Al entry, 229 W/(m K) at 700 K for RRR 100, is a misprint above the
  purer columns and excluded); Cu RRR 100 agrees with the NIST Cryogenic Material
  Properties OFHC fit (RRR 100; data from NIST Monograph 177) within 2.3 % at 4,
  20, 77, 150 and 300 K (RRR 50 and 300: 3.0 % and 0.6 %) and with the Ho, Powell &
  Liley (1972) recommended values within 4.3 % from 100 to 1300 K; Al and W agree
  with Ho, Powell & Liley within 3.8 % (150–900 K) and 4.0 % (100–3000 K), and at
  100 K at the purity of their specimens within 2 %. For tungsten the report's
  printed parameters reproduce its Table 5.4.1 within 2 % except around the
  conductivity maximum of the purer columns, where the table lies above the
  equation by up to 3.5 % (RRR 100, 14–50 K) and 7.2 % (RRR 300, 9–50 K); the
  parameters were re-read from a high-resolution rendering of the scan and are
  as printed, so this is an inconsistency of the source, recorded and not
  corrected. Cu and W have a single maximum (22 K, 2447 and 786 W/(m K) at RRR
  100) and fall monotonically to 300 K; Al (24 K, 1630 W/(m K)) falls to a shallow
  minimum near 242 K and rises 0.5 % to 300 K, as in the report's table and in Ho,
  Powell & Liley.
- **Provenance**: the report is a work of the United States Government and not
  subject to copyright in the United States (17 U.S.C. 105); its status outside
  the US is not settled by that statute and is recorded in the package `NOTICE`
  and [third-party software](../../third-party.md#data-and-published-numbers),
  not decided here. Tungsten is not yet a built-in material (it has no optical
  model); use `physmat.metal_thermal_conductivity("W", ...)`.

## Optical models

`physmat.constant_model(refractive_index=...)` and
`physmat.sellmeier_model(strength=..., resonance_wavelength_squared=... or
resonance_wavelength=..., constant=1.0, valid_vacuum_wavelength=None)` build the two
forms a document's `refractive_index` accepts, from SI values: n + i k (a `-0.0`
imaginary part is kept), and n² = constant + Σ strengthᵢ λ²/(λ² − Cᵢ) with Cᵢ in m² or
the resonance wavelength in m, and the validity range in m (`(None, high)` for an
open lower bound). Wrap one in `physmat.Material(name, model)`. They convert the
coefficients to the model's square micrometres with the decimal rule, so a
coefficient spelled with 17 digits in µm² can differ from the micrometre double in its
last bit (measured: 1.5e-16 relative in n).

The library's models are the internal kernels `Constant`, `Sellmeier`, `Tabulated`
(linear interpolation), `Composite` (n from one model, k from another), `Drude`,
`DrudeLorentz` (Rakić form, energies in eV), `RIIFormula` (the nine dispersion
formulas of refractiveindex.info exactly as stored there) and `CiddorAir`, in
`physmat.kernels`. They take micrometres in `index`, `n`, `k`, `eps` and
`group_index`; a material's `optical` is one of them, and so is a
`physmat.rii` record's `dispersion`.

## Data license

The refractiveindex.info database is dedicated to the public domain
(CC0 1.0); its maintainer asks for citation:
M. N. Polyanskiy, "Refractiveindex.info database of optical constants",
*Sci. Data* **11**, 94 (2024). Every built-in record also names the original
measurement. `tools/build_physmat_tables.py` regenerates the embedded tables from a
local copy of the database. The Ciddor air model and the Hust & Lankford
conductivity model hold no database data: they evaluate the published
equations and their constants.

The temperature tables quote numerical values (facts) from Ho, Powell and Liley,
*J. Phys. Chem. Ref. Data* **1**, 279 (1972), © 1972 the U.S. Secretary of Commerce on
behalf of the United States, with the page of each table; only the solid-phase points of the
entered range are copied, and no figure or text. The electrical conductivity tables
quote the printed resistivity of R. A. Matula, *J. Phys. Chem. Ref. Data* **8**, 1147 (1979) (copper,
p. 1161) and P. D. Desai, H. M. James and C. Y. Ho, *J. Phys. Chem. Ref. Data* **13**, 1131 (1984)
(aluminum, p. 1133), © the U.S. Secretary of Commerce on behalf of the United States, copyright
assigned to the American Institute of Physics and the American Chemical Society; only the points of the
entered range are copied. The comparison model is Hust and Lankford's NBSIR 84-3007, a work of the U.S.
Government.

The specific-heat tables quote the printed values of G. K. White and S. J. Collocott, *J. Phys. Chem. Ref.
Data* **13**, 1251 (1984) (copper, Table 2; tungsten, Table 4) and P. D. Desai, *J. Phys. Chem. Ref. Data*
**15**, 967 (1986) (silicon, Table 5), with page and table, and the tungsten conductivity table quotes Ho, Powell
and Liley's p. 408; only the points of the entered range are copied, and no figure or text. NIST-JANAF
(NIST Standard Reference Data, copyright secured under 15 U.S.C. 290e) is cited only as comparison values at
the temperatures both sources print and as single values in the constant records; no JANAF table is reproduced.
The five records added later quote single values with citation from NIST and NBS works (17 U.S.C. 105), JPCRD
articles, WebElements and manufacturers' data sheets; each value's `redistribution` field in
`thermomechanical.json` records the notice read.

The electrical records quote single values (facts) with citation, page and table. The sources are the
JPCRD evaluations of Matula (1979) and Desai and co-workers (1984), NBS Report 9869 (a U.S. Government work),
NASA-CR-123775 (public use permitted, as the NASA Technical Reports Server marks it), and WebElements, Copper
Development Association, Wieland, Swiss Steel and Aerospace Specification Metals pages and sheets. Tungsten's conductivity table quotes the corrected-resistivity
points of Desai, Chu, James and Ho, *J. Phys. Chem. Ref. Data* **13**, 1069 (1984), Table 5, p. 1094, ©
the U.S. Secretary of Commerce on behalf of the United States, copyright assigned to the American Institute
of Physics and the American Chemical Society. Only the solid points of the entered range are copied, and no
figure or text. Each value's `redistribution` and `terms_read` fields in `electrical.json` record the
notice read. Sources whose terms of use restrict copying their content are not used, and no number from
them is copied.

The nonlinear records quote numbers only (facts), each with its citation and table: three typical
polarizations per grade from SIJ Acroni's technical data sheets (2023; "intended for informative
purpose only ... not guaranteed", no reproduction restriction printed) and from Cogent Power's
catalogue of Surahammars Bruks AB grades (no reproduction notice in the copy read); six Ogden constants
from Twizell and Ogden, *J. Austral. Math. Soc. Ser. B* **24**, 424 (1983), © Australian Mathematical
Society, and six from the accepted manuscript of Connolly, Mackenzie and Comlekci (ECCMR 2017). Each
property's `redistribution` field in `nonlinear_materials.json` records the notice read.

## Self-checks

```bash
# From the repository root
python -m pip install pytest -e "packages/physmat[rii]"
python -m pytest -q tests/physmat
```

Checked against published values (fused-silica n_d = 1.4585, Si n(1.55 µm) =
3.4777, sapphire/MgF2/CaF2 n_d, gold ε(800 nm) ≈ −24 + 1.5i), physical
constraints (Im ε ≥ 0, Drude zero crossing at ω_p, ε → ε∞), hand-evaluated
formulas 2–9, a synthetic Drude–Lorentz fit recovered to 1e-3, a gold fit
within 5 % over 400–1000 nm, and — when a local copy of the database is
present — every one of its 3500+ records parsing and agreeing with the
built-ins. The Ciddor air model reproduces the 14 values of the NIST
Engineering Metrology Toolbox table (Stone & Zimmerman; 300–1700 nm, −40 to
50 °C, 60–120 kPa, 0–100 % RH) within 1.5e-9 (measured at most 0.75e-9, the
table's rounding), agrees with an independent Birch & Downs 1994 modified
Edlén implementation within 1.5e-8 at ambient conditions (measured at most
5.7e-9), reproduces Ciddor's published Z_a = 0.9995922115 and
ρ_ws = 0.00985938 kg/m³, and has the right limits (n → 1 as p → 0, monotonic
in pressure, falling with temperature, normal dispersion). The thermal
conductivity gates are listed in [the section above](#thermal-conductivity-of-metals-versus-temperature-hust--lankford-1984).

## License

Apache License 2.0 - see [LICENSE](../../../packages/physmat/LICENSE) and [NOTICE](../../../packages/physmat/NOTICE).

Copyright 2026 Yongha Kim (FieldAlgo)

The embedded optical data is not covered by that grant. It comes from the
refractiveindex.info database and is CC0 1.0 (public domain) - see
[Data license](#data-license) above and [NOTICE](../../../packages/physmat/NOTICE). The Apache-2.0 grant
covers the code.
