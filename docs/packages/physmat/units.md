# physmat.units — quantity registry and exact unit converter

**English** | [한국어](../../locales/ko/pages/packages/physmat/units.md)

[Documentation home](../../README.md)

Status: **first step of the OpenPhysics units and naming convention, with the
registry entries and converter functions the document reader needs.**
`physmat.units` holds the quantity registry and the one converter from
human-written units to SI. **`simcase` calls it**: its format 0.3 reader
([document format 0.3](../simcase/document_format.md)), through which every
`simcase` document kind and Studio read their documents. The other physmat functions
take SI values under its names ([physmat overview](overview.md#si-arguments): the
vacuum wavelength in m, temperatures in K, the Ciddor air conditions in K, Pa and
mole fractions). `galerkin` and `sipi` do not call it yet and keep their current key
names and units until later steps of the convention change them. The module uses
only the Python standard library.

```python
from physmat.units import q, q_array, convert, convert_array, convert_complex

q("200 GPa", "youngs_modulus")                   # 200000000000.0  (Pa)
q("200000 MPa", "youngs_modulus")                # the same double
q("25 degC", "ambient_temperature")              # 298.15  (K)
q("5 kW/(m^2 K)", "thermal_contact_conductance")  # 5000.0 (W/(m² K))
q("12 ppm/K", "linear_expansion_coefficient")    # 1.2e-05  (1/K)
q("220 ㎚", "length")                             # 2.2e-07  (m)
q(0.3, "poisson_ratio")                          # a bare number: dimensionless quantities only
q_array({"unit": "nm", "values": [1500, 1550]}, "vacuum_wavelength")   # [1.5e-06, 1.55e-06]
q("1550 THz", "vacuum_wavelength")               # UnitError E-UNIT-DIMENSION: Did you mean frequency?

q("10 mPa", "gauge_pressure")                    # UnitError E-UNIT-NOT-ACCEPTED: millipascal
convert("10 mPa", "gauge_pressure").error        # the same diagnostic, returned instead of raised
convert("30 deg", "minimum_angle").number_text   # "30": the number as written, beside the SI value

convert_array({"unit": "nm", "values": [1500, -1]}, "vacuum_wavelength")    # every entry's diagnostics
convert_complex({"re": 4.0, "im": 0.04}, "relative_permittivity").value     # (4+0.04j), exp(-i omega t)
convert_complex({"n": 3.48, "k": -0.002}, "refractive_index").error         # E-GAIN: k >= 0 is loss
```

## The rules for values

- **A dimensional number carries its unit**, as on a datasheet: `"10 MPa"`,
  `"1550 nm"`, `"25 degC"`, `"12 ppm/K"`. A bare number is accepted only for a
  dimensionless quantity or a count; `200000` for `youngs_modulus` is
  `E-UNIT-MISSING`. There is no zero exception: write `"0 V"`. Angles always say
  `deg` or `rad`.
- **Each quantity has a closed unit menu.** Look-alikes are left off: there is no
  `mPa` for a modulus or a load and no `mS/m` for a conductor. No menu holds two
  spellings that are equal when case is ignored, so a case slip such as `mPa` for
  `MPa` is always refused by name, never read.
- **`degC` is a point on the Celsius scale.** It is accepted only as the whole unit
  of an absolute temperature. A temperature difference, a tolerance and every
  compound unit use `K` or `mK`: `"1 mK"`, `"W/(m K)"`, `"ppm/K"`.
- **Every value is converted once, exactly, to the quantity's canonical unit**:
  coherent SI, except `propagation_loss` (dB/m) and `bend_loss` (dB/(90 deg)).
- **A `fix` never changes a value; a `suggestion` may.** A fix keeps every SI value
  and tools may apply it without asking. A suggestion changes the meaning, shows the
  SI value before and after, and is applied only when a person confirms it.

## Quantity strings

```
quantity = number 1*SP unit            ; "25 degC", "1.2e-3 1/K"
         / number ("%" / "°C" / "°")   ; "40%", "25°C", "8°" are read as "40 %", "25 degC", "8 deg"
number   = ["+" / "-"] 1*DIGIT ["." 1*DIGIT] [("e" / "E") ["+" / "-"] 1*DIGIT]
unit     = one entry of the spelling table
```

- A leading digit is required (`0.5`, not `.5`); there is no decimal comma and no
  thousands separator.
- One space between the number and the unit is required: `"2eV"` and `"25K"` are
  refused with the fix `"2 eV"`, `"25 K"`. Only the three attached forms above are
  accepted, because they cannot be misread; `"25℃"` is refused with the fix
  `"25 degC"`, while `"25 ℃"` is accepted.
- Value forms here: a quantity string; a bare number (JSON number, `int`, `float`,
  `Decimal`, `Fraction`, or a numpy scalar); a tagged array
  `{"unit": "nm", "values": [...]}` (nested lists keep their shape; any sequence, or
  an array with `tolist()` such as a numpy array); a dimensionless array
  `{"values": [...]}`; a short vector of at most 3 quantity strings
  (`["0 MPa", "-5 MPa"]`). `"unit": "1"` is never written: a dimensionless value is
  a bare number.
- A string that holds only a number (`"0.3"`, `"2"`) is not a bare number. For a
  dimensionless quantity or a count it is `E-UNIT-UNKNOWN` with the JSON number as
  its fix (`0.3`, `2`); for a dimensional quantity it is `E-UNIT-MISSING`.
- A Python float is read through its shortest `repr`, so `0.1` means the decimal 0.1,
  as the JSON text `0.1` does. A numpy `float32` is read as its exact double
  (`0.30000001192092896`). numpy is never imported.
- A count (`mode_count`, `pml_order`, ...) is an integer literal: `2`, never `2.0`.
  `2.0`, `Decimal("2E+1")` or `Fraction(2)` is `E-DOMAIN` with the integer as its fix.
- `Conversion.number_text` is the number as written and `Conversion.unit_text` the
  unit as written after the character map (`"28.5 °"`: `"28.5"` and `"deg"`;
  `"148 W/m/K"`: `"W/m/K"`, while `text` is `"148 W/(m K)"`). A caller that needs
  the authored number, such as a mesher that takes degrees, reads it from there:
  `math.degrees(q("30 deg", "minimum_angle"))` is not exactly 30.
- `is_quantity_text(s)` is True for a number, one space and a unit that either
  table lists (`"0.5 um"`, `"10 mPa"`, `"40%"`), and False for an expression
  (`"w/2"`, `"220 nm + gap"`) or a bare number. A document reader uses it to tell
  a tagged value from an expression.

## Arrays and complex values

`convert_array(values, quantity, path=...)` takes the array forms above and returns
an `ArrayConversion`: the SI values in the shape written (`None` where an entry
failed), one `Conversion` per entry and every diagnostic, the array's own first
(an unknown key, a missing `values`, a refused unit), then each entry's in order.
It never raises for a bad value: a string or a bool in a tagged array, a list of
more than 3 strings or an object that is no array is `E-VALUE-FORM` at its path.
`q_array` is `convert_array` that raises: `TypeError` for a value of the wrong
form, `UnitError` for the first error, and a `UnitWarning` for each warning.

`convert_complex(value, quantity, path=..., allow_gain=False)` reads a complex
quantity under the one time convention exp(−iωt):

| Form | Quantities | Example |
|---|---|---|
| a real value, as `convert` takes it | any | `1.45`, `4`, `"50 Ohm"` |
| `{"re": .., "im": ..}` of bare numbers | a dimensionless complex quantity other than `refractive_index` (`relative_permittivity`, `relative_permeability`) | `{"re": 4.0, "im": 0.04}` |
| `{"n": .., "k": ..}` of bare numbers | `refractive_index` only | `{"n": 3.48, "k": 0.01}` |

The real part (`re`, `n`) is checked against the quantity's domain and band
(`"n": 0` is `E-DOMAIN`); the imaginary part is a bare number, checked for range
only. For a passive material quantity (`refractive_index`,
`relative_permittivity`, `relative_permeability`) a negative imaginary part or
`k` is `E-GAIN` at that part's path, with the hint "if your source uses
exp(+jωt), negate the imaginary part" and the negated number as a suggestion,
never a fix; `allow_gain=True` accepts it. A `[re, im]` pair, `{"re", "im"}` for
`refractive_index`, `{"n", "k"}` elsewhere and an object for a real or
dimensional quantity are `E-VALUE-FORM`; a missing or unknown key is
`E-KEY-MISSING` or `E-KEY-UNKNOWN`. The result, a `ComplexConversion`, holds the
complex SI value, the exact real and imaginary parts, the form read (`"real"`,
`"re_im"` or `"n_k"`) and the diagnostics.

## Exact conversion

The number is read from its decimal text with `fractions.Fraction`, multiplied by
the exact rational factor of its unit (plus the offset 273.15 for `degC`), divided
by the factor of the canonical unit and rounded **once** to a double.

- `"200 GPa"`, `"200000 MPa"` and `"2e11 Pa"` give the bit-identical double.
  `"25 degC"` gives the double nearest 298.15.
- Factors are exact, but for the roots in three stress intensity units (below): `in` = 0.0254 m, `mil` = 25.4 µm,
  `psi` = 44482216152605/6451600000 Pa, `atm` = 101325 Pa,
  `eV` = 1.602176634e-19 J. `deg` is π/180 with π rounded once to 40 digits,
  so `"180 deg"` gives `math.pi`. `dB/(180 deg)` is exactly half of `dB/(90 deg)`.
- **Range.** A converted value that is not finite, or whose magnitude is not 0 and
  below 1e-300 (subnormal or 0.0 as a double), is `E-DOMAIN`: `"1e400 Pa"`,
  `"1e-330 m"`. A number with a decimal exponent beyond ±1000 (read from the text,
  so `"1e999999999999999999999 Pa"` too), and an integer or a fraction of more than
  1100 bits, is refused before any arithmetic.
- Messages and `format()` build their numbers from the digits, so the caller's
  `decimal` context (precision, traps) has no effect.

## How a unit string is resolved

There is no unit grammar at run time. The converter takes four steps.

1. **Character map.** A fixed alias map is applied to the whole text; no Unicode
   normalisation (NFC, NFKC) is applied, because NFKC would turn `m²` into `m2`.

   | Written | Read as |
   |---|---|
   | `µ` (U+00B5), `μ` (U+03BC) | `u` |
   | `Ω` (U+03A9), `Ω` (U+2126) | `Ohm` |
   | `Å` (U+00C5), `Å` (U+212B) | `Angstrom` |
   | `K` (Kelvin sign U+212A) | `K` |
   | `°C`, `℃` (U+2103) | `degC` |
   | a lone `°` | `deg` |
   | `㎚ ㎛ ㎜ ㎝ ㎞ ㎟ ㎠ ㎡` (U+339A–U+33A1, from Korean input methods and PDF copies) | `nm um mm cm km mm^2 cm^2 m^2` |
   | superscript `⁰`–`⁹` and `⁻` | `^` and ASCII: `m⁻³` → `m^-3` |
   | `−` (U+2212) | `-`, in numbers and exponents |
   | `·`, `⋅` | a space |
   | no-break and thin spaces (U+00A0, U+2007, U+2009, U+200A, U+202F) | a space; runs of spaces collapse |

   So `"220 ㎚"`, `"25 ℃"`, `"3 µΩ·cm"` and `"148 W/(m·K)"` are accepted as written.
2. **Spelling lookup.** The whole unit text is looked up in the frozen spelling
   table, which maps every accepted spelling to one canonical unit: `W/(m K)`,
   `W/(m*K)`, `W/m/K`, `W m^-1 K^-1` and `W/(K m)` are all `W/(m K)`. A spelling that
   is not accepted is looked up in the known-refused list. A spelling in neither is
   `E-UNIT-UNKNOWN`; its "did you mean" candidates are the menu spellings equal to it
   when case is ignored (`Mpa` → `MPa`), given as suggestions. When a spelling off
   the menu is equal to it under case folding as well, the message names every
   reading with its value: `"1 ms/m"` matches `MS/m` (1e6 S/m, on the menu) and
   `mS/m` (0.001 S/m, not on the `electrical_conductivity` menu).
3. **Dimension, kind and menu.** The unit must have the quantity's dimension
   (`E-UNIT-DIMENSION`), pass the `degC` rule (`E-DEGC-NOT-ABSOLUTE`) and be on the
   quantity's menu (`E-UNIT-NOT-ACCEPTED`, listing the menu). A dimension error
   names the quantities whose menu holds the unit, and asks "Did you mean" for the
   primary quantity of that dimension (`electrical_conductivity` for `MS/m`,
   `length` for `mm`); the spectral keys name each other first (`"1550 THz"` for
   `vacuum_wavelength`: "Did you mean frequency?"). Model parameters
   (`lower_corner_frequency`, `plasma_energy`, ...) and `air_wavelength` are never
   named. A refused spelling only names the quantities of its dimension (`"MW"` is
   megawatt, "which has the dimension of heat_rate"); angles count, so `dB` is never
   called a unit of `bend_loss`.
4. **Conversion** as above, then the hard domain (`E-DOMAIN`) and the plausibility
   band (`W-MAGNITUDE`).

**Spelling table.** A build-time generator writes it from a small grammar: factors
separated by one space or `*`; a denominator as `/x`, `/(x y)` or `/x/y`; negative
powers on one line; every factor ordering. It never writes a run-together form
(`W/mK`, `Nm`) and never an unparenthesised `a/b c` form (`W/m K`). The canonical
form, which tools write, is ASCII with factors separated by one space, at most one
`/`, a parenthesised denominator of more than one factor and `^n` exponents:
`W/(m K)`, `J/(kg K)`, `kg/m^3`, `S/m`, `1/K`, `Ohm m`, `dB/m`. Two output-only
units have a half-integer power, written in parentheses: `1/m^(1/2)` and
`1/m^(3/2)` (also read as `m^(-1/2)`, `m^(-3/2)`); they are on no input menu.
The four input names of stress intensity (`stress_intensity_factor`,
`reference_stress_intensity_range`, `threshold_stress_intensity_range`,
`fracture_toughness`) take half powers too: `MPa m^(1/2)`, `N/mm^(3/2)`,
`psi in^(1/2)` and `ksi in^(1/2)`. The roots in the last three are irrational and are
kept to 40 digits, as π is; no other quantity may have such a unit. A half power is
read in this form only: `MPa sqrt(m)`, `MPa m^0.5` and `MPa√m` are refused with a fix
that writes `^(1/2)`.

**Known-refused list.** The same generator writes the spellings that are recognised
but refused, each with its code and reading:

| Spelling | Code | Example message content |
|---|---|---|
| SI-prefixed symbols that are not on the closed symbol list (`mPa`, `Mm`, `MW`, `MV`, `MOhm`, `dam`, `Tm`, ...) | `E-UNIT-NOT-ACCEPTED` | "`mPa` is millipascal"; suggestions `"10 MPa"` and the same value in a menu unit |
| `degC` inside a compound (`W/(m degC)`, `ppm/degC`, `1/degC`, `degC/m`) | `E-DEGC-NOT-ABSOLUTE` | fix: the same number with `K` (`"12 ppm/K"`) |
| `degC` inside a run-together or `a/b c` form (`J/kg°C`, `W/m°C`, `W/m degC`) | `E-UNIT-AMBIGUOUS` | the readings with `K` (`J/(kg K)`), and "write K"; never a fix |
| case look-alikes of menu compounds (`MW/(m K)` for `mW/(m K)`, `MOhm/mm`, `W/Mm^2`) | `E-UNIT-NOT-ACCEPTED` | "`MW/(m K)` is megawatt per metre kelvin" |
| a compound of an input menu with one factor in another common prefix (`p n u m k M G`, and `c` on the metre; kelvin factors excepted): `MW/m^3`, `mW/(m^2 K)`, `V/cm`, `mS/cm`, `1/mm`, `km^2` | `E-UNIT-NOT-ACCEPTED` | "`MW/m^3` is megawatt per cubic metre. As written it is 5e6 W/m^3"; the same value in a menu unit as a suggestion |
| foreign units (`degF`, `Mpsi`, `R`, `Np`, `Np/m`, `Btu`, `kgf/mm^2`, `oz`, `ft`, `lb`, `lbf`, `Torr`, `mmHg`, `cal`, `micron`, `W/kg`; `d`, `mm/d`, `cm/d`, `m/d`: write `day`, ...) | `E-UNIT-NOT-ACCEPTED` | the exact conversion, as a suggestion where one exists |
| powers without `^` (`m2`, `m3`, `um2`, `W/m2`) | `E-UNIT-NOT-ACCEPTED` | fix: `m^2` |
| the unit `1` | `E-UNIT-NOT-ACCEPTED` | a dimensionless value is a bare number |
| run-together and `a/b c` forms (`W/mK`, `J/kgK`, `Ohmm`, `Nm`, `kWh`, `W/m K`, `W/m^2 K`) | `E-UNIT-AMBIGUOUS` | every reading (`W/mK`: W/(m K), or watt per millikelvin); never a fix |

`bara` and `psia` are accepted for `absolute_pressure`; in a `gauge_pressure` they
are `E-ABSOLUTE-AS-LOAD`. `barg` and `psig` are not on the `absolute_pressure`
menu, and no gauge- or absolute-marked value is re-expressed in another unit,
because absolute = gauge + ambient. A unit text in neither list that contains
`degC` (`kW/(m degC)`) stays `E-UNIT-UNKNOWN`, and the message says that `degC` is
never used inside a compound unit.

**Closed symbol list.** Prefixed symbols are listed one by one; none is generated.

| Family | Symbols |
|---|---|
| length | `pm nm Angstrom um mm cm m km in mil` |
| mass | `mg g kg` |
| time | `fs ps ns us ms s min h day` (`day` = 86400 s) |
| temperature | `mK K degC` (offset 273.15, absolute only) |
| current | `uA mA A kA` |
| angle | `urad mrad rad deg` |
| frequency | `Hz kHz MHz GHz THz` |
| force | `mN N kN` |
| pressure, stress | `Pa kPa hPa MPa GPa bar mbar atm psi ksi`; gauge-marked `barg psig`, absolute-marked `bara psia` |
| energy | `meV eV mJ J kJ MJ` |
| power | `pW nW uW mW W kW` |
| potential | `uV mV V kV` |
| resistance | `nOhm uOhm mOhm Ohm kOhm` |
| conductance | `uS mS S kS MS` |
| capacitance, inductance, charge | `fF pF nF uF F`; `pH nH uH mH H`; `pC nC uC mC C` |
| amount, magnetic (reserved) | `mol`; `mT T Wb` |
| ratio, logarithmic | `1 % ppm dB` (`dB` is always 10·log₁₀ of a power ratio) |

`MS` (megasiemens) is only on the `electrical_conductivity` menu (`MS/m`) and `mS`
only on conductance menus, so the two never meet.

## Diagnostics

A diagnostic is `{code, severity, path, message, fix, suggestions, acknowledged}`
and prints as `<severity> <CODE> at <path>`, then what is wrong, what it means and
the literal fix or suggestions:

```
error E-UNIT-NOT-ACCEPTED at physics.solid.conditions.bore.gauge_pressure
  "10 mPa": "mPa" is millipascal. As written it is 0.01 Pa. It is not accepted for gauge_pressure. Accepted: Pa kPa MPa GPa bar mbar psi ksi barg psig.
  Suggestion (not applied automatically): "10 MPa" (1e7 Pa; as written 0.01 Pa)
  Suggestion (not applied automatically): "0.01 Pa" (0.01 Pa)
```

Each value gets at most one error, from the first rule that applies:

1. (document reader, later) a key refused in its context;
2. an unknown key (here: an unknown quantity name, `E-KEY-UNKNOWN`, with "did you
   mean" from the registry's symbols and refused aliases: `E` → `youngs_modulus`);
3. a bare number in a dimensional slot: `E-UNIT-MISSING`;
4. character map, then lookup; in neither list: `E-UNIT-UNKNOWN`;
5. an ambiguous spelling: `E-UNIT-AMBIGUOUS`;
6. a unit of another dimension: `E-UNIT-DIMENSION` (`"58 MS/m"` for
   `thermal_conductivity`: "a unit of electrical_conductivity");
7. `degC` as a difference or inside a compound: `E-DEGC-NOT-ABSOLUTE` (a fix for a
   compound, a suggestion only for a difference);
8. any other known-refused spelling: its code (`E-UNIT-NOT-ACCEPTED` naming the
   reading; `E-ABSOLUTE-AS-LOAD` for `bara`/`psia` in a gauge slot);
9. an accepted spelling of the right dimension off the menu: `E-UNIT-NOT-ACCEPTED`,
   listing the menu (`"6451.6 1/cm"` for `vacuum_angular_wavenumber`: "1/cm is a unit
   of vacuum_wavenumber");
10. exact conversion and the range check: `E-DOMAIN`;
11. the hard domain: `E-DOMAIN`;
12. the plausibility band: `W-MAGNITUDE`, with likely prefix slips as suggestions
    (`"210000 Pa"` for steel; `"1.2e-5 ppm/K"`, a 1/K number written with `ppm/K`).

`gauge_pressure` between 90 and 110 kPa also warns `W-GAUGE-ATMOSPHERIC`. `q()`
raises `UnitError` for an error and issues each warning as a `UnitWarning`;
`convert()` returns them. The registry lists every diagnostic code of the
convention with a one-line English and Korean title (`DIAGNOSTIC_CODES`): the 58
of the design, 8 for the document reader (`E-FORMAT`, `E-JSON`,
`E-VALUE-FORM`, `E-MATERIAL-UNKNOWN`, `E-CONTRACT`, `W-SHAPE-DROPPED`,
`W-PIECE-DROPPED`, `I-MESH-CONTROL-RAISED`), `E-LOOP-DIVERGED` of multiphysics
loops, `E-3D-COMBINATION`, `I-MESH-ESTIMATE`, `I-SURFACE-SAMPLED`, `E-MESH-COUNT`,
`I-THIN-LAYER`, `I-MESH-GRADING-CAPPED` and `I-MESH-CONDUCTOR-EDGES` of the 3D routes, `I-STEP-SIZES` of `thermal.transient3d`, `I-NO-CURRENT` of
`joule.steady3d`, `joule.transient3d` and `electric.steady3d`, `I-ACCEPT-UNUSED` of an `accept` that does not reach the warning it names, `W-NEGATIVE-CONCENTRATION`, `W-STEP-HALVES-DISAGREE`, `W-STEP-ERROR-ESTIMATE`, `W-LAYER-UNRESOLVED`, `W-STOICHIOMETRY-SIGN`, `W-REACTION-NO-SPECIES`, `W-REACTION-CONCENTRATION-INDEPENDENT`, `W-ELECTRONS-MISMATCH` and `I-FIRST-STEP-RESTARTED` of the electrochemistry documents, `W-EXPOSURE-MESH` of the moisture documents, `W-CELL-MESH` of the homogenization documents, `I-NODE-ON-MEMBER`, `W-NODE-ON-MEMBER` and `W-FRAME-SUBDIVISION` of the frame
documents, `E-PATH-STOPPED`, `W-PLASTIC-BIFURCATION` and `W-MEAN-DILATATION-SOFT` of `mechanics.finite_strain_plasticity3d`, `W-P1-LOCKING` of that type and of the 3D structure
documents, `W-P2-THIN-PLATE` of `mechanics.thermoelastic3d` and `mechanics.buckling3d`, `W-MESH-ASPECT` and
`W-CELL-MEAN-STRESS` of hexahedral grids, `W-JOINT-OPENS`, `W-JOINT-SLIPS`, `W-BOLT-PUSHES` and `I-JOINT-UNCHECKED` of bolted solids, `W-MODES-INCOMPLETE` of
`mechanics.response_spectrum3d` and `mechanics.random_vibration3d`, `W-CLOSE-MODES` and `W-RIGID-MODES` of the first, `W-FATIGUE-UNBOUNDED` and
`W-FATIGUE-SIGN` of `results.fatigue`, `W-PRESTRESS-SUPPORT-RELEASED` and `W-PRESTRESS-UNSTABLE` of `mechanics.prestressed_modes3d` and
`mechanics.rotating_modes3d` (the first also of `mechanics.shell_buckling3d`), `W-LOAD-ON-SUPPORT` of
`mechanics.shell_buckling3d`, `W-LARGE-STATIC-DEFORMATION` of `mechanics.rotating_modes3d`, `I-DEFAULT-AXES` of the
orthotropic 3D solids, `W-STEP-UNBOUNDED` of the moisture documents, `W-FILTER-RADIUS` and `W-ITERATION-LIMIT` of the topology
documents, `W-ACTUATION-EARLY-INSTABILITY`, `W-ACTUATION-CORNERS`, `W-ACTUATION-MESH-MODES`, `W-ACTUATION-ABOVE-LIMIT` and
`W-ACTUATION-NEAR-LIMIT` of `em.electrostatic_actuation2d`, `W-TRACE-LIMITED` of the tracing documents,
`W-MESHER-MISSING` of `simcase validate`,
`W-FREQUENCY-ROUNDING`, `W-MODEL-ERROR` and `W-NO-EFFECT` of `mechanics.state_space3d` (which also raises `W-P1-LOCKING`),
`W-LAMINAR-LIMIT`, `W-PRESCRIBED-FLOW`, `W-PRESSURE-UNCERTAIN` and `I-CORNER-MAXIMA` of the flow documents, `I-STRESS-UNBOUNDED` of the 3D elastic documents, `W-CRACK-GRID` and `W-CRACK-FACES-OVERLAP` of the edge crack of `mechanics.elasticity2d`,
the latter also of `mechanics.crack3d`,
`W-CRACK-END` and `W-CRACK-TUBES` of `mechanics.crack3d`, `W-CRACK-GROWTH-SCALE` and `W-CRACK-LENGTHS` of its `results.crack_growth`,
`W-SOLID-WAVELENGTH-MESH`, `W-FLUID-WAVELENGTH-MESH`, `W-NARROW-GAP-MESH`, `W-WET-SURFACE-MESH`, `W-RESPONSE-MESH`, `W-SLOW-COUPLING`, `W-POINT-NEAR-SURFACE` and `W-EXTERIOR-ACOUSTICS` of `mechanics.vibroacoustic_exterior3d`, `W-CURRENT-STEP` of `em.transient_eddy2d` and `em.transient_eddy3d`, `W-SKIN-DEPTH` of the eddy-current documents, `W-PHASE-STEP` of `thermal.phase_change2d`, `E-SOLVE`, `W-PHASE-INEXACT`, `W-PHASE-BOUNDS`, `I-PHASE-CONDUCTION-ONLY`, `I-PHASE-HEAT-STEP` and `I-PHASE-NOT-REACHED` of `thermal.phase_change3d`, `I-TIME-STEP-NO-VERDICT` and `I-TIME-STEP-CHECK-OFF` of `thermal.phase_change2d` and `thermal.phase_change3d`, `W-TRANSIENT-OVERSHOOT` and `W-TIME-STEP` of `thermal.transient2d` and `thermal.transient3d` (the second also of `joule.transient3d`, `thermoelectric.transient3d`, `results.fatigue`, the phase-change kinds and `em.transient_eddy3d`, the transient flow documents and `species.transport2d`), `W-SOURCE-RESOLUTION` and `W-CONDUCTIVITY-RESOLUTION` of `thermal.steady2d`, `thermal.steady3d` and the steady Joule documents, `W-CONTACT-WITHOUT-AREA` of the conduction, Joule, thermoelectric, electroquasistatic, liquid-metal duct and electrochemistry documents, `W-THERMAL-RUNAWAY` of the steady Joule documents and of `thermoelectric.steady3d`, `W-SATURATION` of `em.magnetostatics2d`, `em.magnetostatics3d`, `em.transient_eddy3d` and `em.moving_conductor3d`, `W-CONCENTRATION-LAYER`, `W-CONCENTRATION-RANGE` and `W-INFLOW-NO-INLET` of
`species.transport2d`, `W-MODE-WINDOW` of `em.modes2d`, `W-WAVELENGTH-MESH` of `em.modes2d`, `em.driven3d`, `em.cavity3d`, `em.tm0_axisymmetric` and the 3D acoustic documents, `W-EDGE-ORDER` and `W-LAYER-RETURN` of `em.driven3d`, `W-MOVING-AXIAL-FIELD` of `em.moving_conductor3d`, `W-TORQUE-MESH` of `em.rotating_machine2d` and `em.rotating_machine_static2d`, `W-PORT-NEAR` of `em.driven3d` and `em.tm0_axisymmetric`, `W-BOUNDARY-LAYER-MESH`, `W-BOUNDARY-LAYER-RANGE` and `W-TRANSMISSION-END` of
`acoustics.thermoviscous2d`, `W-POROUS-RANGE`, `W-POROUS-MESH`, `W-POROUS-FRAME`, `W-ABSORPTION-PLANE-WAVE` and `W-BAND-RESOLUTION` of `acoustics.pressure3d` and
`acoustics.thermoviscous2d`, `W-PERFORATED-PLATE-RANGE` and `W-PERFORATED-PLATE-LEVEL` of `acoustics.thermoviscous2d` and
`acoustics.pressure3d`, `W-PERFORATED-PLATE-RIM` of `acoustics.pressure3d`,
`W-RESOLUTION`, `W-LENGTH-SCALE`, `W-LOAD-STEP`, `W-CRACK-CLOSING`, `W-BAND-LOCKING` and `I-CRACK-RUN` of `mechanics.phase_field_fracture2d`, the storage and cost codes `I-`, `W-` and `E-PHASE-FIELD-STORAGE` and `I-` and `W-PHASE-FIELD-COST` and the
engine-warning codes `W-STRENGTH`, `W-POISSON` and `W-PHASE-FIELD-ENGINE` of `mechanics.phase_field_fracture3d` (which
also raises `W-RESOLUTION`, `W-LENGTH-SCALE`, `W-LOAD-STEP`, `W-CRACK-CLOSING` and `W-BAND-LOCKING`), `W-PLATE-MESH` of `mechanics.plate2d` and of a `mechanics.shell3d` on a plane, `W-ACTUATION-MESH` of `em.electrostatic_actuation2d`, `W-SHELL-MESH` and `W-SHELL-THICK` of the curved shells' documents, `W-POINT-STRESS` and `W-EDGE-STRESS` of the static plates and shells, `W-LAYER-SHEAR` and `W-FACE-WRINKLING` of the plate and shell documents with `layers`, `W-MESH-CHANGE` and `W-PEAK-UNBOUNDED` of the documents that take `results.mesh_check`, `W-CHECK-FAILED` of the documents that solve again to judge a result, `W-FSI-SOLID-CELLS` and `W-FSI-FLUID-CELLS` of `fsi.steady2d`, `W-FSI-INTERFACE-POWER` and
`I-FSI-THIN-SOLID` of `fsi.steady2d` and `fsi.transient2d`, `W-FSI-ENERGY`, `W-FSI-TIME-STEP`, `W-FSI-TIME-STEP-UNCHECKED`, `I-FSI-TIME-STEP-NOT-CHECKED` and `I-FSI-TIME-STEP-RINGING` of `fsi.transient2d`, `I-FSI-BALANCED-LOAD` of the first, `I-VERY-HOT` of the heat documents of solids, `W-RICHARDS-PONDING`,
`W-RICHARDS-HEAD-NOT-LEVEL` and `I-RICHARDS-SUBSTEPS` of `flow.richards2d`, the eleven misuse, low-Mach, end-time and weak-shock codes of
`flow.compressible2d` (`E-INFLOW-DIRECTION` to `W-WEAK-SHOCK-LIMITER`), `W-MHD-HARTMANN-LAYER`, `W-MHD-SIDE-LAYER`, `W-MHD-TURBULENT`, `W-MHD-WALL`, `W-MHD-ENGINE`, `I-MHD-FIELD-IDLE` and `I-MHD-FIELD-ALONG-FLOW` of
`flow.mhd_duct2d` and `flow.mhd2d`, `W-MHD-END-FIELD`, `W-MHD-SHORT-DUCT`, `W-MHD-FACTORIZATION` and `W-MHD-MEMORY` of `flow.mhd3d`, `E-MHD-CRITICAL-HEATING`, `W-MHD-NEAR-CRITICAL`, `W-MHD-OWN-HEAT`, `W-MHD-NOT-DEVELOPED`, `W-MHD-AXIAL-CONDUCTION` and `W-MHD-ENTRY-MESH` of `thermal.mhd_duct2d`, `W-AXISYMMETRIC-FLUX` of the axisymmetric magnetic kinds, `W-CHARGE-REVERSAL`, `W-METAL-START`, `W-CHARGE-TIME-STEP`, `W-FIELD-RESOLUTION`, `W-QUASISTATIC`, `W-WAVEFORM-SAMPLING` (also of the transient flow documents) and `W-POTENTIAL-JUMP` of the electroquasistatics kinds (`W-FIELD-RESOLUTION` of `em.electrostatics2d`, `em.magnetostatics2d` and `em.electrostatics3d` too, the last with `W-CHARGE-NOT-JUDGED`), `W-EHL-FILM-GRID` to `W-EHL-FRICTION`, `W-OIL-EXTRAPOLATED` and `I-EHL-SPIKE` of `mechanics.elastohydrodynamic_contact`, `W-HEAT-CAPACITY-RANGE`, `W-TEMPERATURE-EXCURSION`, `W-LOAD-RESOLUTION`, `W-ADVECTED-REGIONS`, `I-INITIAL-JUMP` and `I-INLET-UNSETTLED` of `thermal.transient_conjugate2d`, among others added with their documents. This module raises 16 of them
(`E-VALUE-FORM` and `E-GAIN` from `convert_array` and `convert_complex`), and
messages are English. `I-CIRCLE-SIDES` of the region documents (a circle meshed with the fewest sides) and `I-CHECKED-AT-RUN` of `simcase validate` (a `thermal.phase_change2d` check that needs the mesh
and is made when the document runs) are in the registry too, and so are `W-ENCLOSURE-BALANCE` of `thermal.steady3d`,
`W-SKIN-DEPTH` and `W-CONDUCTOR-LOSS-MESH` of the eddy-current documents, `W-ABSORBING-GUIDE` of `em.driven3d` and `acoustics.pressure3d`,
`W-SMALL-STRAIN` of the linear mechanics types, `W-THERMAL-BUCKLING` of the thermoelastic 3D types and of heated laminates, `W-LOAD-STEPS` of `mechanics.plasticity3d`, `W-UNSTABLE-EQUILIBRIUM` of `mechanics.hyperelasticity3d`, `W-FEW-TIME-STEPS` of `mechanics.transient3d`, `W-RESONANCE-SKIPPED` and `I-RESONANCE-SKIPPED` of `mechanics.harmonic3d`, `W-ROUNDING-UNCERTAIN` of both (what a correction for rounding left), `I-MODES-NOT-MATCHED` of a multiphysics sweep
and `W-CELLS-ACROSS` of the 3D flow documents (a passage that the mesh blocks or hardly resolves).

`mechanics.frame_large_displacement3d` raises `E-PATH-STOPPED` too (a stopped load path, the converged part kept
with the error), and adds `W-LOAD-ABOVE-LIMIT` (a limit point below the full load), `W-PATH-JUMP` (a
load-controlled step that may have jumped to another branch) and `W-YIELD-EXCEEDED` (an elastic fibre stress past
the material's yield stress), `W-COARSE-COMPRESSED-MEMBER` (a compressed beam in fewer elements than the frame
engine needs for a buckling or limit load within 1 %), `W-CRITICAL-POINT-PASSED` (critical-point indicators that
changed under load control), `W-CRITICAL-POINT-UNPLACED` (a critical point the engine could not place, with its
bracket), `W-FRAME-ENGINE` (any other warning of the frame engine, its text word for word) and
`W-BIFURCATION-BELOW-LOAD` (a bifurcation below the full load), `W-PATH-END-UNSTABLE` (an arc-length path that ends
on an unstable state, or one whose stability was not determined) and `W-PATH-BRANCH-UNSURE` (an arc-length step at
the minimum arc length that fails the branch-continuity test), `W-PATH-DOUBLED-BACK` (an arc-length state that came
back to an earlier state of its path after leaving it) and `W-LIMIT-POINT-CONTRADICTED` (an arc-length path whose own
states contradict its placed limit points), and the info `I-LIMIT-POINT-UNPLACED` (two placed limit points of the
same class in a row, with the extremum between them not placed): 150 codes. Its record adds
`negative_eigenvalue_count` (unit `1`, a result; −1 where not determined).

**Fixes** come only from a closed list: `degC` inside a compound written as `K`, a
missing space (`"2eV"` → `"2 eV"`, `"25℃"` → `"25 degC"`), a power without `^`
(`m2` → `m^2`), a string holding only a number for a dimensionless quantity or a
count (`"0.3"` → `0.3`) and a whole count not written as an integer (`2.0` → `2`). Attached
forms, character aliases and non-canonical spellings are accepted as written;
`Conversion.text` holds the normalised text (`"148 W/(m K)"` for `"148 W/m/K"`).
Everything else is a **suggestion**: a case or prefix candidate (`"10 MPa"` for
`"10 mPa"`), the same value in a plainer menu unit (`"2000 kW"` for `"2 MW"`), the
same number in `K` for a `degC` difference, a likely slip outside the band. A
re-expression is written with the shortest number that converts back to exactly
the same double.

## The registry

Two JSON files ship as package data next to the module:

- `physmat/quantities.json`: the reviewed source. Each quantity gives its
  dimension, canonical unit, closed menu (`"1"` means a bare number), kind
  (`ordinary`, `absolute`, `difference`, `fraction`, `count`), rank, hard domain,
  plausibility band, places, allowed name qualifiers, symbols and refused aliases
  for "did you mean", the dimension-error hint flags (`hint`: true for the primary
  quantity of a dimension, false for one never named; `family`: `spectral`) and an
  English and Korean description. Where they apply it also gives `sign`, the sign
  sentence of each name (`inward_heat_flux`: "positive enters the body"),
  `name_complex` for qualified names such as the real-valued `maximum_stress` of a complex stress phasor,
  `statistic_definitions` (`maximum_stress`), `name_rank`, the rank of a name that
  differs from its base (`inward_heat_flux` is a scalar normal component), and
  `scope`, the model a model parameter belongs to. It also holds the closed symbol
  list with exact factors (and the `gauge`/`absolute` marks of
  `barg psig bara psia`), the prefixes, the foreign units, the character map, the
  diagnostic codes, the output-only qualifier words and the display groups.
- `physmat/unit_tables.json`: generated from it. Canonical units with dimension,
  exact factor, angle exponent and name; every accepted spelling; the known-refused
  list; every legal quantity name; the places and rank of each name that differs
  from its base; the members of each display group.

```bash
python -m physmat.units --check                    # exit 1 if unit_tables.json is stale
python -m physmat.units --write                    # regenerate it (deterministic, sorted)
python -m physmat.units youngs_modulus             # describe a quantity
python -m physmat._unit_tables --write             # regenerate without reading unit_tables.json
```

The generator ships inside the package, so that the R3 check runs against an
installed wheel too. If `unit_tables.json` does not parse (for example after a
merge conflict), `physmat.units` cannot be imported; `python -m
physmat._unit_tables --write` reads only `quantities.json` and repairs it.

**Names.** A quantity name is a full ISO-style name in `lower_snake_case`, never a
symbol or a unit: `thermal_conductivity`, `electrical_conductivity`,
`youngs_modulus`, `linear_expansion_coefficient`, `thermo_optic_coefficient`. A
generated name adds at most one direction, role or statistic word in front and one
component word behind, where the registry allows it: `ambient_temperature`,
`stress_free_temperature`, `maximum_temperature`, `inward_heat_flux`,
`outward_heat_rate_per_depth`, `stress_xy`, `displacement_x`, `minimum_overlap`,
`prescribed_temperature`, `outward_reaction_heat_rate_per_depth`.
`_per_depth` quantities are entries of their own. A name with an output-only
role word (`evaluation`, `unnormalized`, `mass_normalized`) is an output: its
places are `api` and `result` only, so `evaluation_temperature` is never read from
a document. A role word that changes the unit makes a base of its own
(`unnormalized_electric_field` has no unit, `mass_normalized_electric_field` is in
1/m^(3/2)), as `reference_conductivity` does. The registry has 288 entries and 421
names (`physmat.units.names()`). For the heat, electric and mechanics APIs of
`galerkin` and `galerkin-refsol`, the galerkin step added `reference_electric_potential`
and `initial_time` (role words), `design_velocity` (m per unit of a shape motion's
design parameter), `angular_frequency` (rad/s), `decay_rate` (1/s), `curvature`
(1/m), `thickness`, `displacement_gradient` and the output `strain_energy_density`
(J/m^3). For the electromagnetic APIs it added the cavity inputs `box_size`,
`lower_corner_position` and `upper_corner_position` (m, vectors) and
`frequency_limit` (Hz, the ceiling of a resonance enumeration: `maximum_` is only a
result statistic), and the electrostatics outputs `electric_flux_density` (C/m^2)
and `applied_charge_per_depth`, `reaction_charge_per_depth`,
`residual_charge_per_depth` and `free_charge_per_depth` (C/m); `effective_index`,
`unnormalized_electric_field` (with `unnormalized_electric_field_z`) and
`unnormalized_electric_field_line_integral` gained an `api` place for the public mode
functions. It also added `radius` (m) for the core radius of the step-index fiber
reference and the radius of the scattering cylinder in `galerkin-refsol`, and gave
`resonant_frequency` and `wavenumber_squared` an `api` place for the closed forms of
the material cavity reference in `galerkin-refsol`. Axisymmetric electrostatics added
the totals over the revolution `applied_charge`, `reaction_charge`,
`residual_charge` and `free_charge` (C, output only), the counterparts of the
`_per_depth` charges.
The rotating-machine document kinds added the results `torque` (N m, menu
`N mm N m`; the torque on the rotor about its axis, counterclockwise positive) and
`induced_voltage` (V, menu `mV V`; d lambda/dt of a winding's flux linkage), and gave
`angular_velocity` (menu `deg/s rpm rad/s`), `rotor_angle`, `arc_angle` and `radius`
document places for `geometry.machine` and the rotor speed. `rpm` is a unit of rotation only:
`3000 rpm` is 314.159 rad/s, a frequency refuses it, and an angular velocity refuses `Hz`.
The electrochemistry document kinds gave document places to the engine's inputs (the
concentrations, `diffusion_coefficient`, `species_flux`, `exchange_current_density`, the
transfer coefficients, `charge_number`, `equilibrium_potential`, `electrode_potential`,
`porosity`, `effective_transport_factor`, `specific_interfacial_area` and
`electrical_conductivity`), a second unit to `concentration` (`mmol/cm^3`, which is mol/L;
the symbol `mmol` was added, and there is no litre), `diffusion_coefficient` (`cm^2/s`),
`species_flux` (`mol/(cm^2 s)`), `electrode_potential` (`mV`) and
`specific_interfacial_area` (`1/cm`), and the `minimum_` and `maximum_` statistics to
`concentration`. They added `stoichiometric_number`, `reaction_order` and `electron_number`
(document), and the results `overpotential` (V, menu `mV V`, `maximum_`),
`relative_charge_balance` and `relative_species_balance`, and the diagnostic
`W-NEGATIVE-CONCENTRATION`.
The 2D contact document kind added the results `contact_force_per_depth` (N/m, a
vector; the force a body receives through its contact surfaces), `tangential_traction`
(Pa; the friction traction along the surface tangent), `slip` and `slip_increment` (m;
the tangential motion relative to the other surface, accumulated and within one step).

The saturable iron of `em.transient_eddy3d` added `backward_euler_step_count` (document, a count from 1), the
`maximum_` statistic to `magnetic_flux_density` (the result `maximum_magnetic_flux_density`), the results
`source_work` (J) and `relative_energy_balance`, and the diagnostic `W-CURRENT-STEP`.

The hydrology units of `flow.richards2d` documents: the closed symbol list gained `day` (exactly 86400 s, not
prefixable), on the `time` menu only (`fs ps ns us ms s min h day`: study and table times; `time_step`, `duration`
and `output_times` keep the design menu). `pressure_head` (with `prescribed_`, `initial_` and `maximum_`) and
`head_tolerance` take `cm m`; `volumetric_flux` (with `inward_`) and `saturated_hydraulic_conductivity` take
`mm/day cm/day m/day m/s`, and `rainfall_rate` `mm/h mm/day cm/day m/day m/s`. The SI symbol `d` of the day is
refused by name with "write day" (each unit has one accepted spelling, and `d` is also the deci prefix), as are
`mm/d`, `cm/d` and `m/d`. `d` stays free as the name of a geometry parameter; `day` is now a unit symbol, so it is not; `km/day` and the other re-prefixed compounds are refused by their reading. So
`"-50 cm"` is exactly -1/2 m and `"240 mm/day"` is exactly 1/360000 m/s, the same double as `"10 mm/h"`.

Selected menus:

| Quantity | Canonical | Menu |
|---|---|---|
| `length`, `depth`, `element_size`, ... | m | `pm nm Angstrom um mm cm m km in mil` |
| `temperature` (+ `ambient_`, `reference_`, `initial_`, `stress_free_`, `prescribed_`; output `evaluation_`) | K | `K mK degC` |
| `temperature_difference`, `temperature_tolerance` | K | `K mK` |
| `thermal_conductivity` | W/(m K) | `W/(m K) mW/(m K) W/(cm K)` |
| `electrical_conductivity` | S/m | `S/m kS/m MS/m S/cm` |
| `youngs_modulus` | Pa | `Pa kPa MPa GPa psi ksi` |
| `gauge_pressure` | Pa | `Pa kPa MPa GPa bar mbar psi ksi barg psig` |
| `absolute_pressure` | Pa | `Pa kPa hPa bar mbar atm bara psia` |
| `linear_expansion_coefficient` | 1/K | `1/K ppm/K um/(m K)` |
| `vacuum_wavelength` | m | `nm um m` |
| `vacuum_wavenumber` (1/λ₀) | 1/m | `1/cm 1/m` |
| `vacuum_angular_wavenumber` (2π/λ₀) | rad/m | `rad/m rad/um` |
| `angular_frequency` | rad/s | `rad/s` |
| `decay_rate` | 1/s | `1/s` |
| `acoustic_pressure` (+ `prescribed_`; complex, exp(-i omega t)) | Pa | `Pa kPa` |
| `speed_of_sound` | m/s | `m/s` |
| `outward_normal_velocity` (complex) | m/s | `mm/s m/s` |
| `specific_acoustic_impedance` (complex) | Pa s/m | `Pa s/m` |
| `pml_absorption_rate` (σ_max of s = 1 + iσ/ω) | 1/s | `1/s` |
| `creep_coefficient` (Garofalo A) | 1/s | `1/s` |
| `creep_stress_scale` (Garofalo α) | 1/Pa | `1/Pa 1/MPa` |
| `creep_stress_exponent` (Garofalo n) | 1 | `1` |
| `activation_energy` (Arrhenius Q) | J/mol | `J/mol kJ/mol` |
| `fatigue_strength_coefficient`, `fatigue_strength_exponent` (Basquin σ_f′ > 0 and b < 0 of [fatigue damage](../galerkin/fatigue.md)) | Pa, 1 | `Pa kPa MPa GPa psi ksi`, `1` |
| `fatigue_ductility_coefficient`, `fatigue_ductility_exponent` (Coffin–Manson ε_f′ > 0 and c < 0) | 1 | `1` |
| `ultimate_tensile_strength` (S_u > 0 of the Goodman and Gerber corrections) | Pa | `Pa kPa MPa GPa psi ksi` |
| `particle_charge` (signed), `particle_mass`, `particle_diameter`, `particle_density` (of the traced particles of [particle tracing](../galerkin/particle_tracing.md); the last three > 0) | C, kg, m, kg/m^3 | `C`, `kg`, `pm nm Angstrom um mm cm m km in mil`, `kg/m^3 g/cm^3` |
| `ray_direction` (a vector of any length), `step_length`, `path_length` (+ `maximum_`), `optical_path_length` (of [ray tracing](../galerkin/ray_tracing.md); the last is an output) | 1, m | `1`, `pm nm Angstrom um mm cm m km in mil`, `m` |
| `stress_intensity_factor`, `reference_stress_intensity_range`, `threshold_stress_intensity_range`, `fracture_toughness` (of [crack growth](../galerkin/crack_growth.md); > 0) | N/m^(3/2) | `N/m^(3/2) MPa m^(1/2) N/mm^(3/2) psi in^(1/2) ksi in^(1/2)` |
| `crack_length`, `reference_growth_rate` (growth per cycle; > 0) | m | `pm nm Angstrom um mm cm m km in mil` |
| `front_averaging_length` (of [3D crack fronts](../galerkin/fracture3d.md); ≥ 0) | m | `pm nm Angstrom um mm cm m km in mil` |
| `paris_exponent` (> 0), `walker_exponent` (in (0, 1]), `load_repeats` (at least 0), `load_factor` (a multiplier of the loads), `surface_growth_ratio` (> 0, of a [surface crack](../simcase/crack_life.md#surface-cracks)) | 1 | `1` |
| `turn_count` (turns of a stranded coil; a count > 0) | 1 | a bare whole number |
| `outside_distance_limit` (how far a point may lie outside its body's source mesh in a [field transfer](../galerkin/coupling.md#transfer-between-tetrahedral-meshes); at least 0) | m | `pm nm Angstrom um mm cm m km in mil` |
| `volumetric_latent_heat` (latent heat of melting per unit volume, ρL, for [phase change](../galerkin/phase_change.md); at least 0) | J/m^3 | `J/m^3 MJ/m^3` |
| `solidus_temperature`, `liquidus_temperature` (where a [phase-change](../galerkin/phase_change.md) material is wholly solid or wholly liquid) | K | `K mK degC` |
| `base_acceleration_spectral_density` (one-sided base-acceleration PSD, (m/s²)²/Hz, of [random vibration](../galerkin/random_vibration3d.md); > 0) | m^2/s^3 | `m^2/s^3` |
| `modal_damping_ratio` (fraction of critical damping per structural mode; > 0) | 1 | `1` |
| `propagation_direction` (direction of travel of an incident plane wave; normalized) | 1 | `1` |
| `excitation_direction` (direction of a uniform base excitation; normalized) | 1 | `1` |
| `period`, `frequency` (breakpoints of a [design response spectrum](../galerkin/response_spectrum3d.md); > 0) | s, Hz | `s ms` |
| `spectral_acceleration` (pseudo-acceleration Sa = ω² Sd; > 0), `zero_period_acceleration` (a₀ of the missing-mass correction; ≥ 0) | m/s^2 | `mm/s^2 m/s^2` |
| `rigid_response_coefficient` (share of a mode's peak that moves with the base, in a response spectrum; 0 to 1) | 1 | `1` |
| `spectral_displacement` (Sd; > 0) | m | `um mm m in` |
| `propagation_loss` | dB/m | `dB/m dB/cm dB/mm` |
| `relative_humidity` | 1 | a bare number, `%` |
| `shear_rate` (γ = sqrt(2 ε:ε) of a flow; + `reference_` for the power laws of [non-Newtonian flow](../galerkin/non_newtonian.md)) | 1/s | `1/s` |
| `equivalent_stress` (μγ, the viscous stress magnitude of a generalized Newtonian fluid; output) | Pa | `Pa kPa MPa` |
| `zero_shear_viscosity`, `infinite_shear_viscosity`, `plastic_viscosity` (μ₀, μ∞ ≥ 0 of Carreau, Carreau–Yasuda and Cross; μ_p of Bingham) and the `reference_`, `minimum_`, `maximum_` roles of `dynamic_viscosity` | Pa s | `Pa s` |
| `flow_behavior_index`, `transition_exponent`, `rate_exponent` (n, a, m of the viscosity laws; > 0) | 1 | `1` |
| `time_constant`, `regularization_time` (λ of Carreau and Cross; Papanastasiou m_r; > 0) | s | `us ms s` |
| `activation_temperature` (E/R of an Arrhenius shift; ≥ 0) | K | `K` |

The Garofalo creep constants (`creep_coefficient`, `creep_stress_scale`, `creep_stress_exponent`,
`activation_energy`) are registered material data. No public solver consumes them yet: the creep
engine that uses them is private to `galerkin`.

`physmat.units.menu(name)` gives any menu. Notes on the data:

- Every menu holds its canonical unit (checked). Where the starter tables listed
  only prefixed units, the canonical unit was added: `F/m` for
  `capacitance_per_length`, `H/m` for `inductance_per_length`, `m` for
  `huray_sphere_radius`, `rms_roughness` and `air_wavelength`, `J` for
  `photon_energy` and the Drude–Lorentz energies. The closed symbol list gains `F`
  for the same reason (the starter list has `fF pF nF uF` only). Every other menu
  equals the starter tables (tested entry by entry).
- `overlap` takes the result statistics, so `minimum_overlap`, `maximum_overlap` and
  `mean_overlap` are names; `overlap_threshold` is the input bound.
- Angles are dimensionless, as in SI, but each unit records its angle exponent, so a
  suggestion never turns `1/cm` into `rad/m`. The canonical unit of
  `vacuum_angular_wavenumber` is written `rad/m` (the same number as 1/m), so that
  its menu holds it and stays disjoint from `vacuum_wavenumber`.
- `dB` is kept as a dimension of its own, so a logarithmic value never converts to
  or from a plain ratio (`"2 dB/m"` for `vacuum_wavenumber` is a dimension error).
- Every closed-list symbol is a known unit even if no menu uses it, so `"5 mg"` is
  refused by dimension instead of being unknown.
- Bands apply to |value| or a signed range as each entry states; an exact zero is
  exempt from lower bounds on |value|. Vector norms and tensor eigenvalues are for
  the document reader; here every number is checked on its own, and a complex value
  has its real part checked.
- **Sign sentences** (`Quantity.sign`, English and Korean) are on every name with a
  direction word, on the nodal reactions, loads and balance terms of heat,
  current and force, on `heat_flux`, `gauge_pressure`, `traction`, and on the
  complex quantities: `refractive_index` (k ≥ 0 is loss),
  `relative_permittivity` and `effective_index` (Im ≥ 0 is loss),
  `resonant_frequency` (Im < 0 decays), `propagation_loss` and `bend_loss`. The
  reactions keep the sense "exerted on the body by the constraint", and
  `ambient_convective_heat_rate` (the ambient term of the convective load) "enters
  the body"; every reported boundary sum is `outward_`.
- **Statistic definitions.** `maximum_displacement` is the largest nodal Euclidean
  norm and `maximum_stress` the largest absolute in-plane Cartesian component over
  elements (`Quantity.definition`); both are scalars. `mean_displacement` is the
  length-weighted mean of the displacement over a boundary tag's edges, per component
  (the settlement of a loaded face in the porous-media documents).
- **Porous media.** `pore_pressure` (its `prescribed_` and `initial_` roles),
  `volumetric_flux` (`inward_`) and `fluid_source_density` have the `document` place:
  the [porous-media documents](../simcase/porous2d.md) write them.
- **Thermoelectrics.** `seebeck_coefficient` (V/K, either sign) has the `material` and `document` places: the
  [thermoelectric documents](../simcase/thermoelectric3d.md) write it. physmat ships no values of it. Their contacts write
  `electrical_contact_conductance` and `thermal_contact_conductance`.
- **Sellmeier parameters** `constant` (A, a band of ≥ 1), `strength` (Bᵢ ≥ 0),
  `resonance_wavelength` (`nm um m`) and `resonance_wavelength_squared`
  (Cᵢ, `nm^2 um^2 m^2`) have `scope` `refractive_index` model `sellmeier` and are
  never named in a dimension hint.
- Output entries for the balance defects (`heat_rate_imbalance`,
  `current_imbalance`, `electric_power_imbalance`, `force_imbalance`), nodal
  currents and forces, `stiffness_energy_functional` (½ uᵀKu of the total strain,
  not the stored elastic energy), `minimum_triangle_angle` (rad), the mode-tracking
  settings and evidence, and the unnormalised and mass-normalised mode fields.
  `target_frequency` is > 0, `subdivision_count` is a vector (2 or 3 counts), and
  every input that a result summary echoes is also placed in `result`
  (`heat_transfer_coefficient`, `body_force_density`, `traction`,
  `gauge_pressure`, `target_frequency`, `mode_count`, the `pml_` settings, the
  tracking thresholds, `beam_waist_radius`, `position`).
- **Display groups** (`display_groups()`): `length` holds every length quantity
  name and the bare shape numbers; its unit is one of `LENGTH_UNITS`. A document's
  `display_units` may name a group or a quantity.
- **Library datum.** Each built-in material states the temperature of its optical
  data, `Material.datum_temperature` in K, or `datum_assumed` where its source does
  not ([physmat overview](overview.md#built-in-materials)).

## Geometry picometre grid

`length_to_pm(value, length_unit)` puts a geometry length on the signed int64
picometre grid. A bare shape number is read in `length_unit` (`pm nm Angstrom um mm
cm m in mil`, all whole numbers of pm); a quantity string with its own unit
(`"0.5 nm"`) is read in that unit. The exact value is rounded half to even once;
a shift below 1e-3 pm is `I-PM-ROUNDING` (binary noise such as
`0.30000000000000004`), a larger one `W-PM-ROUNDING`, and both name the written
value, the stored value and the shift. `pm_to_m(k)` gives `float(Fraction(k,
10**12))`, so a vertex written as `100` in a `mm` component is exactly `0.1`.
Values beyond about ±9.2e6 m are `E-DOMAIN`.

## Python API

| Name | Use |
|---|---|
| `q(value, quantity)` | SI float; raises `UnitError`, warns `UnitWarning` |
| `q_array(values, quantity)` | SI list of a tagged array, a dimensionless array or a list of quantity strings |
| `convert(value, quantity, path=...)` | `Conversion` with `value`, `exact` (Fraction), `unit`, `text`, `diagnostics`, `number_text` and `unit_text`; never raises for a bad value |
| `convert_array(values, quantity, path=...)` | `ArrayConversion` with `values`, one `Conversion` per entry and every diagnostic; never raises for a bad value |
| `convert_complex(value, quantity, path=..., allow_gain=False)` | `ComplexConversion` under exp(−iωt): real value, `{re, im}` or `{n, k}`; `E-GAIN` for a passive material |
| `is_quantity_text(s)` | number, space and a unit of either table |
| `format(value, quantity, unit)` | quantity string with the shortest number that converts back to exactly `value` |
| `quantity(name)`, `menu(name)`, `names()` | registry lookups; `Quantity` objects are read-only and give the name's `rank`, `places`, `sign`, `definition` and `scope` |
| `display_groups()` | the display groups, read-only |
| `normalize(text)` | the character map, attached forms and space rules |
| `length_to_pm(value, length_unit)`, `pm_to_m(k)` | geometry grid |
| `exact_number(value)` | the exact `Fraction` of a decimal literal text or a bare number, as the quantity reader reads it; `None` when far outside a double |
| `generate_tables()` | text of `unit_tables.json` from `quantities.json` |
| `Diagnostic`, `Fix`, `Suggestion`, `DIAGNOSTIC_CODES` | diagnostics; `Fix.patch(pointer)` gives a JSON Patch operation |

`format` and `names` are not in `__all__`, so `from physmat.units import *` does
not hide the builtin `format` or `physmat.names`; call them as `units.format(...)`
and `units.names()`. `pm_to_m` takes an integer only (an `int` or a numpy
integer).

`exact_number(value)` is the quantity reader's literal value made public, for readers of other
modules that need a bare number's exact value (simcase's version-1 geometry reads its bare numbers and
expression literals with it). The power of ten is read on the text before any arithmetic, so no
`Fraction` or `Decimal` of an oversized literal is built: beyond ±1000, or an integer over 1100 bits, or
a non-finite float or `Decimal`, it returns `None`. Text that is not an ASCII decimal literal (`"1e"`,
`"0x10"`, `" 1 "`, `"1_000"`, `"NaN"`, non-ASCII digits, `""`) raises `ValueError`; a `bool` or
another type raises `TypeError`. A float is read through its shortest repr, as its JSON text is:
`exact_number(0.1) == Fraction(1, 10)`. A text with more than `MAX_LITERAL_DIGITS` (4300) digits
before or after its point raises `LiteralTooLong`, a `ValueError` whose `digits`, `side` and `limit`
give the counts (its message shows the counts, not the text). The digits are counted on the text,
before any conversion. 4300 is Python's own limit for converting digit text to an integer, which
`Fraction(text)` met before `exact_number` existed, so no literal it read is refused. The digit
bound applies to text only. A Python `Decimal` is bounded on its power of ten alone, as `Fraction`
read one with no digit limit, so a `Decimal` of many digits is read in full. A JSON request never
passes one, because the JSON reader bounds a number's length first. The number part of a quantity text
is held to the same bound, before the number is converted and before its unit is looked up:
`convert("0.<4301 digits> um", "length")` gives `E-DOMAIN` with the counts ("a number with 4,301
digits after its point; at most 4,300 are read on each side") and never repeats the text.

`import physmat.units` needs only the standard library: `physmat` now loads its
other submodules and names on first use, so numpy and scipy are imported only by
the material modules.

## Checks

`tests/physmat/test_units.py` implements the checks fixed before the
implementation, against an independent table of exact SI factors:

| Check | Test |
|---|---|
| R1 every unit on every menu converts sample decimals bit for bit to `float(Fraction(text) × factor)` (+ the `degC` offset); `"200 GPa"`, `"200000 MPa"`, `"2e11 Pa"` agree; `"25 degC"` == 298.15 | `test_r1_*` |
| R2 no menu holds two spellings equal under `str.casefold()` | `test_r2_*` |
| R3 the frozen table equals the generator output byte for byte, across hash seeds | `test_r3_*` |
| R4 every character-map entry, superscript and space, table-driven; no NFKC | `test_r4_*` |
| R5 every known-refused entry yields its code and its reading; every spelling the design names is pinned | `test_r5_*` |
| R6 `degC` in a compound: refused with a K fix that keeps the value; for a difference: a suggestion, never a fix | `test_r6_*` |
| R7 `"58 MS/m"` for `thermal_conductivity` names `electrical_conductivity`; exact hints | `test_r7_*` |
| R8 `"1e400 Pa"` and `"1e-330 m"` are `E-DOMAIN` | `test_r8_*` |
| R9 standard library only, with numpy and scipy blocked | `test_r9_*` |
| R10 `q()` gives a float, `q_array()` a list; bare numbers only for dimensionless quantities | `test_r10_*` |
| R11 each canonical unit is on its menu; every menu unit has the quantity's dimension; every menu equals the starter tables | `test_r11_*` |
| R12 the existing physmat tests pass unchanged | `test_r12_*` |
| Registry additions for the document reader: every new name with its unit and places, the reader's codes, sign sentences on every direction-qualified name, statistic definitions and ranks, half-power output units, the `length` display group, re-prefixed input compounds refused by reading (never unknown), `convert_array`, `convert_complex` and `E-GAIN`, the library datum, and generator refusals of broken name fields | `test_p2_*` |

The file also has one test per precedence rule and per raised code, and checks
fixes, suggestions (every suggestion converts back to the SI value it shows),
messages, bands, the pm grid, numpy inputs, the caller's decimal context, `format`
round trips on every menu unit and the repair of a broken `unit_tables.json`.

```bash
python -m pytest -q tests/physmat
```

## Not done yet

- Only `simcase` calls the converter: its format 0.3 reader (with its slot table,
  decimal-preserving JSON reader and writer, component objects, ranges, model
  coefficients and annotated values with `accept`;
  [document format 0.3](../simcase/document_format.md)), which every `simcase` document
  kind and Studio read; `galerkin` and `sipi` do not call it yet. The JSON Schema,
  tables, impedances and the generated documentation tables are not done.
- Checks that need more than one value (sound speed, Celsius-as-kelvin, mesh
  estimate, ...) and `E-SPECTRAL`, `E-BASIS` are not here.
- The list of echoed inputs placed in `result` comes from the result summaries as
  the step-2 specification maps them; every document kind checks it against its
  converted results, and `tests/simcase/test_units_closure.py` checks every quantity
  that a shipped example's summary echoes.
- Messages are English; the registry has English and Korean titles for every code.
  Unicode display forms (`µm`, `°C`, `W/(m·K)`) and display profiles are not here.
- Physical constants, the same-unit pairs list and the coupling table are not in the
  registry yet, and the entries have no `display`, `depth_exponent` or
  `not_to_be_confused_with` fields yet (display forms and the integration basis
  come later).
- Left out of the registry: `design_velocity` (its unit depends on the parameter),
  `huray_populations` (a list of roughness entries) and the cavity kernel
  coefficients (internal).
