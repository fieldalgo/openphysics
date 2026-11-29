# One point of a parametric sweep

**English** | [한국어](../../locales/ko/pages/packages/simcase/sweep_point.md)

[simcase overview](overview.md)

A parametric sweep runs one model at several values of one quantity. Each run is a
*point*: the authored document with one value replaced. Two public functions in
[`simcase.sweep`](../../../packages/simcase/src/simcase/sweep.py) make a point:

```python
from simcase import sweep_point, sweep_values

values = sweep_values({"unit": "um", "values": [5, 10, 20]}, base="10 um")
# ["5 um", "10 um", "20 um"]
point = sweep_point(tree, "geometry.parameters.t_ox.value", values[0])
# a new authored tree; `tree` is unchanged
```

They add no document format, physics kind or result record, and they run nothing:
a point is an ordinary document, read and run like any other. Running the points of
a sweep, and showing them in Studio, is not part of these functions.

## `sweep_point(document, parameter, value, *, check=True)`

- **`document`** is the authored tree (a `dict`) or a `simcase.Document`, whose
  `data` is used. It is never changed: the function works on a deep copy.
- **The result** is that copy with exactly one leaf replaced. No key moves and no
  other value is rewritten.
- **`value` is written as given.** A string stays that string; an `int`, a `float`
  or a `Decimal` stays that number. No digit is changed and no unit is respelled, so
  the point at the leaf's own authored value is the base document, text for text.
- **`check=True`** (the default) reads the point with the public reader,
  `simcase.Document.from_dict`, and lets its `DocumentError` out unchanged: the same
  code, path and words as for the same document edited by hand. **`check=False`**
  returns the point unread, for a caller that records a refused point.

### Which leaf: the path rule

`parameter` names one leaf: a geometry parameter's value, or one quantity of a physics entry.

| Form | Leaf |
|---|---|
| `geometry.parameters.<name>.value` | the value of an existing geometry parameter |
| `physics.<entry>.<key>` | a quantity written directly in a physics entry, such as `physics.heat1.thermal_conductivity` |
| `physics.<entry>.<key>.<name>` | a quantity under a name, such as `physics.heat.prescribed_temperature.z0` |

The path is split on `.`: `physics`, the entry, the key. When the key holds an
object, **everything after the key is one name, dots included**, and must be a key
of that object. Boundary names contain dots, so
`physics.heat.prescribed_temperature.via.z1` names the key `via.z1`. When the key
holds a value, the path ends at the key.

A parameter that nothing uses is taken, and so is a parameter whose authored value
is an expression: the point replaces the expression with the value. The reader
accepts both in a document edited by hand.

### Why an expression is not a sweep value

`value` is a quantity string such as `"5 um"`, or a finite number for a ratio. An
expression (`"2 * w"`) or a parameter name (`"w"`) is refused, although the reader
takes one as a parameter's value: a point is one number, and an expression would
make the point depend on other parameters. A string is a quantity string when the
reader reads it as one (`physmat.units.is_quantity_text`: a number, one space and a
unit of the spelling table); any other string, including a number written as a
string and a unit the table does not have, is refused in the same words.

### What `sweep_point` refuses

These refusals come from `sweep_point` itself, as `DocumentError`, before the reader
is asked and whatever `check` is.

| Request | Code | Path | Message |
|---|---|---|---|
| `parameter` is not a string, or names nothing in the document | `E-CONTRACT` | `parameter` | `'<path>' names no value of this document; a sweep names geometry.parameters.<name>.value or one quantity of a physics entry` |
| a geometry path that is not a parameter's `value` (`.range`, `.kind`, a feature coordinate, `domain.zmax`) | `E-CONTRACT` | `parameter` | `'<path>' is not a value that can be swept; sweep the parameter that feeds it (geometry.parameters.<name>.value)` |
| a path under `mesh`, `materials` or any other block | `E-CONTRACT` | `parameter` | `only a geometry parameter or a physics quantity can be swept; '<path>' is neither` |
| a physics path whose leaf is an object, a list or an enum (`type`) | `E-CONTRACT` | `parameter` | `'<path>' is not a single quantity` |
| `value` is an expression or a parameter name | `E-VALUE-FORM` | `value` | `a sweep value is a quantity such as "5 um" (or a number for a ratio), not an expression` |
| `value` is not a string or a finite number (`None`, a list, a `bool`, NaN, infinity) | `E-VALUE-FORM` | `value` | `a sweep value is a quantity string or a number` |

A physics leaf is a single quantity when the reader's slot table reads it as a
quantity or as a material property written in the entry.

### What the reader decides

Everything else is the reader's, with the code, path and words it gives a document
edited by hand; `sweep_point` holds none of these rules.

| Value | The reader's answer |
|---|---|
| outside the parameter's `range` | `E-DOMAIN` at `geometry.parameters.<name>.value` |
| a bare number for a length parameter or a physics quantity with a unit | `E-UNIT-MISSING` |
| a quantity string for a ratio parameter | `E-VALUE-FORM` |
| a unit of another dimension (`"5 K"` for a length) | `E-UNIT-DIMENSION` at the leaf |
| a value that makes a thickness zero or negative, inverts a box, empties a selection or puts a fixed temperature on an inner face | the reader's or the kind's own refusal, at the path it names |

## `sweep_values(values, base=None)`

`sweep_values` turns a list or a range into the values `sweep_point` takes: quantity
strings `"<number> <unit>"` with a unit, `Decimal` numbers without one.

| `values` | Meaning |
|---|---|
| `{"unit": "um", "values": [2, 5, "10.0"]}` | a tagged array: numbers or decimal literals, the unit written once |
| `[0.25, 0.5]` | a plain list, for a ratio or a dimensionless quantity |
| `{"unit": "um", "from": 2, "to": 10, "count": 5}` | a range; the unit is optional for a ratio |

It does not know the swept quantity: it does not check the unit's dimension (the
reader does, when the point is read) and sets no limit on the number of points.

### One text per number

Each entry is read as a decimal: a string as its literal (the number grammar of a
quantity string, `[+-]?digits[.digits][e[+-]digits]`), a `Decimal` as it is, an `int`
exactly and a `float` through its shortest `repr`, so `0.1` means the decimal 0.1.
The decimal is then written in one canonical text, so `5`, `5.0` and `"5.00"` give
the same point document.

| Rule | Input | Text |
|---|---|---|
| zero is `0`, without a sign | `0.0`, `"-0.0"`, `"0e5"` | `0` |
| trailing zeros of the fraction are removed, and a bare point with them | `"2.50"`, `"10.0"` | `2.5`, `10` |
| positional notation when the decimal exponent of the leading digit is from −7 to 15 | `"1e-7"`, `1e12`, `"1.5e15"` | `0.0000001`, `1000000000000`, `1500000000000000` |
| otherwise one digit, a point and the rest if any, `e` and the exponent, with no `+` and no leading zeros | `"1e-08"`, `"2.5E+16"`, `10**16` | `1e-8`, `2.5e16`, `1e16` |
| a leading `-` for a negative number, never a `+` | `"-2.50"`, `"+7"` | `-2.5`, `7` |

The unit is written as given after `physmat.units.normalize` (the reader's character
aliases, so `µm` becomes `um`) and is never converted: `0.01 mm` stays `0.01 mm`.
There is one space between the number and the unit.

### A range

The points are `from + (to − from)·i/(count − 1)` for `i = 0 … count − 1`, in exact
rational arithmetic from the decimal texts, so `0.1 … 0.3` in three points gives
`0.2`, not the `0.20000000000000004` of doubles. `count` is an integer of at least 2
and `from` differs from `to`; a descending range comes out in the order given.

The two ends are the decimals as given. An interior point whose exact value has more
than 12 significant digits is rounded to 12, half to even: `0 … 1` in four points
gives `0`, `0.333333333333`, `0.666666666667`, `1`.

### The base value

`base` is the swept leaf's authored value, as the document holds it. An entry that
equals `base` as a number, with the same unit after normalisation, is written as
**the base's authored text**; every other entry gets the canonical text.

```python
sweep_values({"unit": "W/m^3", "values": [1e12, 2e12]}, base="1e12 W/m^3")
# ["1e12 W/m^3", "2000000000000 W/m^3"]
```

Studio's mesh reuse key and its "No need to run" check hash a document's numbers as
written. With `base`, the point at the base value is the base document byte for
byte, so a result or a mesh the base document already has is found again.

- Same unit only: a base written in another unit (`"0.01 mm"` against values in
  `um`) matches nothing, although the lengths are equal.
- A base that is an expression matches nothing.
- Without a unit, the base is a number, and the matching entry is that number as
  authored.
- Duplicates are found by numeric equality before the base is used, so the base's
  text never makes a second copy of a value.

### What `sweep_values` refuses

`DocumentError` with `E-VALUE-FORM`:

| Input | Path | Message |
|---|---|---|
| an empty list | `values` | `sweep values need at least one value` |
| an entry that is not a number or a decimal literal (an expression, a quantity string, a `bool`) | `values[i]` | `values[2]: a number such as 2.5; the unit is written once, in "unit"` |
| two entries that are the same number | `values[j]`, the later one | `values[1] and values[3] are the same value (5 um)` |
| a range with `count` below 2, a `count` that is not an integer, or `from` equal to `to` | `values` | `a range needs from ≠ to and a count of at least 2` |
| both `values` and `from`/`to`/`count` | `values` | `give a list of values or a range, not both` |
| a number that is not finite | `values[i]` | `values[0] is not a finite number` |

An end of a range that is not a number is refused at `values` in the entry's words,
with `from` or `to` in place of the index; so is an end beyond 1e±1000, which no
document number reaches and which the exact arithmetic of a range does not expand.
An argument of another shape (not a list or an object, or a `unit` that is not a
unit text) is a `TypeError`.

## Limits

- **One leaf.** A point changes one value. Sweeping two quantities together, or a
  quantity that several leaves hold, takes a geometry parameter that feeds them.
- **No nested-object leaves.** A quantity inside an object under a name, such as
  `physics.heat1.convection.right.heat_transfer_coefficient`, cannot be swept yet:
  the object "is not a single quantity" and the nested path "names no value".
- **Geometry through parameters only.** A feature coordinate, a domain bound, a
  mesh size and a material property in `materials` are not sweep paths.
- **The reader decides validity.** `sweep_point` checks the request, not the model:
  units, ranges and every geometric consequence are checked when the point is read.
- **Multiphysics documents** are not covered by this page's tests.

The behaviour is checked by
[`tests/simcase/test_sweep_point.py`](../../../tests/simcase/test_sweep_point.py),
which compares each point with the same document edited by hand, through the public
reader.
