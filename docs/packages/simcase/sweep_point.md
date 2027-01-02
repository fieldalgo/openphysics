# One point of a parametric sweep

**English** | [한국어](../../locales/ko/pages/packages/simcase/sweep_point.md)

[simcase overview](overview.md)

A parametric sweep runs one model at several values of one quantity. Each run is a
*point*: the authored document with one value replaced. Two public functions in
[`simcase.sweep`](../../../packages/simcase/src/simcase/sweep.py) make a point:

```python
from simcase import examples, sweep_point, sweep_values

tree = examples.EXAMPLES["thermal_boundary"]            # an authored document, as a dict
base = tree["physics"]["heat1"]["thermal_conductivity"]  # "2 W/(m K)"
values = sweep_values({"unit": "W/(m K)", "values": [1, 2, 4]}, base=base)
# ["1 W/(m K)", "2 W/(m K)", "4 W/(m K)"]
point = sweep_point(tree, "physics.heat1.thermal_conductivity", values[2])
# a new authored tree; `tree` is unchanged
```

They add no document format, physics kind or result record, and they run nothing:
a point is an ordinary document, read and run like any other. Running the points of
a sweep, and showing them in Studio, is not part of these functions.

Both functions raise `simcase.DocumentError` and nothing else for a value, a path
or a document they do not take, so a caller wraps a sweep in one `except`.

## `sweep_point(document, parameter, value, *, check=True)`

- **`document`** is the authored tree (a `dict`) or a `simcase.Document`, whose
  `data` is used. It is never changed: the function works on a deep copy.
- **The result** is that copy with exactly one leaf replaced. No key moves and no
  other value is rewritten. It is a new tree even when `value` is the leaf's own
  authored value.
- **`value` is written as given.** A string stays that string and a number that
  number (an `int`, a `float`, a `Decimal`, or a number of another library such as
  `numpy.int64`). No digit is changed and no unit is respelled, so the point at the
  leaf's own authored value is the base document, text for text.
- **`check=True`** (the default) reads the point with the public reader,
  `simcase.Document.from_dict`, and lets its `DocumentError` out unchanged: the same
  code, path and words as for the same document edited by hand.
- **`check=False`** reads nothing and returns the point, for a caller that records
  a refused point. The caller asked for no reading, so a document the reader would
  refuse for another reason (a physics `type` that is not a name, for example) comes
  back as a point all the same.

The tree holds numbers as they were given, `Decimal` included, which `json.dumps`
does not write. Write a point by reading it and saving the document:
`simcase.Document.from_dict(point).save(path)`. The reader turns every number it
takes into its own form first (a `Fraction` or a numpy number included), so this
works for every point it accepts. `simcase.reader.dumps(point)` writes a point
whose numbers are `int`, `float` or `Decimal` as they are written, and raises
`TypeError` for a `Fraction` or a numpy number.

### Which leaf: the path rule

`parameter` names one leaf: a geometry parameter's value, one quantity of a
physics entry, or one scalar property of a material record written in the document.

| Form | Leaf |
|---|---|
| `geometry.parameters.<name>.value` | the value of an existing geometry parameter |
| `physics.<entry>.<key>` | a quantity written directly in a physics entry, such as `physics.heat1.thermal_conductivity` |
| `physics.<entry>.<key>.<name>` | a quantity under a name, such as `physics.heat.prescribed_temperature.z0` |
| `physics.<entry>.convection.<face>.<value>`, `physics.<entry>.radiation.<face>.<value>` | the `heat_transfer_coefficient` or `emissivity` at a face, and its `ambient_temperature`, such as `physics.heat1.convection.right.heat_transfer_coefficient` |
| `materials.<material>.<property>` | a property of a material record in the document, such as `materials.steel.thermal_conductivity` |
| `<path of a vector>[<n>]`, `<path of a vector>.<x>` | one component of a vector of a physics entry, by its number from 0 in a list (`physics.solid.traction.right[2]`) or by its name in an object (`physics.solid.prescribed_displacement.left.x`) |

The path is split on `.`: `physics`, the entry, the key. When the key holds an
object, **everything after the key is one name, dots included**, and must be a key
of that object. Boundary names contain dots, so
`physics.heat.prescribed_temperature.domain.z1` names the key `domain.z1`. When the
key holds a value, the path ends at the key.

The reader's own spelling of a path is taken as well. Its refusals and
`Document.resolved_inputs()` quote a name that is not a plain word:
`physics.heat.heat_source_density["Si (top)"]` is the same leaf as
`physics.heat.heat_source_density.Si (top)`.

A physics leaf is a single quantity when the slot table of **its own entry's kind**
reads it as a quantity, or as a material property written in the entry (the
reader's rule for `study.parameter`). The `value` of an annotated value
`{"value": ..., "accept": {...}}` is that quantity too. An enum (`type`,
`formulation`, a boundary kind), an object, a list and a key the kind does not know
are not. A multiphysics document is judged entry by entry, like a single-physics
one.

A component is a leaf when the kind reads the value around it as a short list (`["0 Pa", "0 Pa", "-1 MPa"]`) or an
object of named components. It may lie deeper than the other leaves, as in
`physics.cooling.flow.prescribed_velocity["stack.air.domain.x0"][0]`; a name with dots under such a nested key is written in
quotes. A vector as a whole, a number it does not have, a component that is not given, a value that the kind reads as a `[lower, upper]` range, and a vector written
as `{"unit", "values"}` or with its `accept` are refused (`E-CONTRACT` at `parameter`) with the path or the form to write.
`optimize`, `uncertainty` and `fit` take a component as a variable; the same component named twice is refused.

A material leaf is a property of a record written in the document's `materials`
block. It must be a quantity text or a number, and the slot table of one of the
document's physics kinds must read it as a material property, so a key that no kind
reads is not a leaf. A library reference (`"physmat:..."`), a table, a model, an
annotated value and the record itself are refused by name (table below).

A parameter that nothing uses is taken, and so is a parameter whose authored value
is an expression: the point replaces the expression with the value. The reader
accepts both in a document edited by hand.

### A value the document's own study sweeps

A document with `"study": {"type": "sweep", "parameter": ..., "values": ...}` runs
its study's values. A point of that same value would be read without complaint and
then ignored by the run, so `sweep_point` refuses it under both `check` values:
`'physics.em1.vacuum_wavelength' is already swept by this document's study
(study.parameter); a run would use the study's values, not the point's`. Any other
leaf of such a document is taken, and its `study` block is left as it is.

### Why an expression is not a sweep value

`value` is a quantity string such as `"5 um"`, or a finite number for a ratio. An
expression (`"2 * w"`) or a parameter name (`"w"`) is refused, although the reader
takes one as a parameter's value: a point is one number, and an expression would
make the point depend on other parameters.

A string is a quantity string when the reader reads it as one
(`physmat.units.is_quantity_text`): a number and a unit of the spelling table, or
of its list of known refused spellings, separated by a space; an attached `%` or
degree sign and padded or doubled spaces are read as well. What is done with any
other string depends on `check`.

### What `sweep_point` refuses, and when the reader speaks

Both `check` values, before anything is read:

| Request | Code | Path | Message |
|---|---|---|---|
| `parameter` is not a string, or names nothing in the document (a typo in a geometry path included) | `E-CONTRACT` | `parameter` | `'<path>' names no value of this document; a sweep names geometry.parameters.<name>.value or one quantity of a physics entry` |
| a geometry path that is in the document and is not a parameter's `value` (`.range`, `.kind`, a feature coordinate, `domain.zmax`) | `E-CONTRACT` | `parameter` | `'<path>' is not a value that can be swept; sweep the parameter that feeds it (geometry.parameters.<name>.value)` |
| a path under `mesh` or any other block that is not `geometry`, `physics` or `materials` | `E-CONTRACT` | `parameter` | `only a geometry parameter or a physics quantity can be swept; '<path>' is neither` |
| a material path that is not `materials.<material>.<property>` (the record itself, or a path into a property) | `E-CONTRACT` | `parameter` | `'<path>' is not a property of a material record; a sweep names materials.<material>.<property>` |
| a material property that is a library reference | `E-CONTRACT` | `parameter` | `'<path>' is a library reference (physmat:...); only a value written in the document can be swept` |
| a material property that is an annotated value, a model, a table or another object | `E-CONTRACT` | `parameter` | `'<path>' is a table, not one scalar property; only a quantity text or a number can be swept` (and so on for each form) |
| a material property that no physics kind of the document reads as a scalar property | `E-CONTRACT` | `parameter` | `'<path>' is not a scalar property that this document's physics reads` |
| a physics leaf that is not a single quantity | `E-CONTRACT` | `parameter` | `'<path>' is not a single quantity` |
| a leaf the document's study sweeps | `E-CONTRACT` | `parameter` | `'<path>' is already swept by this document's study (study.parameter); a run would use the study's values, not the point's` |
| a number that is not an integer or a decimal (a `Fraction`) too large for a double: the reader reads such a number through its double and raises for one that has none, so it is refused before it is written; one beyond the exponent bound gets the words of the row below | `E-VALUE-FORM` | `value` | `the sweep value is beyond the largest double (about 1.8e308); a number that is not an integer or a decimal is read through its double` |

**With `check=True` the reader speaks first.** Apart from the rows above, the value
is written and the point is read; if the reader refuses, its refusal is the answer:
an unknown unit (`E-UNIT-UNKNOWN`, with the units the quantity takes), a missing
unit, a unit of another dimension, `null`, a list, a number beyond the reader's
bounds. `sweep_point`'s own refusal is left for what the reader accepts and a sweep
does not take:

| Value the reader accepted | Code | Path | Message |
|---|---|---|---|
| an expression or a parameter name | `E-VALUE-FORM` | `value` | `'2 * via_w' is an expression; a sweep value is one quantity such as "5 um" (or a number for a ratio)` |
| a number written as text, on a ratio | `E-VALUE-FORM` | `value` | `'0.25' is text; pass the number 0.25 for a ratio` |
| a number with a decimal exponent beyond 1000 that the reader reads as another (a `Fraction` of 10^-5000 is read as 0) | `E-VALUE-FORM` | `value` | `the sweep value has a decimal exponent beyond 1000, which no document number has` |

**With `check=False` nothing is read**, so `sweep_point` judges the value alone:

| Value | Code | Path | Message |
|---|---|---|---|
| a string that is not a quantity string | `E-VALUE-FORM` | `value` | `'350 furlong' is not a quantity string (a number, one space and a unit, such as "5 um")` |
| a number written as text | `E-VALUE-FORM` | `value` | `'0.25' is text; pass the number 0.25 for a ratio` |
| neither a string nor a number (`None`, a list, a `bool`) | `E-VALUE-FORM` | `value` | `a sweep value is a quantity string such as "5 um" or a number, not null` |
| NaN or infinity | `E-VALUE-FORM` | `value` | `the sweep value is not a finite number` |
| a number with a decimal exponent beyond 1000 | `E-VALUE-FORM` | `value` | `the sweep value has a decimal exponent beyond 1000, which no document number has` |

### What the reader decides

Everything else is the reader's, with the code, path and words it gives a document
edited by hand; `sweep_point` holds none of these rules.

| Value | The reader's answer |
|---|---|
| outside the parameter's `range` | `E-DOMAIN` at `geometry.parameters.<name>.value` |
| a bare number for a length parameter or a physics quantity with a unit | `E-UNIT-MISSING` |
| a quantity string for a ratio parameter | `E-VALUE-FORM` |
| a unit of another dimension (`"5 K"` for a length) | `E-UNIT-DIMENSION` at the leaf |
| a unit the spelling table does not have | `E-UNIT-UNKNOWN` at the leaf |
| a value that makes a thickness zero or negative, inverts a box, empties a selection or puts a fixed temperature on an inner face | the reader's or the kind's own refusal, at the path it names |

## `sweep_values(values, base=None)`

`sweep_values` turns a list or a range into the values `sweep_point` takes: quantity
strings `"<number> <unit>"` with a unit, numbers without one.

| `values` | Meaning |
|---|---|
| `{"unit": "um", "values": [2, 5, "10.0"]}` | a tagged array: numbers or decimal literals, the unit written once |
| `[0.25, 0.5]` | a plain list, for a ratio or a dimensionless quantity |
| `{"unit": "um", "from": 2, "to": 10, "count": 5}` | a range; the unit is optional for a ratio |

It does not know the swept quantity: it does not check the unit's dimension (the
reader does, when the point is read). One call writes at most 100,000 values.

### One text per number

Each entry is read as a decimal: a string as its literal (the number grammar of a
quantity string, `[+-]?digits[.digits][e[+-]digits]`), a `Decimal` as it is, an
integer exactly and a `float` or another number (a `Fraction`) through the shortest
`repr` of its double, so `0.1` means the decimal 0.1 and `Fraction(1, 3)` the
decimal 0.3333333333333333; a numpy `float32` 0.1 is the decimal of its double,
0.10000000149011612, as the reader reads it. A number text and a `Decimal` hold at most 4,300 digits
on each side of the point, as the reader reads a number text; a size is judged on
the lengths of the numbers, never by writing them out. The decimal is then written in one canonical text, so `5`, `5.0` and
`"5.00"` give the same point document.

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

Without a unit an entry is a `Decimal` of that text. `sweep_values([2.0])` therefore
gives `Decimal("2")`, which a count such as `mode_count` takes, while a `2.0` written
by hand is refused there: pass the values a hand edit would hold when that
difference matters.

### A range

The points are `from + (to − from)·i/(count − 1)` for `i = 0 … count − 1`, in exact
rational arithmetic from the decimal texts (a `float` through its shortest `repr`),
so `0.1 … 0.3` in three points gives `0.2`, not the `0.20000000000000004` of
doubles. `count` is an integer from 2 to 100,000 and `from` differs from `to`; a
descending range comes out in the order given. The two ends are the decimals as
given.

An interior point is written by this rule, where `h` is the step
`(to − from)/(count − 1)`:

1. A point that is a terminating decimal of at most 34 significant digits is
   written exactly: `1.0000000000001 … 1.0000000000002` in three points gives
   `1.00000000000015`.
2. Any other point is rounded, half to even, at the decimal place `10^(m − 11)`
   with `m = floor(log10 |h|)`: 12 significant digits **of the step**, not of the
   point. `0 … 1` in four points gives `0`, `0.333333333333`, `0.666666666667`, `1`.

So every written point is within `5·10⁻¹²·|h|` of its exact value, the points are
strictly ordered between the two ends, and no two points of a range are the same
number.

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
  authored: the list is then mixed, the base as it is (a `float` 5.0 is written
  `5.0`) and the others as canonical `Decimal` numbers (written `5`).
- Duplicates are found by numeric equality before the base is used, so the base's
  text never makes a second copy of a value.

### What `sweep_values` refuses

| Input | Code | Path | Message |
|---|---|---|---|
| an empty list | `E-VALUE-FORM` | `values` | `sweep values need at least one value` |
| an entry that is not a number or a decimal literal (an expression, a quantity string, a `bool`) | `E-VALUE-FORM` | `values[i]` | `values[2]: a number such as 2.5; the unit is written once, in "unit"` |
| two entries that are the same number | `E-VALUE-FORM` | `values[j]`, the later one | `values[1] and values[3] are the same value (5 um)` |
| NaN or infinity | `E-VALUE-FORM` | `values[i]` | `values[0] is not a finite number` |
| a number with a decimal exponent beyond 1000 | `E-VALUE-FORM` | `values[i]` | `values[1] has a decimal exponent beyond 1000, which no document number has` |
| an interior point of a range beyond that bound, though both ends are inside it (`-1e-1000` to `1e-1000` in 4 points) | `E-VALUE-FORM` | `values` | `point 1 of the range has a decimal exponent beyond 1000, which no document number has; choose ends or a count that keep every point within it` |
| a number with more than 4,300 digits on one side of its point | `E-VALUE-FORM` | `values[i]`, or `values` for an end of a range | `values[0] is a number with 4,301 digits after its point; at most 4,300 are read on each side` |
| a number that is not an integer or a decimal (a `Fraction`) with no double | `E-VALUE-FORM` | `values[i]` | `values[0] is beyond the largest double (about 1.8e308); a number that is not an integer or a decimal is read through its double` |
| a range with `count` below 2, a `count` that is not an integer, or `from` equal to `to` | `E-VALUE-FORM` | `values` | `a range needs from ≠ to and a count of at least 2` |
| more than 100,000 points | `E-VALUE-FORM` | `values` | `a range has at most 100,000 points; its count is larger` |
| both `values` and `from`/`to`/`count` | `E-VALUE-FORM` | `values` | `give a list of values or a range, not both` |
| a key other than `unit`, `values`, `from`, `to`, `count` | `E-KEY-UNKNOWN` | `values` | `'units' is not a key of sweep values; they take "unit" with "values", or "unit" with "from", "to" and "count"` |
| neither `values` nor a range, or a range without one of its keys | `E-KEY-MISSING` | `values` | `a range needs "to" beside "from" and "count"` |
| not a list or an object; `values` that is not a list; a `unit` that is not a unit text | `E-VALUE-FORM` | `values` | `the "unit" of sweep values is a unit text such as "um", not a number` |

An end of a range is refused at `values` in the entry's words, with `from` or `to`
in place of the index. The bound on the exponent is the reader's own: it refuses
such a number in a document edited by hand as well.

## Running points: `run_points(points, *, workers=None, max_nodes=50_000, on_result=None)`

`simcase.run_points` runs a list of document trees (sweep points, for example). Each runs as the
optimizer runs a point: read, run, and the run's `summary.json` as data. The uncertainty driver runs
its samples through the same function.

```python
from simcase import examples, run_points, sweep_point, sweep_values

tree = examples.EXAMPLES["thermal_boundary"]
values = sweep_values({"unit": "W/(m K)", "values": [1, 2, 4, 8]}, base="2 W/(m K)")
points = [sweep_point(tree, "physics.heat1.thermal_conductivity", v) for v in values]
if __name__ == "__main__":                    # a script needs this guard with workers: see below
    results = run_points(points, workers=2)
    for r in results:
        print(r["index"], r["status"], r["summary"]["maximum_temperature"] if r["status"] == "ok" else r["error"])
```

**The result.** One entry per point, in point order: `{"index": i, "status": "ok", "summary": {...}}`
or `{"index": i, "status": "failed", "error": "<ExceptionType>: <message>"}`. A point that fails does
not stop the others.

**`workers`.**
- **None** (the default) runs the points here, one after another.
- **A positive integer N** runs them in N worker processes. Anything else is refused before a
  process starts.

**`on_result(entry)`** is called in this process as each point finishes, in the order they finish.
An exception it raises stops the run, and every worker is ended before it propagates.

### Worker processes

- **The same result.** The list is the same whatever the number of workers. Byte for byte, apart
  from each summary's `timing` block: wall times differ between any two runs, even two serial ones.
  The uncertainty driver's `uncertainty.json` is byte-identical with and without workers, timing
  included, because it holds no wall time.
  - **Measured** on Linux with 4 cores, under OpenBLAS's SkylakeX and Haswell kernels. For the slab's
    uncertainty report, the serial run was at one BLAS thread and at the parent's default of 4: no
    difference.
  - **A threaded serial run can differ.** On a larger model, a threaded BLAS can round a solve
    differently from the one-thread BLAS of a worker; an optimizer's own arithmetic does not
    (see the [optimization guide](optimization.md#worker-processes)). Byte identity is claimed between worker
    counts, and against a serial run at one thread (`OPENBLAS_NUM_THREADS=1`,
    `OMP_NUM_THREADS=1`), not against a threaded one. The `simcase` command starts with
    [one thread](../../guide/execution-paths.md#blas-threads); your own Python program does not. It is not claimed for other BLAS libraries or
    machines.
- **Spawn on every OS.** Workers are started with the `spawn` start method, so Linux behaves as
  macOS and Windows do. A worker imports the main module of the program that started it, so a
  script must run its work under `if __name__ == "__main__":`. Without the guard the import would
  start the work again. The run is refused at once, in words that name the guard, instead of hanging.
  - `python -c`, an interactive interpreter and a notebook have no main file and work as they are.
  - Code read from standard input (`python - < script.py`) is refused: a worker cannot import it.
- **One thread each.** Each worker starts with `OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS`,
  `MKL_NUM_THREADS` and `VECLIB_MAXIMUM_THREADS` at 1, so N workers use about N cores. This process's
  own environment is left as it was.
- **No state in a worker.** A worker receives one point at a time and keeps nothing between points.
- **A worker that ends without a result** (killed, out of memory, a crash in compiled code): its
  point runs again in a fresh worker. If that worker ends too, the point fails: "the worker process
  ended without a result 2 times (exit code c)". On exit code −9 this adds that the out-of-memory
  killer is the usual cause on Linux, and to run with fewer workers.

**Memory.** Each worker holds its own copy of the program, so N workers take about N × (the import
cost + the point's own peak). Measured peak RSS of one worker:

| worker | peak RSS |
|---|---|
| imported simcase, ran nothing | 103 MiB |
| after the 2D slab (a few hundred nodes) | 103 MiB |
| after a 2D heat model of 48,290 nodes (near the default `max_nodes`) | 251 MiB |

Four workers on the 48,290-node model therefore take about 1 GiB. A worker's peak did not grow over
200 points.

**Time.** On a 4-core Linux machine, the uncertainty report of the slab took:
- 43.8 s in this process and 45.8 s with 1 worker (1,024 runs of 0.04 s each);
- 25.7 s with 2 workers and 15.0 s with 4: a speed-up of 2.9.

Starting a worker costs about 0.7 s, so a few short points are faster without workers.

## A component as a variable: registered checks

Fixed before `optimize`, `uncertainty` and `fit` took a component
([`tests/simcase/test_sweep_more_values.py`](../../../tests/simcase/test_sweep_more_values.py); measured on Linux x86-64, 2027-01-02). The strip is held at its left end and
pulled at its right end by t: its free end moves by u = tL(1 + ν)(1 − 2ν)/(E(1 − ν)).

| Check | Reference | Threshold | Measured |
|---|---|---|---|
| V1 the document that each driver runs at a value of the component | the document with the component written by hand | the same tree | the same |
| V2 `optimize`: t for a given u | the closed form | 1e-3 | the same number, 5 MPa |
| V3 `uncertainty`: a normal t | every sample's u over its t is the same; std(u)/mean(u) = std(t)/mean(t) of the samples | 1e-8 | 3e-15; 1e-15 |
| V4 `fit`: t from u | the closed form | 1e-6 | 3e-15 |
| V5 a whole vector, a number that it does not have, a vector with its accept | refused at the variable's `path` with the path to write | as stated | as stated |
| V6 one component under two spellings | refused as the same value | as stated | as stated |
| V7 the variables that were taken before | the drivers' tests | unchanged, but for the one that said that no component is taken | passed; three tests that said that a value of a convection is not taken were changed too |

## Limits

- **One leaf.** A point changes one value. Sweeping two quantities together, or a
  quantity that several leaves hold, takes a geometry parameter that feeds them.
- **Few values in an object under a name.** Of those only the values of a convection and a radiation
  above and the components of a vector are leaves. The object itself "is not a single quantity", and a path to another
  value in such an object "names no value".
- **Geometry through parameters only.** A feature coordinate, a domain bound and a
  mesh size are not sweep paths.
- **Material properties: scalars of local records only.** A property of a library
  material, a temperature table and a model are not sweep paths. Sweep a local
  record's scalar instead.
- **The reader decides validity.** `sweep_point` checks the request, not the model:
  units, ranges and every geometric consequence are checked when the point is read.
- **The study block.** Only the `study` block at the document's top level is
  looked at.
- **Nothing runs.** Nothing here meshes or solves a point.

The behaviour is checked by
[`tests/simcase/test_sweep_point.py`](../../../tests/simcase/test_sweep_point.py),
which compares each point with the same document edited by hand, through the public
reader, and runs the code blocks of this page.
