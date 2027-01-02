# Layer stack and material values of a document (`simcase.stack`)

**English** | [한국어](../../locales/ko/pages/packages/simcase/stack.md)

A [format 0.3 document](document_format.md) already describes a layered part's geometry and its
materials. `simcase.stack` hands both to another program, such as a power-integrity or
signal-integrity tool, so that the program uses exactly the dimensions and property values that
simcase solves with. The user writes them once, in the document.

```python
from simcase.stack import read_stack

stack = read_stack("column.json")       # a path, JSON text, a dict or a simcase.Document
for layer in stack.layers:              # bottom up
    print(layer.name, layer.material, layer.z0, layer.z1, layer.thickness)   # metres
(xmin, xmax), (ymin, ymax) = stack.footprint                                  # metres
sigma = stack.value("plane", "electrical_conductivity", temperature=316.5)    # S/m
eps = stack.value("buildup", "relative_permittivity")                        # (3.3+0j)
```

## What it reads

- **The whole document first.** `read_stack` reads the document with simcase's own reader, so a
  document is accepted or refused exactly as `simcase.run` would accept or refuse it
  (`DocumentError` with its diagnostics: an unknown material, an unknown `physmat:` name, a value
  outside its domain, a property no simcase physics reads such as `loss_tangent`).
- **One `3d` component holding exactly one `layers` feature of slab layers** (each layer names a
  `material`). The footprint is the component's domain rectangle. Footprint layers, other features,
  `2d` components and void layers are refused (`E-CONTRACT`).
- **Lengths** come from the document's 1 pm grid, each rounded once to metres as
  `float(Fraction(pm, 10**12))`. These are the doubles at which the extruded heat mesh places its layer
  interfaces.
- **A local material's values** are the SI values the reader stored (`Document.si["materials"]`),
  returned as they are. A real value written for a property held complex, such as
  `relative_permittivity`, stays complex.
- **A `physmat:<name>` record's values** are physmat's own: a constant, or a
  [temperature table](../physmat/overview.md#temperature-tables-sourced-linear-not-extrapolated)
  (`*_vs_temperature`). Its property names are physmat's (`thermal_conductivity`,
  `electrical_conductivity`, `youngs_modulus`, `poisson_ratio`, `density`). A physmat temperature
  model that is not a table (the Hust–Lankford k(T) of `Cu`) is refused (`E-CONTRACT`).
- **Temperature tables**, local [`temperature_table`](thermal_conductivity_table.md) records
  included, are evaluated at the temperature given: a number in K, or a text such as `"300 K"`.
  The rule is linear between the points. A physmat table that stores resistivity is linear in
  resistivity. A temperature outside the table is refused; nothing is extrapolated or clamped. A
  temperature given for a constant is checked and then ignored.

## Refusals

`StackError` is a `CodedError` with `code` and `path`:

| code | when |
|---|---|
| `E-KEY-UNKNOWN` | a layer or material name that is not in the stack; a property name that is not a registry quantity |
| `E-PROPERTY-MISSING` | the material does not give the property |
| `E-KEY-MISSING` | a temperature table read without a temperature; a document of several components read without naming one |
| `E-DOMAIN` | a temperature outside a table (the message names the range), NaN, or not above 0 K |
| `E-UNIT-DIMENSION`, `E-UNIT-UNKNOWN` | a temperature text that is not a temperature |
| `E-CONTRACT` | geometry outside the scope above; a property in a unit other than its registry unit; a model that is not a table |

## Example and checks

`tests/simcase/data/layered_column.json` is a five-layer package column: core, copper plane
(`physmat:copper_vs_temperature`), build-up, interposer and memory, 11.5 × 7.6 mm. **Its dimensions
and values are assumptions, not measured data.** It runs as `thermal.steady3d`.
`tests/simcase/test_stack.py` checks the following:
- the levels are the pm grid rounded once, and every level is a node height of the heat mesh
  (bit-identical);
- each local value equals `Document.si` and each table value equals physmat's, by `float.hex`;
- the heat imbalance is at most 1e-9 W;
- each refusal above is raised with its code.

## Limits

- Patterns are not read: holes in a plane, dies smaller than the substrate, footprint layers.
- Loads such as power are not part of the stack.
- `loss_tangent` cannot be written, because simcase refuses a property that none of its physics
  reads.
- Among simcase's own physics the [Joule](electric_joule.md) and
  [thermoelectric](thermoelectric3d.md#temperature-tables) kinds, and `electric.steady3d` in a
  [loop with its heat](multiphysics_document.md#a-conductivity-that-follows-the-temperature), read copper's `electrical_conductivity` table, from a
  local material that names the record; `read_stack` evaluates it by the same rule.
