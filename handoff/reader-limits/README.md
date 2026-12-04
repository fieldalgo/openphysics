# Reader limits: handoff notes (work in progress, not for merge)

Reproductions of reader robustness defects, made on main 5caf77fcc on 2026-12-04. No fix was written.
Run each script from the repository root in a configured environment: `python -I handoff/reader-limits/repro.py`.

## Still open on 5caf77fcc

- A huge `Fraction` (10**400) given to `Document.from_dict` raises a bare `OverflowError`
  ("integer division result too large for a float"): as a domain bound, a material number,
  `mesh.element_size`, a ratio parameter's value, or a parameter's range end (ratio and length). The
  same value as an `int` is already refused (E-DOMAIN, "beyond the largest double"). The range-end case
  fails in the range-end conversion of `simcase/resolve.py` (about line 808, `float(v) if _number(v)`).
- `ID_RE` in `simcase/geometry_document.py` (line 55) ends with `$`, so a parameter named `"t_new\n"`
  and a component named `"stack3d\n"` are accepted (`re.fullmatch` or `\Z` would refuse them).
- `simcase.geometry_velocity.exact_complex` gives bare exceptions for its `offset` argument: 10**400,
  `Fraction(10**400)` and 1e300 give `OverflowError`; inf gives `OverflowError`; nan gives `ValueError`;
  `None` gives `TypeError`. `True` is read as 1. String offsets are already refused (`GeometryError`).
- The range refusal reads "geometry.parameters.t_ox.value: geometry.parameters.t_ox: value 0.0 m is
  outside its range [1e-06, 2e-05] m (E-DOMAIN)": the path is repeated, the authored "0 um" is shown as
  0.0 m, and the range is shown in m rather than as written.

## Already closed

- Deep parentheses and long parameter chains: a1b18ae35 (expressions nest at most 64 levels, E-DOMAIN;
  named parameters read by a loop). Deep JSON: ec74e4458 and 12a40b71b (E-JSON).

## Checked, nothing found

- `mesh.element_size` beyond the grid ("1e30 m", "9.3e6 m") is refused by name at run (E-DOMAIN); a
  feature's `element_size` at `from_dict`. The input "1e300 um" was not tried on this base.
- `physmat.units.length_to_pm` returns E-DOMAIN for numbers of any size, inf and nan; only bool, None and
  lists raise a `TypeError`.

## Not yet tried

- An integer of more than 4300 digits through `Document.from_dict` (string conversion in `canonical_json`).
- A unit-number text of hundreds of thousands of digits, such as "0.<320,000 digits> um".
- `{"any": "core"}` (a string instead of a list) in a mesh control's select.
- "1e999999999" in a ratio parameter (`Fraction(Decimal)`), a Decimal offset of 1e±999999999 in
  `exact_complex`, and a ratio parameter squared 20 times.
