# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``physmat.units.convert`` keeps the conversions of a text that gave no diagnostic (by text and quantity name) and
answers the same frozen ``Conversion`` again; a text with a diagnostic is converted each time, with the caller's path.
Every answer equals the uncached conversion."""
from __future__ import annotations

import pytest

from physmat import units

TEXTS = [("10 kN", "force"), ("-5 kN/m", "line_force_density"), ("300 mm", "height"), ("0 kN", "force"),
         ("210 GPa", "youngs_modulus"), ("25 degC", "temperature"), ("1e-3 m", "length")]
REFUSED = [("10 m", "force"), ("x", "force"), ("-5 mm", "height"), ("5", "force"), ("1e999 N", "force"), ("2 MPa", "pressure")]


def fresh(text, quantity, path):
    keep = units._CLEAN_MAX
    units._CLEAN.clear()
    units._CLEAN_MAX = 0
    try:
        return units.convert(text, quantity, path=path)
    finally:
        units._CLEAN_MAX = keep


@pytest.mark.parametrize("text,quantity", TEXTS)
def test_a_kept_conversion_is_the_uncached_one(text, quantity):
    units._CLEAN.clear()
    first = units.convert(text, quantity, path="a.b")
    again = units.convert(text, quantity, path="c[3].d")
    assert again is first and not first.diagnostics
    assert first == fresh(text, quantity, "c[3].d")


@pytest.mark.parametrize("text,quantity", REFUSED)
def test_a_text_with_a_diagnostic_is_converted_each_time_at_its_path(text, quantity):
    units._CLEAN.clear()
    a = units.convert(text, quantity, path="physics.p.nodal_loads[0].force[1]")
    b = units.convert(text, quantity, path="materials.m.youngs_modulus")
    assert a.diagnostics and b.diagnostics
    assert {d.path for d in a.diagnostics} == {"physics.p.nodal_loads[0].force[1]"}
    assert {d.path for d in b.diagnostics} == {"materials.m.youngs_modulus"}
    assert (text, quantity) not in units._CLEAN
    assert a == fresh(text, quantity, "physics.p.nodal_loads[0].force[1]")


def test_only_exact_strings_are_kept():
    class Text(str):
        pass
    units._CLEAN.clear()
    units.convert(Text("10 kN"), "force")
    units.convert(10.0, "force")
    assert not units._CLEAN
