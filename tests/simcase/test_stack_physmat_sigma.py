# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.stack``: a local material's ``electrical_conductivity`` written as ``"physmat:<record>"``.

The stack evaluates the record as physmat gives it, the resistivity 1/sigma linear between the printed points, as it
already did for a layer whose material is the record itself. A table typed into the document and a thermal
conductivity record stay linear between their points.

Checks registered before the fix (never loosened):

- S1: for each of physmat's three sigma(T) records, ``value(layer, "electrical_conductivity", temperature=T)`` of a
  local material that names the record equals physmat's own evaluation bit for bit on a probe (every point, every
  midpoint, 301 even temperatures over the range, 450 K). Copper at 450 K is 36416605.97232337 S/m, also where
  the layer's material is the record itself.
- S2: a typed table of each property and a thermal conductivity record are numpy.interp of their values, bit for
  bit; a temperature outside a record is refused as before (E-DOMAIN, the same words).
- S3: with the fix taken out, S1 fails (planted and seen).
"""
from pathlib import Path

import numpy as np
import pytest

import physmat
from simcase.stack import StackError, read_stack

RECORDS = ("copper_vs_temperature", "aluminum_vs_temperature", "tungsten_vs_temperature")
CU = "physmat:copper_vs_temperature"
AXIS = np.array([250.0, 300.0, 350.0, 400.0, 450.0, 500.0])
SIGMA, K, SEEBECK = [6.9e7, 5.8e7, 4.9e7, 4.3e7, 3.8e7, 3.4e7], [410.0, 400.0, 395.0, 392.0, 389.0, 386.0], [1.2, 1.8, 2.4]


def typed(unit, values):
    return {"model": "temperature_table", "temperature": {"unit": "K", "values": list(AXIS[:len(values)])},
            "values": {"unit": unit, "values": values}}


def rod(material, kind="joule.steady3d"):
    """A rod of one layer, as the Joule and thermoelectric documents of a bar write it."""
    return {"openphysics": "0.3", "name": "rod",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 10},
                "background": {"material": None},
                "features": [{"name": "stack", "type": "layers", "z0": 0,
                              "layers": [{"name": "rod", "thickness": 10, "material": "m"}]}]}}},
            "materials": {"m": material},
            "physics": {"p": {"type": kind, "prescribed_electric_potential": {"z0": "0.05 V", "z1": "0 V"},
                              "prescribed_temperature": {"z0": "300 K", "z1": "300 K"},
                              "initial_temperature": "300 K", "iteration": {"temperature_tolerance": "1e-9 K"}}},
            "mesh": {"element_size": "2.5 mm"}}


def table_of(record, key="electrical_conductivity"):
    return physmat.material(record).properties[key].value


def probe(table):
    t = np.asarray(table.temperature, dtype=float)
    return t, np.concatenate([t, (t[:-1] + t[1:]) / 2, np.linspace(t[0], t[-1], 301), [450.0]])


@pytest.mark.parametrize("record", RECORDS)
def test_s1_a_local_reference_is_evaluated_as_physmat_evaluates_the_record(record):
    stack = read_stack(rod({"electrical_conductivity": f"physmat:{record}", "thermal_conductivity": "400 W/(m K)"}))
    table = table_of(record)
    t, T = probe(table)
    for x in T:
        ours, theirs = stack.value("rod", "electrical_conductivity", temperature=float(x)), float(table(float(x)))
        assert ours == theirs and isinstance(ours, float), (x, ours, theirs)
    # sigma linear between the points, the reading that was wrong, is higher inside an interval that bends
    middle, s = (t[:-1] + t[1:]) / 2, np.asarray(table.values, dtype=float)
    ours = np.array([stack.value("m", "electrical_conductivity", temperature=float(x)) for x in middle])
    assert float(np.max(np.interp(middle, t, s) / ours)) > 1.015


def test_s1_copper_at_450_k_by_either_way_of_naming_the_record():
    # physmat's own value on this platform (36416605.97232337 S/m on Linux; one ulp above on macOS, where NumPy's
    # interpolation fuses its multiply and add): the stack must hand it on unchanged
    import physmat
    own = float(physmat.material("copper_vs_temperature").properties["electrical_conductivity"].value(450.0))
    local = read_stack(rod({"electrical_conductivity": CU, "thermal_conductivity": "400 W/(m K)"}))
    assert local.value("rod", "electrical_conductivity", temperature=450.0) == own
    assert local.value("rod", "electrical_conductivity", temperature="450 K") == own
    library = read_stack(Path(__file__).parent / "data" / "layered_column.json")      # the layer's material is CU
    assert library.layer("plane").material == CU
    assert library.value("plane", "electrical_conductivity", temperature=450.0) == own


def test_s2_typed_tables_and_a_thermal_conductivity_record_stay_linear():
    stack = read_stack(rod({"electrical_conductivity": typed("S/m", SIGMA), "thermal_conductivity": typed("W/(m K)", K),
                            "seebeck_coefficient": typed("uV/K", SEEBECK)}, kind="thermoelectric.steady3d"))
    T = np.concatenate([AXIS, (AXIS[:-1] + AXIS[1:]) / 2, np.linspace(250.0, 500.0, 101)])
    for x in T:
        assert stack.value("rod", "electrical_conductivity", temperature=float(x)) == float(np.interp(x, AXIS, SIGMA))
        assert stack.value("rod", "thermal_conductivity", temperature=float(x)) == float(np.interp(x, AXIS, K))
    held = stack.document.si["materials"]["m"]["seebeck_coefficient"]
    for x in (250.0, 275.0, 300.0, 340.0, 350.0):
        assert stack.value("rod", "seebeck_coefficient", temperature=x) == float(
            np.interp(x, held["temperature"], held["values"]))
    # a thermal conductivity record named by a local material: linear between the record's points
    stack = read_stack(rod({"electrical_conductivity": CU, "thermal_conductivity": CU, "seebeck_coefficient": "0 V/K"},
                           kind="thermoelectric.steady3d"))
    table = table_of("copper_vs_temperature", "thermal_conductivity")
    t, T = probe(table)
    for x in T:
        ours = stack.value("rod", "thermal_conductivity", temperature=float(x))
        assert ours == float(np.interp(x, t, np.asarray(table.values, dtype=float))) == float(table(float(x)))


def test_s2_a_temperature_outside_the_record_is_refused_as_before():
    stack = read_stack(rod({"electrical_conductivity": CU, "thermal_conductivity": "400 W/(m K)"}))
    with pytest.raises(StackError) as err:
        stack.value("rod", "electrical_conductivity", temperature=100.0)
    assert (err.value.code, err.value.path) == ("E-DOMAIN", "materials.m.electrical_conductivity")
    assert str(err.value).startswith("m.electrical_conductivity: temperature 100") and \
        "a temperature table is not extrapolated" in str(err.value), str(err.value)
    with pytest.raises(StackError) as err:
        stack.value("rod", "electrical_conductivity")
    assert err.value.code == "E-KEY-MISSING"
