# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steep temperature tables of the steady heat documents: they solve, and ``W-CONDUCTIVITY-RESOLUTION`` tells the ones the
elements cannot follow."""
import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, DocumentError, run  # noqa: E402
from simcase.conductivity_resolution import CODE  # noqa: E402

LENGTH, WIDTH = 0.01, 0.004                   # m; 400 K at one end, 300 K at the other


def slab(temperatures, conductivities, dimension=2, size="0.5 mm"):
    table = {"model": "temperature_table", "temperature": {"unit": "K", "values": temperatures},
             "values": {"unit": "W/(m K)", "values": conductivities}}
    if dimension == 2:
        component = {"dimension": "2d", "length_unit": "mm", "depth": None, "background": {"material": "bar"},
                     "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 4},
                     "features": [{"name": "bar", "type": "rect", "x": 0, "y": 0, "w": 10, "h": 4, "material": "bar"}]}
        ends = {"left": "400 K", "right": "300 K"}
    else:
        component = {"dimension": "3d", "length_unit": "mm", "background": {"material": None},
                     "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 4, "zmin": 0, "zmax": 10},
                     "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
                         {"name": "bar", "thickness": 10, "material": "bar"}]}]}
        ends = {"z0": "400 K", "z1": "300 K"}
    return {"openphysics": "0.3", "name": "steep", "geometry": {"version": 1, "components": {"c": component}},
            "materials": {"bar": {"thermal_conductivity": table}},
            "physics": {"heat": {"type": f"thermal.steady{dimension}d", "prescribed_temperature": ends}},
            "mesh": {"element_size": size}, "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


def solved(document, dimension=2):
    """The heat rate over the exact one (the integral of the table over 300 to 400 K), and the paths of the warning."""
    result = run(Document.from_dict(document), verbose=False)
    given = np.asarray(result.reaction_heat_rate_per_depth if dimension == 2 else result.reaction_heat_rate)
    table = document["materials"]["bar"]["thermal_conductivity"]
    t = np.linspace(300.0, 400.0, 100001)
    k = np.interp(t, table["temperature"]["values"], table["values"]["values"])
    exact = np.sum(0.5*(k[1:]+k[:-1])*np.diff(t))/LENGTH*(WIDTH if dimension == 2 else WIDTH**2)
    told = [d["path"] for d in result.summary()["diagnostics"] if d["code"] == CODE]
    return float(given[given > 0].sum()/exact), told


@pytest.mark.parametrize("dimension, size", [(2, "1 mm"), (3, "2 mm")])
def test_a_step_within_two_kelvin_solves_and_warns(dimension, size):
    ratio, told = solved(slab([250, 350, 352, 450], [1, 1, 20, 20], dimension, size), dimension)
    assert abs(ratio-1) > 0.05
    assert told == ["materials.bar.thermal_conductivity"]


@pytest.mark.parametrize("dimension, size", [(2, "0.25 mm"), (3, "1 mm")])
def test_a_table_the_elements_follow_is_silent(dimension, size):
    ratio, told = solved(slab([250, 450], [10, 20], dimension, size), dimension)
    assert ratio == pytest.approx(1.0, abs=0.01) and told == []


def test_smaller_elements_remove_the_warning():
    table = ([250, 330, 360, 450], [1, 1, 30, 30])
    coarse, fine = solved(slab(*table)), solved(slab(*table, size="0.25 mm"))
    assert coarse[1] and abs(coarse[0]-1) > 0.05
    assert fine[1] == [] and abs(fine[0]-1) < 0.01


def test_a_steep_table_too_coarse_to_solve_is_not_told_to_grow():
    with pytest.raises(DocumentError, match="changes too steeply with the temperature") as told:
        run(Document.from_dict(slab([250, 340, 342, 450], [100, 100, 1, 1], 3, "2 mm")), verbose=False)
    assert "extend the table" not in str(told.value)


def test_a_table_that_ends_before_the_solution_is_told_to_grow():
    document = slab([250, 350], [10, 1])
    document["physics"]["heat"].update(prescribed_temperature={"left": "300 K", "right": "300 K"},
                                       heat_source_density="2e7 W/m^3")
    with pytest.raises(DocumentError, match="extend the table"):
        run(Document.from_dict(document), verbose=False)
