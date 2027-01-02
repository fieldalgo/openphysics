# Copyright 2027 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steep temperature tables of the transient heat documents: the second try of the steady solves, and
``W-CONDUCTIVITY-RESOLUTION`` on the last stored time.

The bar is that of ``test_conductivity_resolution.py``: 10 mm, k changing within a few kelvin, the hot end at 400 K
(2D: a wall stepped up from the 300 K start; 3D: the flux that holds it there at steady state), 300 K at the cold end.
The registered judged cases are run outside the test suite (docs/packages/simcase/thermal_conductivity_table.md)."""
import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, DocumentError, run  # noqa: E402
from simcase.conductivity_resolution import CODE  # noqa: E402


def integral(temperatures, conductivities, low=300.0, high=400.0):
    t = np.linspace(low, high, 100001)
    k = np.interp(t, temperatures, conductivities)
    return float(np.sum(0.5 * (k[1:] + k[:-1]) * np.diff(t)))


def bar(temperatures, conductivities, dimension=2, size="1 mm", steps=20, end=200.0):
    table = {"model": "temperature_table", "temperature": {"unit": "K", "values": temperatures},
             "values": {"unit": "W/(m K)", "values": conductivities}}
    times = list(np.linspace(0.0, end, steps + 1))
    if dimension == 2:
        component = {"dimension": "2d", "length_unit": "mm", "depth": None, "background": {"material": "bar"},
                     "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 4},
                     "features": [{"name": "bar", "type": "rect", "x": 0, "y": 0, "w": 10, "h": 4, "material": "bar"}]}
        physics = {"type": "thermal.transient2d", "initial_temperature": "300 K",
                   "prescribed_temperature": {"left": {"unit": "K", "values": [300.0] + [400.0] * steps},
                                              "right": "300 K"}}
    else:
        component = {"dimension": "3d", "length_unit": "mm", "background": {"material": None},
                     "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 4, "zmin": 0, "zmax": 10},
                     "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
                         {"name": "bar", "thickness": 10, "material": "bar"}]}]}
        flux = integral(temperatures, conductivities) / 0.01
        physics = {"type": "thermal.transient3d", "initial_temperature": "300 K",
                   "prescribed_temperature": {"z1": "300 K"}, "inward_heat_flux": {"z0": f"{flux!r} W/m^2"}}
    return {"openphysics": "0.3", "name": "steep", "geometry": {"version": 1, "components": {"c": component}},
            "materials": {"bar": {"thermal_conductivity": table, "volumetric_heat_capacity": "1e5 J/(m^3 K)"}},
            "physics": {"heat": physics}, "mesh": {"element_size": size},
            "study": {"type": "transient", "time": {"unit": "s", "values": times}},
            "results": {"save_fields": False, "plots": False}}


def warned(result):
    return [d["path"] for d in result.summary()["diagnostics"] if d["code"] == CODE]


def test_a_2d_transient_bar_the_elements_cannot_follow_warns():
    # k falls from 47 to 1 W/(m K) within 353-357 K: at 1 mm the heat rate at steady state is about 43 % low
    temperatures, conductivities = [250.0, 353.0, 357.0, 450.0], [1.0, 1.0, 47.0, 47.0]
    result = run(Document.from_dict(bar(temperatures, conductivities)), verbose=False)
    given = np.asarray(result.reaction_heat_rate_per_depth)[-1]
    off = given[given > 0].sum() / (integral(temperatures, conductivities) / 0.01 * 0.004) - 1
    assert off < -0.3
    assert warned(result) == ["materials.bar.thermal_conductivity"]


def test_a_2d_transient_bar_the_elements_follow_is_silent():
    temperatures, conductivities = [250.0, 300.0, 400.0, 450.0], [10.0, 10.0, 20.0, 20.0]
    result = run(Document.from_dict(bar(temperatures, conductivities)), verbose=False)
    assert warned(result) == []


def test_a_3d_transient_bar_solves_by_the_second_try_and_warns():
    # refused on the first try (a Newton step leaves the table); the second try solves, about 7 % off, and warns
    temperatures, conductivities = [250.0, 340.0, 350.0, 450.0], [1.0, 1.0, 60.0, 60.0]
    result = run(Document.from_dict(bar(temperatures, conductivities, dimension=3, size="1 mm", steps=40, end=400.0)),
                 verbose=False)
    T = np.asarray(result.temperature)[-1]
    z = np.asarray(result.mesh.nodes)[:, 2]
    assert 400.0 < float(T[z < 1e-12].mean()) < 450.0
    assert warned(result) == ["materials.bar.thermal_conductivity"]


def test_a_2d_transient_bar_too_steep_for_the_elements_is_not_told_to_extend_the_table():
    temperatures, conductivities = [250.0, 353.0, 357.0, 450.0], [1.0, 1.0, 47.0, 47.0]
    with pytest.raises(DocumentError) as refused:
        run(Document.from_dict(bar(temperatures, conductivities, size="0.5 mm")), verbose=False)
    assert "changes too steeply with the temperature" in str(refused.value)
    assert "extend the table" not in str(refused.value)


def steady_bar(temperatures, conductivities, size):
    document = bar(temperatures, conductivities, size=size)
    physics = document["physics"]["heat"]
    physics.update(type="thermal.steady2d", prescribed_temperature={"left": "400 K", "right": "300 K"})
    del physics["initial_temperature"]
    del document["materials"]["bar"]["volumetric_heat_capacity"]
    document["study"] = {"type": "single"}
    return document


def test_a_newton_step_that_leaves_a_table_holding_the_whole_solution_is_not_told_to_extend_it():
    # 300-400 K walls only, the table 250-450 K: the exact solution cannot reach its end, though an iterate does
    temperatures = [250.0, 355.3537348108356, 366.4300397518286, 450.0]
    conductivities = [255.48610142671228, 255.48610142671228, 1.0, 1.0]
    with pytest.raises(DocumentError) as refused:
        run(Document.from_dict(steady_bar(temperatures, conductivities, "0.25 mm")), verbose=False)
    assert refused.value.path == "physics.heat"
    assert "changes too steeply with the temperature" in str(refused.value)
    assert "between the given temperatures, 300 to 400 K" in str(refused.value)
    assert "extend the table" not in str(refused.value)


@pytest.mark.parametrize("dimension", [2, 3])
def test_a_solution_beyond_the_table_is_still_told_to_extend_it(dimension):
    # the table ends at 380 K; 2D: a wall held at 400 K, 3D: a flux that raises the hot end to 400 K
    temperatures, conductivities = [250.0, 330.0, 340.0, 380.0], [1.0, 1.0, 10.0, 10.0]
    size = "1 mm" if dimension == 2 else "2 mm"
    with pytest.raises(DocumentError) as refused:
        run(Document.from_dict(bar(temperatures, conductivities, dimension=dimension, size=size)), verbose=False)
    assert refused.value.path == "materials.bar.thermal_conductivity"
    assert "extend the table" in str(refused.value)


def test_the_kinds_that_share_the_3d_heat_stage_refuse_a_table_by_name():
    # mechanics.transient_thermoelastic3d and the multiphysics transient chains call the same heat stage; neither
    # takes a temperature table of thermal_conductivity, so neither reaches the second try or the warning
    import transient_chain3d_cases as chains
    temperatures, conductivities = [250.0, 340.0, 350.0, 450.0], [1.0, 1.0, 60.0, 60.0]
    table = bar(temperatures, conductivities, dimension=3)["materials"]["bar"]["thermal_conductivity"]
    stressed = bar(temperatures, conductivities, dimension=3, size="2 mm", steps=4)
    physics = stressed["physics"]["heat"]
    physics.update(type="mechanics.transient_thermoelastic3d", stress_free_temperature="300 K",
                   supports={"z1": "roller", "left": "roller", "bottom": "roller"})
    stressed["materials"]["bar"].update(youngs_modulus="200 GPa", poisson_ratio=0.3,
                                        linear_expansion_coefficient="12 ppm/K")
    chain = chains.chain([0.0, 1.0, 2.0])
    material = next(m for m, spec in chain["materials"].items() if "thermal_conductivity" in spec)
    chain["materials"][material]["thermal_conductivity"] = table
    for document, material in ((stressed, "bar"), (chain, material)):
        with pytest.raises(DocumentError) as refused:
            run(Document.from_dict(document), verbose=False)
        assert refused.value.code == "E-CONTRACT"
        assert refused.value.path == f"materials.{material}.thermal_conductivity"


def test_the_steep_words_are_galerkins():
    from galerkin._heat_newton import TOO_STEEP
    from simcase import thermal_conductivity_table
    assert thermal_conductivity_table.TOO_STEEP == TOO_STEEP


def test_a_radiating_surrounding_hotter_than_the_table_gives_no_bound():
    # an enclosure opening onto 2000 K: the given temperatures do not bound the solution inside the table, so neither the
    # words the kind would pass to the refusal nor the refusal itself may claim that they do
    from simcase.thermal_conductivity_table import _inside_every_table, bound_words
    temperatures = [250.0, 355.3537348108356, 366.4300397518286, 450.0]
    conductivities = [255.48610142671228, 255.48610142671228, 1.0, 1.0]
    document = steady_bar(temperatures, conductivities, "0.25 mm")
    document["physics"]["heat"]["enclosure_radiation"] = {"top": {"emissivity": 0.9, "ambient_temperature": "2000 K"}}
    words = bound_words(Document.from_dict(document), "heat", "thermal.steady2d")
    assert words["bound"] == (300.0, 2000.0)
    assert not _inside_every_table(words["bound"], Document.from_dict(document).si["materials"], {"bar": "bar"})
    with pytest.raises(DocumentError) as refused:
        run(Document.from_dict(document), verbose=False)
    assert "between the given temperatures" not in str(refused.value)
    assert "the table's range is not the cause" not in str(refused.value)


def test_a_linear_initial_temperature_or_an_unknown_key_gives_no_bound():
    from simcase.thermal_conductivity_table import document_bound
    document = bar([250.0, 340.0, 350.0, 450.0], [1.0, 1.0, 10.0, 10.0])
    physics = Document.from_dict(document).si["physics"]["heat"]
    assert document_bound(physics) == (300.0, 400.0)
    linear = dict(physics, initial_temperature={"reference_temperature": 300.0, "temperature_gradient": [400.0, 350.0]})
    assert document_bound(linear) is None
    assert document_bound(dict(physics, a_key_added_later={"left": 1.0})) is None
    hot = dict(physics, enclosure_radiation={"hole": {"emissivity": 0.9, "ambient_temperature": 2000.0}})
    assert document_bound(hot) == (300.0, 2000.0)
