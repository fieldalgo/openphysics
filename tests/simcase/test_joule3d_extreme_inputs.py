"""joule.steady3d and joule.transient3d on extreme inputs: every entry of a fixed list ends solved or in a coded
refusal with a path, raises nothing else, and emits no Python warning (warnings are turned into errors).

The list was fixed before the code that makes it pass (2026-11-29):

A. The cases a review found reaching the user uncoded: a heat capacity of 1e-300, a potential of 1e300 V (both
   kinds), and one interval of 1e300 s (with a temperature-dependent conductivity, and with a fixed temperature).
B. 1e+300 and 1e-300 on every numeric leaf of the physics, materials and study blocks, one at a time, units kept,
   on a transient bar carrying every leaf (with the conductivity model and with a constant), and on a steady bar;
   and the study times stretched to 1e+300 or shrunk by 1e-300. mesh.element_size at 1e-300 is in D.
C. (slow) Three-layer stacks at h = 0.8, 0.5 and 0.4 mm and a two-layer rod in both orientations, each poor
   conductor at 10^-e S/m for e = 1 ... 23, through both kinds.
D. Two cases a review found leaving these kinds uncoded through shared code (a KeyError from a void via's side
   faces, a MeshSizeLimitError at an element size of 1e-300 m), each closed by its owner; one test per case and
   kind keeps them coded.
"""

import copy
import json
import re
import sys
import warnings
from pathlib import Path

import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, DocumentError, run  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import test_joule_steady3d as steady  # noqa: E402
import test_joule_transient3d as transient  # noqa: E402


def _ends_coded_or_solved(data):
    """'solved', or (code, path) of the refusal; any other exception or warning fails the test."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        try:
            run(Document.from_dict(data), verbose=False)
        except DocumentError as err:
            assert err.code and err.path, (err.code, err.path, str(err))
            return err.code, err.path
    return "solved"


def _bar_constant(times):
    data = transient.bar(len(times) - 1, sigma="10 S/m")
    data["study"]["time"]["values"] = list(times)
    return data


def _case_a(name):
    if name == "transient C 1e-300":
        data = _bar_constant([0, 1, 2])
        data["materials"]["rod"]["volumetric_heat_capacity"] = "1e-300 J/(m^3 K)"
    elif name == "transient z0 1e300 V":
        data = _bar_constant([0, 1, 2])
        data["physics"]["joule"]["prescribed_electric_potential"]["z0"] = "1e300 V"
    elif name == "transient sigma(T) over 1e300 s":
        data = transient.bar(1)
        data["study"]["time"]["values"] = [0, 1e300]
    elif name == "transient over 1e300 s, z1 held":
        data = _bar_constant([0, 1e300])
        data["physics"]["joule"]["prescribed_temperature"] = {"z1": "300 K"}
    else:
        data = steady.bar(0.02)
        data["physics"]["joule"]["prescribed_electric_potential"]["z0"] = "1e300 V"
    return data


@pytest.mark.parametrize("name", ["transient C 1e-300", "transient z0 1e300 V", "transient sigma(T) over 1e300 s",
                                  "transient over 1e300 s, z1 held", "steady z0 1e300 V"])
def test_a_the_review_cases(name):
    _ends_coded_or_solved(_case_a(name))


def _transient_base(model):
    data = transient.bar(4) if model else transient.bar(4, sigma="10 S/m")
    p = data["physics"]["joule"]
    p["prescribed_temperature"] = {"z0": "300 K"}
    p["convection"] = {"top": {"heat_transfer_coefficient": "20 W/(m^2 K)", "ambient_temperature": "300 K"}}
    p["inward_heat_flux"] = {"left": "100 W/m^2"}
    p["electric_potential_window"] = ["0 s", "1 s"]
    p["iteration"].update({"relaxation_factor": 1.0, "iteration_limit": 50})
    return data


def _steady_base():
    data = steady.bar(0.02)
    data["physics"]["joule"]["inward_heat_flux"] = {"left": "100 W/m^2"}
    return data


BASES = {"transient sigma(T)": lambda: _transient_base(True), "transient constant": lambda: _transient_base(False),
         "steady": _steady_base}
LEAVES = {
    "potential z0": ("physics", "joule", "prescribed_electric_potential", "z0"),
    "potential z1": ("physics", "joule", "prescribed_electric_potential", "z1"),
    "conductivity": ("materials", "rod", "electrical_conductivity"),
    "model reference_conductivity": ("materials", "rod", "electrical_conductivity", "reference_conductivity"),
    "model reference_temperature": ("materials", "rod", "electrical_conductivity", "reference_temperature"),
    "model coefficient": ("materials", "rod", "electrical_conductivity", "resistivity_temperature_coefficient"),
    "model valid low": ("materials", "rod", "electrical_conductivity", "valid", "temperature", 0),
    "model valid high": ("materials", "rod", "electrical_conductivity", "valid", "temperature", 1),
    "thermal_conductivity": ("materials", "rod", "thermal_conductivity"),
    "volumetric_heat_capacity": ("materials", "rod", "volumetric_heat_capacity"),
    "initial_temperature": ("physics", "joule", "initial_temperature"),
    "prescribed_temperature": ("physics", "joule", "prescribed_temperature", "z0"),
    "heat_transfer_coefficient": ("physics", "joule", "convection", "top", "heat_transfer_coefficient"),
    "ambient_temperature": ("physics", "joule", "convection", "top", "ambient_temperature"),
    "inward_heat_flux": ("physics", "joule", "inward_heat_flux", "left"),
    "window on": ("physics", "joule", "electric_potential_window", 0),
    "window off": ("physics", "joule", "electric_potential_window", 1),
    "temperature_tolerance": ("physics", "joule", "iteration", "temperature_tolerance"),
    "relative_tolerance": ("physics", "joule", "iteration", "relative_tolerance"),
    "relaxation_factor": ("physics", "joule", "iteration", "relaxation_factor"),
    "iteration_limit": ("physics", "joule", "iteration", "iteration_limit"),
}


def _holder(data, path):
    node = data
    for key in path[:-1]:
        node = node[key]
    return node


def _present(data, path):
    try:
        return not isinstance(_holder(data, path)[path[-1]], dict)
    except (KeyError, IndexError, TypeError):
        return False


def _with(value, x):
    """The leaf with its number replaced by x and its unit kept; a whole-number count gets 10**300 or 0."""
    if isinstance(value, bool):
        return value
    if isinstance(value, int):
        return 10 ** 300 if x > 1 else 0
    if isinstance(value, str):
        found = re.match(r"\s*[-+0-9.eE]+(.*)$", value)
        return f"{x!r}{found.group(1)}" if found else value
    return x


B_CASES = [(base, leaf, x) for base, make in BASES.items() for leaf, path in LEAVES.items() if _present(make(), path)
           for x in (1e300, 1e-300)]


@pytest.mark.parametrize("base, leaf, x", B_CASES, ids=[f"{b}-{leaf}-{x:g}" for b, leaf, x in B_CASES])
def test_b_every_numeric_leaf_at_both_ends_of_a_double(base, leaf, x):
    data = BASES[base]()
    holder = _holder(data, LEAVES[leaf])
    holder[LEAVES[leaf][-1]] = _with(holder[LEAVES[leaf][-1]], x)
    _ends_coded_or_solved(data)


@pytest.mark.parametrize("base", ["transient sigma(T)", "transient constant"])
@pytest.mark.parametrize("stretch", ["last time 1e300", "times x 1e300", "times x 1e-300"])
def test_b_the_study_times_stretched_and_shrunk(base, stretch):
    data = BASES[base]()
    values = list(data["study"]["time"]["values"])
    if stretch == "last time 1e300":
        values[-1] = 1e300
    else:
        scale = 1e300 if stretch == "times x 1e300" else 1e-300
        values = [t * scale for t in values]
        data["physics"]["joule"]["electric_potential_window"] = [f"{values[0]!r} s", f"{values[2]!r} s"]
    data["study"]["time"]["values"] = values
    _ends_coded_or_solved(data)


def _layers(layers, side, h, unit, kind):
    total = sum(t for _, t, _ in layers)
    materials = {n: {"electrical_conductivity": f"{s!r} S/m", "thermal_conductivity": "1 W/(m K)"} for n, _, s in layers}
    physics = {"type": kind, "prescribed_electric_potential": {"z0": "1 V", "z1": "0 V"},
               "prescribed_temperature": {"z0": "300 K"}}
    data = {"openphysics": "0.3", "name": "Insulator sweep",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": unit,
                "domain": {"xmin": 0, "xmax": side, "ymin": 0, "ymax": side, "zmin": 0, "zmax": total},
                "background": {"material": None},
                "features": [{"name": "stack", "type": "layers", "z0": 0,
                              "layers": [{"name": n, "thickness": t, "material": n} for n, t, _ in layers]}]}}},
            "materials": materials, "physics": {"j": physics}, "mesh": {"element_size": f"{h} {unit}"}}
    if kind == "joule.transient3d":
        for material in materials.values():
            material["volumetric_heat_capacity"] = "1e6 J/(m^3 K)"
        physics["initial_temperature"] = "300 K"
        physics["iteration"] = {"temperature_tolerance": "1e-10 K"}
        data["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1]}}
    return data


GEOMETRIES = {
    **{f"stack h {h} mm": (lambda c, kind, h=h: _layers([("lower", 1.0, 1.0), ("core", 0.5, c), ("upper", 1.0, 0.5)],
                                                         10, h, "mm", kind)) for h in (0.8, 0.5, 0.4)},
    "rod, oxide at z0": lambda c, kind: _layers([("oxide", 0.1, c), ("rod", 0.1, 10.0)], 0.05, 0.025, "m", kind),
    "rod, oxide at z1": lambda c, kind: _layers([("rod", 0.1, 10.0), ("oxide", 0.1, c)], 0.05, 0.025, "m", kind),
}


@pytest.mark.slow
@pytest.mark.parametrize("kind", ["joule.steady3d", "joule.transient3d"])
@pytest.mark.parametrize("geometry", list(GEOMETRIES))
def test_c_a_poor_conductor_at_every_ratio_to_1e23(kind, geometry):
    """The 230 runs take about 85 s (2026-11-29); every one solved or refused coded before this test existed."""
    for e in range(1, 24):
        _ends_coded_or_solved(GEOMETRIES[geometry](10.0 ** -e, kind))


def _via_void(kind):
    """The studio's via-slab card with the via a void and the fixed potentials on its faces."""
    import simcase
    data = json.loads((Path(simcase.__file__).parent / "studio/static/model3d-via-slab-3d.json").read_text())
    data["mesh"]["element_size"] = "0.2 m"
    data["geometry"]["components"]["c"]["features"][0]["material"] = None
    data["materials"]["slab"].update(electrical_conductivity="1 S/m")
    physics = {"type": kind, "prescribed_electric_potential": {"via.bottom": "1 V", "via.top": "0 V"},
               "prescribed_temperature": {"z0": "300 K"}}
    if kind == "joule.transient3d":
        data["materials"]["slab"]["volumetric_heat_capacity"] = "1e6 J/(m^3 K)"
        physics.update(initial_temperature="300 K", iteration={"temperature_tolerance": "1e-9 K"})
        data["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1]}}
    data["physics"] = {"j": physics}
    return data


def _tiny_element(kind):
    data = _bar_constant([0, 1, 2]) if kind == "joule.transient3d" else steady.bar(0.02)
    data["mesh"]["element_size"] = "1e-300 m"
    return data


@pytest.mark.parametrize("kind", ["joule.steady3d", "joule.transient3d"])
@pytest.mark.parametrize("case, expected", [
    ("void via", ("E-SELECTION-UNKNOWN", "physics.j.prescribed_electric_potential.via.bottom")),
    ("element size 1e-300 m", ("E-DOMAIN", "mesh.element_size"))])
def test_d_the_cases_closed_by_their_owners_stay_coded(kind, case, expected):
    """Before: KeyError 'via_side' from the builder's side faces, and MeshSizeLimitError from the mesher."""
    data = _via_void(kind) if case == "void via" else _tiny_element(kind)
    assert _ends_coded_or_solved(data) == expected
