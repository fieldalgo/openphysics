# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-P1-LOCKING`` and ``W-P2-THIN-PLATE`` in the other 3D structure kinds (registered 2026-12-23, M0, M4).

A cantilever five thicknesses long on two elements warns once, before its solve; the same document held on its base
does not; ``accept`` acknowledges it; and the warning changes no array. mechanics.elasticity3d and mechanics.modes3d
are in test_mechanics3d_p1_locking.py, the rule itself in tests/galerkin/test_slender_solid3d.py.
"""
import copy
import warnings

import numpy as np
import pytest

from simcase import Document, mesh3d_locking, run

P1, P2 = "W-P1-LOCKING", "W-P2-THIN-PLATE"
STEEL = {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}
DENSE = {**STEEL, "mass_density": "7850 kg/m^3"}
HEATED = {**STEEL, "thermal_conductivity": "50 W/(m K)", "linear_expansion_coefficient": "12 ppm/K"}
PUSH = {"traction": {"z1": ["0 Pa", "0 Pa", "-1 kPa"]}}
HEAT = {"stress_free_temperature": "300 K", "prescribed_temperature": {"z0": "320 K", "z1": "310 K"}}


def values(unit, *numbers):
    return {"unit": unit, "values": list(numbers)}


TIMES = {"type": "transient", "time": values("s", 0.0, 1.0, 2.0)}


def kinds():
    """name -> (physics keys, material, study)."""
    spectrum = {"modal_damping_ratio": 0.05, "frequency": values("Hz", 1.0, 1e6),
                "spectral_acceleration": values("m/s^2", 10.0, 10.0)}
    shake = {"mode_count": 2, "excitation_direction": [0, 0, 1]}
    return {
        "transient_thermoelastic3d": ({"stress_free_temperature": "300 K", "initial_temperature": "310 K",
                                       "prescribed_temperature": {"z0": "310 K", "z1": "310 K"}},
                                      {**HEATED, "volumetric_heat_capacity": "3.6e6 J/(m^3 K)"}, TIMES),
        "hygrothermal3d": ({"initial_relative_humidity": 0.2, "prescribed_relative_humidity": {"z1": 0.8}},
                           {**STEEL, "diffusion_coefficient": "1e-9 m^2/s", "saturated_moisture_concentration": "10 kg/m^3",
                            "hygroscopic_expansion_coefficient": "1e-4 m^3/kg"}, TIMES),
        "buckling3d": ({"body_force_density": ["-1e8 N/m^3", "0 N/m^3", "0 N/m^3"], "mode_count": 1}, STEEL, None),
        "prestressed_modes3d": ({"body_force_density": ["1e6 N/m^3", "0 N/m^3", "0 N/m^3"], "mode_count": 1,
                                 "element_order": 1}, DENSE, None),
        "rotating_modes3d": ({"rotation_axis": [1, 0, 0], "position": values("mm", 2.5, 0.5, 0.5), "mode_count": 1,
                              "angular_velocity": values("rad/s", 0.0, 10.0), "critical_speed_count": 0,
                              "mode_shape_speed": "10 rad/s", "element_order": 1}, DENSE, None),
        "harmonic3d": ({**PUSH, "frequency": "100 Hz"}, DENSE, None),
        "transient3d": (PUSH, DENSE, TIMES),
        "response_spectrum3d": ({**shake, "design_spectrum": spectrum, "combination": "srss"}, DENSE, None),
        "random_vibration3d": ({**shake, "frequency": values("Hz", 10.0, 1e6), "modal_damping_ratio": 0.05,
                                "base_acceleration_spectral_density": values("m^2/s^3", 1.0, 1.0)}, DENSE, None),
        "topology3d": ({**PUSH, "volume_fraction": 0.5, "filter_radius": "0.8 mm", "iteration_limit": 2}, STEEL, None)}


#: at element_order 1 these warn before the solve; mechanics.prestressed_modes3d is judged by its own modes instead
#: (galerkin's LockingWarning), as mechanics.modes3d is
FIRST_ORDER = [kind for kind in kinds() if kind != "prestressed_modes3d"]


def document(kind, *, dims=(5, 1, 1), size=0.5, support=None, **more):
    physics, material, study = kinds()[kind]
    L, W, t = dims
    out = {"openphysics": "0.3", "name": kind, "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": 0, "xmax": L, "ymin": 0, "ymax": W, "zmin": 0, "zmax": t}, "background": {"material": None},
        "features": [{"name": "bar", "type": "layers", "z0": 0,
                      "layers": [{"name": "bar", "thickness": t, "material": "steel"}]}]}}},
        "materials": {"steel": material},
        "physics": {"s": {"type": f"mechanics.{kind}", "supports": support or {"left": "fixed"}, **physics, **more}},
        "mesh": {"element_size": f"{size} mm"}}
    if study:
        out["study"] = study
    return out


def solve(data):
    with warnings.catch_warnings(record=True) as python:
        warnings.simplefilter("always")
        result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    # the document's diagnostic is the only one; the engine's own LockingWarning, of the solution, is recorded and given again
    assert not [w for w in python if "tetrahedra" in str(w.message) and w.category.__name__ != "LockingWarning"]
    return result


def found(result):
    """What the check of the mesh said, with the solution's estimate in the same warning where the kind has one
    (test_dynamic_locking_diagnostic.py). An estimate alone has the same code and other words (test_stiff_cells_diagnostic.py)."""
    return [d for d in result.doc.diagnostics if d.code in (P1, P2) and d.path == "mesh.element_size"
            and "thick along" in d.message and "strain jumps" not in d.message]


@pytest.mark.parametrize("kind", FIRST_ORDER)
def test_every_kind_warns_once_and_the_warning_changes_no_array(kind, monkeypatch):
    warned = solve(document(kind))
    only, = found(warned)
    assert (only.code, only.path, only.acknowledged) == (P1, "mesh.element_size", None)
    assert ("This is about the starting shape" in only.message) == (kind == "topology3d")
    accepted, = found(solve(document(kind, accept={P1: "checked by hand"})))
    assert accepted.acknowledged == "checked by hand"
    monkeypatch.setattr(mesh3d_locking, "warn", lambda *args, **more: None)
    monkeypatch.setattr("galerkin.slender_solid3d.slender_solids", lambda *args, **more: [])
    plain = solve(document(kind))
    assert not found(plain)
    a, b = warned.arrays(), plain.arrays()
    assert list(a) == list(b) and all(np.array_equal(a[k], b[k]) for k in a)


@pytest.mark.parametrize("kind", FIRST_ORDER)
def test_a_body_held_on_its_base_does_not_warn(kind):
    # on two elements this short body buckles at 3.17e6 times its load, beyond Young's modulus (1.81e6), and is refused;
    # on four it does at 1.05e6
    size = 0.25 if kind == "buckling3d" else 0.5
    assert found(solve(document(kind, support={"z0": "fixed"}, size=size))) == []


@pytest.mark.parametrize("kind", ["buckling3d", "prestressed_modes3d", "rotating_modes3d"])
def test_ten_node_plates_warn_on_long_elements_only(kind):
    sides = {k: "fixed" for k in ("left", "right", "bottom", "top")}
    plate = dict(dims=(24, 24, 0.5), support=sides, element_order=2)
    coarse, = found(solve(document(kind, size=6, **plate)))
    assert coarse.code == P2 and "mechanics.shell3d" in coarse.message
    assert found(solve(document(kind, size=2, **plate))) == []
    assert found(solve(document(kind, size=0.5, element_order=2))) == []        # the cantilever at order 2
