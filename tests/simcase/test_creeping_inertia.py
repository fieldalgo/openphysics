# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CREEPING-INERTIA`` of ``flow.stokes2d`` and ``flow.stokes3d``.

The number and its limit were registered and tested against Navier-Stokes on 29 shapes before this code (simcase.creeping_inertia). Here: the
number against the kinetic energy of developed flow done by hand, documents on both sides of the limit, and every case that is not judged.
"""
import copy

import numpy as np
import pytest

from simcase import Document, creeping_inertia, run

MU = 1.002e-3
STILL2, STILL3, FREE2, FREE3 = ["0 m/s"] * 2, ["0 m/s"] * 3, ["0 Pa"] * 2, ["0 Pa"] * 3
#: the energy flux of a developed flow over that of a uniform one: between plates, in a pipe, in a square duct
PLATES, PIPE, SQUARE = 54 / 35, 2.0, 2.154


def plane(velocity, traction, rho=998.0, size="1 mm", domain=(30, 10), voids=(), dimension="2d", unit="mm", density=None, **more):
    """Water in a rectangle (mm, or the unit given) less the rectangles ``voids`` (x, y, w, h)."""
    component = {"dimension": dimension, "length_unit": unit, "background": {"material": "water"},
                 "domain": {"xmin": 0, "xmax": domain[0], "ymin": 0, "ymax": domain[1]},
                 "features": [{"name": f"v{k}", "type": "rect", "x": x, "y": y, "w": w, "h": h, "material": None} for k, (x, y, w, h) in enumerate(voids)],
                 **({"depth": None} if dimension == "2d" else {})}
    water = {"dynamic_viscosity": f"{MU} Pa s", "mass_density": density or f"{rho!r} kg/m^3"}
    return {"openphysics": "0.3", "name": "creeping", "geometry": {"version": 1, "components": {"c": component}},
            "materials": {"water": water}, "physics": {"f": {"type": "flow.stokes2d", "prescribed_velocity": velocity, "traction": traction, **more}},
            "mesh": {"element_size": size}, "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


def developed(speed):
    return {"profile": "fully_developed", "mean_velocity": [f"{speed!r} m/s", "0 m/s"]}


def speed_at(reynolds, width, rho=998.0):
    return reynolds * MU / (rho * width)


def step(reynolds, **more):
    """A channel of 5 mm that opens to 10 mm; D_h = 10 mm at the inlet."""
    return plane({"bottom": STILL2, "top": STILL2, "outer": STILL2, "left": developed(speed_at(reynolds, 0.010))}, {"right": FREE2}, domain=(60, 10),
                 voids=[(0, 0, 10, 5)], **more)


def solved(tree):
    return run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


def said(result):
    return [d for d in result.doc.diagnostics if d.code == "W-CREEPING-INERTIA"]


def check(result):
    return result.summary()["inertia_check"]


# ------------------------------------------------------------------------------------------------- the number

def test_the_first_order_is_the_energy_the_flow_gains():
    """Between two developed ends: alpha rho Q^3 / 2 (1 / A_out^2 - 1 / A_in^2) over the dissipation."""
    result = solved(step(10, size="0.7 mm"))
    q = 0.005 * speed_at(10, 0.010)
    gained = PLATES * 998.0 * q ** 3 / 2 * (1 / 0.010 ** 2 - 1 / 0.005 ** 2)
    assert check(result)["first_order"] == pytest.approx(abs(gained) / result.solved.viscous_dissipation_per_depth, rel=5e-3)


def test_a_given_pressure_brings_the_fluid_up_from_rest():
    """A straight channel, 30 by 10 mm, under 1 mPa: (alpha - 1) rho Q^3 / (2 A^2) over the dissipation, and the flow rate is what is off."""
    result = solved(plane({"bottom": STILL2, "top": STILL2}, {"left": ["1e-3 Pa", "0 Pa"], "right": FREE2}))
    q = abs(float(result.solved.volumetric_flow_rate_per_depth["left"]))
    found = check(result)
    assert found["quantity"] == "flow rate"
    assert found["first_order"] == pytest.approx((PLATES - 1) * 998.0 * q ** 3 / (2 * 0.010 ** 2) / result.solved.viscous_dissipation_per_depth, rel=5e-3)


def test_a_pipe_over_the_full_revolution():
    """Axisymmetric, uniform inlet: the energy grows from 1 to alpha = 2."""
    speed = speed_at(20, 0.010)
    tree = plane({"right": STILL2, "bottom": ["0 m/s", f"{speed!r} m/s"]}, {"top": FREE2}, domain=(5, 40), dimension="axisymmetric", size="0.5 mm")
    result = solved(tree)
    gained = (PIPE - 1) * 998.0 * speed ** 3 * np.pi * 0.005 ** 2 / 2
    assert check(result)["first_order"] == pytest.approx(gained / result.solved.viscous_dissipation, rel=0.03)      # its corner points keep the wall's 0


def test_the_unit_of_the_document_does_not_matter():
    first = check(solved(step(10)))
    tree = step(10, unit="m", size="0.001 m", density="0.998 g/cm^3")
    c = tree["geometry"]["components"]["c"]
    c["domain"] = {k: v / 1000 for k, v in c["domain"].items()}
    c["features"][0].update({k: c["features"][0][k] / 1000 for k in ("x", "y", "w", "h")})
    second = check(solved(tree))
    assert second["number"] == pytest.approx(first["number"], rel=1e-10) and second["exceeded"] is first["exceeded"] is True


# ------------------------------------------------------------------------------------------------- both sides of the limit

def test_a_step_speaks_at_ten_and_not_at_two():
    quiet, loud = solved(step(2)), solved(step(10))
    assert not said(quiet) and check(quiet)["judged"] and not check(quiet)["exceeded"]
    warning, = said(loud)
    assert warning.path == "physics.f" and "pressure drop" in warning.message and "flow.navier_stokes2d" in warning.message
    assert check(loud)["number"] > check(loud)["limit"] == creeping_inertia.LIMIT
    assert any("inertia, which creeping flow leaves out: " in line for line in "\n".join(loud.log).split("\n"))


def test_a_long_straight_channel_stays_silent():
    """Its stress-free end changes the creeping profile, which the number must not count: silent at 2000, where the real loss is the same."""
    tree = plane({"bottom": STILL2, "top": STILL2, "left": developed(speed_at(2000, 0.020))}, {"right": FREE2}, domain=(60, 10))
    result = solved(tree)
    assert check(result)["judged"] and check(result)["number"] < 1e-3 and not said(result)


def test_a_bend_is_judged_by_the_second_order():
    bend = plane({"outer": STILL2, "bottom": STILL2, "right": STILL2, "left": developed(speed_at(30, 0.010))}, {"top": FREE2}, domain=(20, 30),
                 voids=[(0, 5, 15, 25)], size="0.8 mm")
    found = check(solved(bend))
    assert found["second_order"] > creeping_inertia.LIMIT > 10 * found["first_order"]


def test_the_outlet_that_is_not_straight_is_counted():
    """A contraction right before the outlet: nothing is left out of the number there."""
    nozzle = plane({"bottom": STILL2, "top": STILL2, "outer": STILL2, "left": developed(speed_at(6, 0.020))}, {"right": FREE2}, domain=(30, 10),
                   voids=[(28, 0, 2, 2.5), (28, 7.5, 2, 2.5)], size="0.6 mm")
    assert check(solved(nozzle))["first_order"] > creeping_inertia.LIMIT


def test_accept_and_a_second_run():
    tree = step(10)
    tree["physics"]["f"]["accept"] = {"W-CREEPING-INERTIA": "a comparison"}
    doc = Document.from_dict(tree)
    for _ in range(2):
        assert [d.acknowledged for d in said(run(doc, verbose=False))] == ["a comparison"]


# ------------------------------------------------------------------------------------------------- 3D

def duct3d(velocity, traction, length=20.0, size=2.5, features=None, domain=None):
    layers = [{"name": "s", "type": "layers", "z0": 0, "layers": [{"name": "f", "thickness": length, "material": "water"}]}]
    return {"openphysics": "0.3", "name": "creeping", "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm", "background": {"material": None}, "features": features or layers,
                "domain": domain or {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": length}}}},
            "materials": {"water": {"dynamic_viscosity": f"{MU} Pa s", "mass_density": "998 kg/m^3"}},
            "physics": {"f": {"type": "flow.stokes3d", "prescribed_velocity": velocity, "traction": traction}},
            "mesh": {"element_size": f"{size} mm"}, "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


def test_a_square_duct_under_a_given_pressure():
    result = solved(duct3d({w: STILL3 for w in ("left", "right", "bottom", "top")}, {"z0": ["0 Pa", "0 Pa", "5e-3 Pa"], "z1": FREE3}))
    q = abs(result.volumetric_flow_rate["z0"])
    gained = (SQUARE - 1) * 998.0 * q ** 3 / (2 * (0.010 ** 2) ** 2)
    found = check(result)
    assert found["quantity"] == "flow rate" and found["first_order"] == pytest.approx(gained / result.solved.viscous_dissipation, rel=0.05)
    assert said(result) and "flow.navier_stokes3d" in said(result)[0].message


def test_a_round_pipe_is_straight_before_its_outlet():
    """The flat faces of a round wall lean by some degrees; its points are on one circle, and the end is left out as in a duct.

    The same pipe made a cone, 1 % narrower per radius towards the outlet, is not straight, and nothing is left out."""
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    seen = []
    drawn = [{"name": "pipe", "id": "pipe", "type": "cylinder", "cx": 0, "cy": 0, "r": 5, "zmin": 0, "zmax": 20, "material": "water"}]
    tree = duct3d({"pipe.side": STILL3, "pipe.bottom": ["0 m/s", "0 m/s", "1 mm/s"]}, {"pipe.top": FREE3}, features=drawn,
                  domain={"xmin": -10, "xmax": 10, "ymin": -10, "ymax": 10, "zmin": 0, "zmax": 20})
    original = creeping_inertia._near_end
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(creeping_inertia, "_near_end", lambda *a: seen.append(a) or original(*a))
        assert check(solved(tree))["judged"]
    (nodes, cells, walls, outlet), = seen
    assert original(nodes, cells, walls, outlet) is not None
    cone = nodes.copy()
    cone[:, :2] *= 1 - 0.01 * nodes[:, 2:] / np.abs(nodes[:, 0]).max()
    assert original(cone, cells, walls, outlet) is None


# ------------------------------------------------------------------------------------------------- what is not judged

def fast(**changed):
    """A channel at a Reynolds number of 300, which would speak, with one thing changed."""
    velocity = {"bottom": STILL2, "top": STILL2, "left": [f"{speed_at(300, 0.020)!r} m/s", "0 m/s"], **changed.pop("velocity", {})}
    for name in [n for n, v in velocity.items() if v is None]:
        del velocity[name]
    return plane(velocity, changed.pop("traction", {"right": FREE2}), **changed)


def no_density():
    tree = fast()
    del tree["materials"]["water"]["mass_density"]
    return tree


def two_fluids():
    tree = fast()
    tree["materials"]["oil"] = {"dynamic_viscosity": "0.1 Pa s", "mass_density": "900 kg/m^3"}
    tree["geometry"]["components"]["c"]["features"] = [{"name": "oil", "type": "rect", "x": 0, "y": 0, "w": 30, "h": 5, "material": "oil"}]
    return tree


LID = {"left": STILL2, "right": STILL2, "bottom": STILL2, "top": ["0.03 m/s", "0 m/s"]}
NOT_JUDGED = {
    "no density": (no_density, "no mass_density"),
    "two fluids": (two_fluids, "more than one fluid"),
    "a body force": (lambda: fast(body_force_density=["1 N/m^3", "0 N/m^3"]), "a body force"),
    "a driven lid": (lambda: plane(LID, {}), "1 opening(s)"),
    "a moving wall": (lambda: fast(velocity={"top": ["0.01 m/s", "0 m/s"]}), "opening"),
    "a side left open": (lambda: fast(velocity={"top": None}), "opening"),
    "two outlets": (lambda: fast(velocity={"right": STILL2, "outer": STILL2, "top": None, "bottom": None}, traction={"top": FREE2, "bottom": FREE2},
                                 voids=[(0, 0, 20, 3), (0, 7, 20, 3)]), "3 opening(s)"),
}


@pytest.mark.parametrize("name", list(NOT_JUDGED))
def test_what_is_not_judged_says_why(name):
    make, reason = NOT_JUDGED[name]
    result = solved(make())
    found = check(result)
    assert found["judged"] is False and reason in found["reason"] and set(found) == {"judged", "reason"}, found
    assert not said(result)
    assert any("inertia, which creeping flow leaves out: not judged (" in line for line in "\n".join(result.log).split("\n"))


def test_inertia_is_not_checked_where_it_is_solved():
    tree = step(2)
    tree["physics"]["f"]["type"] = "flow.navier_stokes2d"
    assert "inertia_check" not in solved(tree).summary()


@pytest.mark.parametrize("make", [lambda: step(10), lambda: duct3d({w: STILL3 for w in ("left", "right", "bottom", "top")},
                                                                  {"z0": ["0 Pa", "0 Pa", "5e-3 Pa"], "z1": FREE3}, size=5)], ids=["2D", "3D"])
def test_a_check_that_fails_does_not_cost_the_result(make, monkeypatch):
    whole = solved(make())
    monkeypatch.setattr(creeping_inertia, "judge", lambda *a, **k: 1 / 0)
    result = solved(make())
    for name, values in whole.arrays().items():
        assert np.array_equal(values, result.arrays()[name]), name
    assert check(result) == {"judged": False, "reason": "the check failed, ZeroDivisionError: division by zero"} and not said(result)
