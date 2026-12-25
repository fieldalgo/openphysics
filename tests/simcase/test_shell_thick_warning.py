# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SHELL-THICK``: pressure on a thick curved shell."""
import math
import re

import numpy as np
import pytest

from simcase import Document, run


def shell(thickness, pressure="1 MPa", kind="shell3d", surface=None, **entry):
    surface = surface or {"type": "cylinder", "radius": "1 m", "closed": True}
    end = math.pi if surface["type"] == "cylinder" else 0.5
    start, stop = (0, 2) if surface["type"] == "cylinder" else (1.0, 2.0)
    held = {"left": ["clamped"], "right": ["clamped"]}
    return run(Document.from_dict({
        "openphysics": "0.3", "name": "s", "materials": {}, "mesh": {"subdivision_count": [8, 24]}, "results": {"mesh_check": False},
        "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": start, "xmax": stop, "ymin": -end, "ymax": end}},
        "physics": {"p": {"type": f"mechanics.{kind}", "surface": surface, "thickness": thickness, "youngs_modulus": "70 GPa",
                          "poisson_ratio": 0.3, "gauge_pressure": pressure, "held": held, **entry}}}), verbose=False)


def said(result):
    return [d.message for d in result.doc.diagnostics if d.code == "W-SHELL-THICK"]


@pytest.mark.parametrize("pressure, face, factor", [("1 MPa", "outer", 1.1), ("-1 MPa", "inner", 0.9)])
def test_the_face_and_its_factor(pressure, face, factor):
    (message,) = said(shell("0.2 m", pressure))
    assert f"not on the {face} face" in message and f"multiply the displacement by {factor:.3g}, but not the stresses" in message
    assert "too low" in message and "20 %" in message and "as a body" not in message


def test_a_sphere_has_the_square_and_a_very_thick_shell_is_a_body():
    (message,) = said(shell("0.5 m", "-1 MPa", surface={"type": "sphere", "radius": "1 m"}))
    assert f"{0.75**2:.3g} times as large" in message and "mechanics.elasticity3d" in message


def test_a_positive_pressure_pushes_inwards():
    result = shell("0.2 m")
    x, u = np.asarray(result.mesh.nodes), np.asarray(result.solved.displacement)[:len(result.mesh.nodes)]
    assert (x[:, 1:] * u[:, 1:]).sum(1).min() < 0 and abs((x[:, 1:] * u[:, 1:]).sum(1).max()) < 1e-3 * abs((x[:, 1:] * u[:, 1:]).sum(1).min())


def test_a_buckling_load_is_divided():
    (message,) = said(shell("0.12 m", kind="shell_buckling3d", mode_count=1, pressure_load="fixed_direction"))
    assert "divide the load factor by 1.06" in message


def test_a_thin_shell_and_one_without_pressure_say_nothing():
    assert not said(shell("0.09 m"))
    assert not said(shell("0.3 m", "0 Pa", traction=["0 Pa", "0 Pa", "-1 kPa"]))


@pytest.mark.parametrize("h", [0.15, 0.3])
def test_the_factor_is_that_of_a_long_tube_under_inner_pressure(h):
    """Lame's displacement of the middle surface in plane strain, against thin shell theory's with and without the factor."""
    nu, a, b = 0.3, 1 - h / 2, 1 + h / 2
    exact = a**2 * (1 + nu) / (b**2 - a**2) * ((1 - 2 * nu) + b**2)
    thin = (1 - nu**2) / h
    factor = float(re.search(r"displacement by ([0-9.]+)", said(shell(f"{h} m", "-1 MPa"))[0])[1])
    assert thin / exact - 1 > 0.05 and factor * thin == pytest.approx(exact, rel=0.05)
