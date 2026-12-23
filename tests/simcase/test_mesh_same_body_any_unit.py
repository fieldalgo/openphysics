# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A body has one 3D mesh, whatever length unit its document is written in, bit for bit.

Lengths are read as whole picometres and become metres once, just before meshing. A coarse mesh of a symmetric body
is sensitive to the last digit of its coordinates (which diagonal a face gets), so a length that reached the mesher
through a unit's own factor would give another mesh and, on a coarse one, an answer a percent away. Criteria
registered before this test was written; the 1e-2 of the last test was set knowing the measured 2.1e-3.
"""
import copy
from fractions import Fraction

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built here", allow_module_level=True)

from simcase import geometry_engine3d as engine  # noqa: E402
from simcase.runner import run  # noqa: E402
from simcase.schema import Document  # noqa: E402

#: how many of the unit make 1 mm
UNITS = {"mm": Fraction(1), "um": Fraction(1000), "nm": Fraction(10 ** 6), "cm": Fraction(1, 10), "m": Fraction(1, 1000)}
STEEL = {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "linear_expansion_coefficient": "12 ppm/K",
         "thermal_conductivity": "10 W/(m K)"}
RESIN = {**STEEL, "youngs_modulus": "20 GPa", "linear_expansion_coefficient": "30 ppm/K"}
LENGTHS = {"xmin", "xmax", "ymin", "ymax", "zmin", "zmax", "cx", "cy", "cz", "r", "z0", "thickness"}


def box(name, x, y, z, material):
    return {"name": name, "type": "box", "xmin": x[0], "xmax": x[1], "ymin": y[0], "ymax": y[1], "zmin": z[0],
            "zmax": z[1], "material": material}


#: route -> features of a 3 x 2 x 2 mm body
BODIES = {
    "boxes": [box("base", (0, 3), (0, 2), (0, 1.1), "steel"), box("ply", (0, 3), (0, 2), (1.1, 2), "resin")],
    "layers": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "a", "thickness": 1, "material": "steel"}, {"name": "b", "thickness": 1, "material": "resin"}]}],
    "cylinder": [{"name": "rod", "type": "cylinder", "cx": 1.5, "cy": 1, "r": .6, "zmin": 0, "zmax": 2,
                  "material": "steel"}],
    "sphere in a box": [box("block", (0, 3), (0, 2), (0, 2), "steel"),
                        {"name": "ball", "type": "sphere", "cx": 1.3, "cy": 1.1, "cz": .9, "r": .45, "material": "resin"}],
}


def written(body, unit, size=Fraction(4, 5), per_mm=None):
    """The document of ``body`` in ``unit``; ``per_mm`` 1 keeps the millimetre numbers, which makes another body."""
    factor = UNITS[unit] if per_mm is None else per_mm

    def number(value):
        q = Fraction(str(value)) * factor
        return int(q) if q.denominator == 1 else float(q)

    def scaled(item):
        if isinstance(item, dict):
            return {k: number(v) if k in LENGTHS else scaled(v) for k, v in item.items()}
        return [scaled(v) for v in item] if isinstance(item, list) else item
    component = {"dimension": "3d", "length_unit": unit,
                 "background": {"material": "steel" if body == "cylinder" else None},
                 "domain": scaled({"xmin": 0, "xmax": 3, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 2}),
                 "features": scaled(copy.deepcopy(BODIES[body]))}
    return {"openphysics": "0.3", "name": "body", "geometry": {"version": 1, "components": {"c": component}},
            "materials": {"steel": STEEL, "resin": RESIN} if body != "cylinder" else {"steel": STEEL},
            "physics": {"s": {"type": "mechanics.thermoelastic3d", "supports": {"z0": "fixed"},
                              "stress_free_temperature": "300 K",
                              "prescribed_temperature": {"z0": "320 K", "z1": "400 K"}}},
            "mesh": {"element_size": f"{number(float(size))} {unit}"}}


def solve(document):
    return run(Document.from_dict(document), verbose=False)


def fingerprint(result):
    mesh = result.mesh
    return ([np.asarray(a).tobytes() for a in (mesh.nodes, mesh.tets, mesh.regions, result.displacement)],
            {k: np.asarray(v).tobytes() for k, v in mesh.tagged_faces.items()})


@pytest.mark.parametrize("body", BODIES)
def test_one_body_has_one_mesh_and_one_answer_in_every_unit(body):
    want = fingerprint(solve(written(body, "mm")))
    for unit in list(UNITS)[1:]:
        assert fingerprint(solve(written(body, unit))) == want, unit


def test_a_conversion_through_the_unit_would_give_another_mesh(monkeypatch):
    """The injection: metres as (number in the unit) x (the unit's double), not from picometres."""
    def mesh_in(unit):
        per_unit = 10 ** 9 / UNITS[unit]                   # pm
        metre = float(Fraction(1, 1000) / UNITS[unit])
        monkeypatch.setattr(engine, "_metres", lambda k: float(Fraction(k) / per_unit) * metre)
        return fingerprint(solve(written("boxes", unit)))
    want = mesh_in("mm")
    assert any(mesh_in(unit) != want for unit in ("um", "nm", "cm"))


def test_similar_bodies_agree_to_the_error_of_the_mesh():
    """The same numbers in mm and in um are two bodies of one shape: u / L agrees as the mesh is refined, not in bits."""
    ratios = []
    for unit, metre in (("mm", 1e-3), ("um", 1e-6), ("cm", 1e-2)):
        result = solve(written("boxes", unit, Fraction(1, 5), per_mm=1))
        ratios.append(np.abs(result.displacement).max() / metre)
    spread = np.ptp(ratios) / ratios[0]
    print("spread of the largest displacement over the length", spread)
    assert spread <= 1e-2
