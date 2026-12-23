# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.cohesive3d``: the load while a delamination grows, against 3D linear elastic fracture mechanics.

Registered before the implementation (2026-12-23), never loosened, with elements of 1.5 mm:
- D1: double cantilever beam, openings from 1.3 times the reference's first critical opening to 1.6 mm: load within 8 %.
- D3: end-loaded split: compliance of a first step without damage within 5 %, and the load at 1.95 to 2.1 mm within 5 %.
The reference is a scikit-fem solution (elements of 0.2 mm at the front) whose crack front was moved until the energy
release rate is uniform along it: for the mean crack length a, G at unit load and the compliance C.
The shipped end-loaded split is judged here too (13 s); test_units_closure.py runs and saves it in the default suite.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, run  # noqa: E402

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "cohesive3d_end_loaded_split.json"
#: full width 20 mm: a (mm), G (J/m^2 per N^2), C (m/N)
DCB = np.array([(20.0, 0.02346615, 6.592288e-06), (21.0, 0.02574833, 7.57283e-06), (24.0, 0.03323846, 1.108898e-05),
                (27.0, 0.04169585, 1.555865e-05), (30.0, 0.05112119, 2.109759e-05)])
ELS = np.array([(26.0, 0.006807106, 6.339987e-06), (29.0, 0.00844586, 7.249566e-06), (32.0, 0.01025417, 8.365132e-06),
                (35.0, 0.01222648, 9.70659e-06)])


def critical(table, fracture_energy):
    """The displacement (m) and the load (N) at which each crack grows."""
    load = np.sqrt(fracture_energy / table[:, 1])
    return load * table[:, 2], load


def beam(crack, steps, load, control):
    def box(name, x0, x1, z0, z1):
        return {"name": name, "type": "box", "xmin": x0, "xmax": x1, "ymin": 0, "ymax": 10, "zmin": z0, "zmax": z1,
                "material": "aluminium"}
    return run(Document.from_dict({
        "openphysics": "0.3", "name": "half of a beam 20 mm wide",
        "geometry": {"version": 1, "components": {"beam": {
            "dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 45, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 4},
            "background": {"material": None},
            "features": [box("lower", 0, 45, 0, 2), box("cracked", 0, crack, 2, 4), box("bonded", crack, 45, 2, 4)]}}},
        "materials": {"aluminium": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.3}},
        "physics": {"peel": {
            "type": "mechanics.cohesive3d",
            "interface": {"lower_regions": ["lower"], "upper_regions": ["cracked", "bonded"],
                          "cohesive_stiffness": "1e7 MPa/mm", "cohesive_normal_strength": "30 MPa",
                          "cohesive_shear_strength": "42.42640687119285 MPa", "mode_i_fracture_energy": "300 N/m",
                          "mode_ii_fracture_energy": "600 N/m"},
            "initial_cracks": [{"lower_region": "lower", "upper_region": "cracked"}],
            "supports": {"x1": "fixed", "y0": "roller"},
            "load_pattern": {"cracked.x0": {"z": load[0]}, "lower.x0": {"z": load[1]}},
            "control_pattern": {"cracked.x0": {"z": control[0]}, "lower.x0": {"z": control[1]}},
            "control_displacement": {"unit": "mm", "values": steps}}},
        "mesh": {"element_size": "1.5 mm"}}), verbose=False)


@pytest.mark.slow
def test_d1_the_load_of_a_double_cantilever_beam():
    opening = [0.1, 0.3, 0.5] + [round(0.6 + 0.05 * k, 3) for k in range(21)]
    s = beam(20, opening, (1, -1), (1, -1)).solution
    at, load = critical(DCB, 300.0)
    first, last = 1.3 * at[0] - 1e-12, 1.6e-3 + 1e-12
    judged = (s.control_displacement >= first) & (s.control_displacement <= last)
    assert judged.sum() == 13
    reference = np.exp(np.interp(np.log(s.control_displacement[judged]), np.log(at), np.log(load)))
    error = np.abs(2 * s.force[judged] / reference - 1).max()          # half of the width is modelled
    assert error <= 0.08, error                                        # measured 0.0148


@pytest.mark.slow
def test_d3_the_load_of_an_end_loaded_split():
    steps = [0.001, 0.5, 1.0, 1.4, 1.6, 1.7, 1.8, 1.85, 1.9, 1.95, 2.0, 2.05, 2.1]
    result = beam(26, steps, (-1, -1), (-0.5, -0.5))
    s = result.solution
    assert not s.damage[0][result.initial_damage == 0].any()
    total = 4 * s.force                                                # both arms, and half of the width is modelled
    assert s.control_displacement[0] / total[0] == pytest.approx(ELS[0, 2], rel=0.05)      # measured -0.0047
    judged = s.control_displacement >= 1.95e-3 - 1e-12
    assert judged.sum() == 4
    error = np.abs(total[judged] / np.interp(s.control_displacement[judged], *critical(ELS, 600.0)) - 1).max()
    assert error <= 0.05, error                                        # measured 0.0072


@pytest.mark.slow
def test_the_end_loaded_split_example_grows_in_shear():
    r = run(Document.from_dict(json.loads(EXAMPLE.read_text(encoding="utf-8"))), verbose=False)
    s = r.solution
    assert np.abs(r.relative_energy_imbalance[-1]) <= 0.01 and r.summary()["warnings"] == []
    assert r.arrays()["delaminated_length_increase"][-1].min() > 2e-3
    across = r.summary()["softening_zone_element_count"]           # null while nothing softens
    assert across[0] is None and across[1:] == s.softening_zone_element_count[1:].tolist() and min(across[1:]) >= 2
    zone = (s.damage[-1] > 0) & (s.damage[-1] < 1)
    sliding = np.linalg.norm(s.interface_separation[zone][:, :2], axis=1)
    assert sliding.min() > 20 * np.maximum(s.interface_separation[zone][:, 2], 0).max()
