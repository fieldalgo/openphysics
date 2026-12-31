# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The independent modal solve of the CAD natural frequency corpus (cad_modes_reference.py, scikit-fem)
checked against closed forms before any product run uses it: MO1's bar (axial frequencies at the P2 order,
the mass rho V exactly), MO6's effective masses, and MO5's premise that half the cantilever with a symmetry
plane finds the whole's bending modes in z. It imports nothing of the product's solvers."""
import hashlib
import json
import math
from pathlib import Path

import cad_modes_oracle as O
import numpy as np
import pytest
from crosscheck import require_tool
from reference_loader import load_reference

HERE = Path(__file__).parent
CORPUS = json.loads((HERE / "cad_modes_cases.json").read_text(encoding="utf-8"))
S0, STEEL = CORPUS["materials"]["steel_nu0"], CORPUS["materials"]["steel"]
RECORD = load_reference(HERE / "reference_values" / "skfem" / "cad_modes_cantilever3d.json")


@pytest.fixture(scope="module")
def R():
    require_tool("scikit-fem")
    import cad_modes_reference
    return cad_modes_reference


def _bar(R, divisions):
    nodes, tets = R.box_mesh((0.01, 0.01, 0.1), divisions)
    held = [(R.boundary_triangles_on(nodes, tets, 2, 0.0), (0, 1, 2))]
    for axis, value in ((0, 0.0), (0, 0.01), (1, 0.0), (1, 0.01)):
        held.append((R.boundary_triangles_on(nodes, tets, axis, value), (axis,)))
    return R.same_mesh_modes(nodes, tets, S0["young_modulus"], 0.0, S0["density"], held, 3)


def test_bar_meets_mo1_and_mo6(R):
    ref = O.bar_axial_hz(0.1, S0["young_modulus"], S0["density"], 3, "held-free")
    coarse, _ = _bar(R, (2, 2, 20))
    fine, mass = _bar(R, (2, 2, 40))
    assert mass == pytest.approx(S0["density"] * 1e-5, rel=1e-13)
    errors = [[m["frequency_hz"] / r - 1 for m, r in zip(ms, ref)] for ms in (coarse, fine)]
    assert all(0 < e < 2e-5 for e in errors[0]) and all(0 < e < 1e-6 for e in errors[1])
    assert math.log2(errors[0][2] / errors[1][2]) > 3.6              # the P2 order of a frequency, 4
    for n, m in zip((1, 2, 3), fine):
        assert m["effective_mass_kg"][2] / mass == pytest.approx(O.bar_effective_mass_fraction(n), rel=1e-5)
        assert max(m["effective_mass_kg"][:2]) < 1e-12 * mass


def test_half_with_symmetry_finds_the_whole_bending_in_z(R):
    """MO5's premise on structured meshes of the same cell size: the half's three modes are the whole's z modes."""
    e, nu, rho = STEEL["young_modulus"], STEEL["poisson_ratio"], STEEL["density"]
    nodes, tets = R.box_mesh((0.2, 0.01, 0.005), (80, 4, 2))
    whole, _ = R.same_mesh_modes(nodes, tets, e, nu, rho, [(R.boundary_triangles_on(nodes, tets, 0, 0.0), (0, 1, 2))], 6)
    nodes, tets = R.box_mesh((0.2, 0.005, 0.005), (80, 2, 2))
    held = [(R.boundary_triangles_on(nodes, tets, 0, 0.0), (0, 1, 2)), (R.boundary_triangles_on(nodes, tets, 1, 0.005), (1,))]
    half, _ = R.same_mesh_modes(nodes, tets, e, nu, rho, held, 3)
    z_whole = [m["frequency_hz"] for m in whole if int(np.argmax(m["effective_mass_kg"])) == 2]
    assert [int(np.argmax(m["effective_mass_kg"])) for m in half] == [2, 2, 2]
    for m in half:
        assert min(abs(m["frequency_hz"] / f - 1) for f in z_whole) < 1e-3


def test_stored_record_repeats_on_its_coarsest_mesh(R):
    """The stored record (studies/cad_modes_reference_values.py) is what this solve gives on its 40 x 2 x 1 mesh:
    the same mesh hash, the six frequencies within 1e-9 (another BLAS may round differently) and the same axes."""
    values = {v["name"]: np.asarray(v["data"], dtype=v["dtype"]).reshape(v["shape"]) for v in RECORD.record["values"]}
    mesh = RECORD.record["inputs"]["meshes"][0]
    nodes, tets = R.box_mesh((0.2, 0.01, 0.005), tuple(mesh["divisions"]))
    digest = hashlib.sha256(np.ascontiguousarray(nodes, "<f8").tobytes() + np.ascontiguousarray(tets, "<i8").tobytes())
    assert digest.hexdigest() == mesh["sha256"]
    held = [(R.boundary_triangles_on(nodes, tets, 0, 0.0), (0, 1, 2))]
    modes, _ = R.same_mesh_modes(nodes, tets, STEEL["young_modulus"], STEEL["poisson_ratio"], STEEL["density"], held, 6)
    assert [m["frequency_hz"] for m in modes] == pytest.approx(values["frequency_hz"][0], rel=1e-9)
    assert [int(np.argmax(m["effective_mass_kg"])) for m in modes] == list(values["axis"])
