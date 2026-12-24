# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mesh.cell_diagonals`` of ``mechanics.elasticity2d`` rectangles (docs/packages/simcase/mechanics2d.md).

The strip is the one of test_mechanics_edge_crack.py. The bounds on K_II were set after the table of the page was
measured, so they guard it and are not blind."""

import copy
from pathlib import Path
import sys

import numpy as np
import pytest

from galerkin import rectangle_mesh
from galerkin.elasticity import solve_elasticity
from simcase import Document, DocumentError, run

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_mechanics_edge_crack import E, NU, strip, tada  # noqa: E402


def solved(document, diagonals=None):
    d = copy.deepcopy(document)
    if diagonals is not None:
        d["mesh"]["cell_diagonals"] = diagonals
    return run(Document.from_dict(d), verbose=False)


def plain(n=8):
    d = strip(n)
    del d["physics"]["strip"]["edge_crack"]
    return d


def test_absent_is_one_direction_and_alternating_is_the_engine_s():
    default, one, two = (solved(plain(), k) for k in (None, "one_direction", "alternating"))
    for key, value in default.fields.items():
        assert np.array_equal(value, one.fields[key]), key
    assert "cell_diagonals" not in default.summary()["mesh"]
    assert one.summary()["mesh"]["cell_diagonals"] == "one_direction"
    assert two.summary()["mesh"]["cell_diagonals"] == "alternating"
    mesh = rectangle_mesh(0.1, 0.4, 8, 32, "alternating")
    want = solve_elasticity(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", traction={"top": (0.0, 1e6)},
                            prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0})
    assert np.array_equal(two.fields["triangles"], mesh.triangles)
    np.testing.assert_allclose(two.fields["displacement"], want.displacement, rtol=0,
                               atol=1e-12 * abs(want.displacement).max())


def test_the_crack_s_sliding_part_and_k_i():
    rows = {}
    for k in ("one_direction", "alternating"):
        tip = solved(strip(32), k).summary()["crack_tip"]
        k1, k2 = (np.array(tip[f"{m}_stress_intensity_factor"]["values"]) for m in ("opening", "sliding"))
        rows[k] = (abs(k2 / k1).max(), abs(k1 / tada(50.0) - 1).max())
    print(rows)
    assert rows["alternating"][0] <= 1e-4 < 1e-3 < rows["one_direction"][0]
    assert rows["alternating"][1] < rows["one_direction"][1]


def test_refusals():
    d = plain()
    d["mesh"]["cell_diagonals"] = "uniform"
    with pytest.raises(DocumentError) as err:
        Document.from_dict(d).validate()
    assert err.value.path == "mesh.cell_diagonals"
    examples = Path(__file__).resolve().parents[2] / "examples" / "simcase"
    for name, code in (("elastic_regions", "E-KEY-UNKNOWN"), ("thermoelastic_bar", "E-CONTRACT"),
                       ("thermal_slab", "E-CONTRACT"), ("hadley_rib", "E-CONTRACT"), ("cavity_box", "E-CONTRACT"),
                       ("plasticity_bar_cycle", "E-CONTRACT")):    # the last three took the key and ignored it
        d = copy.deepcopy(Document.load(str(examples / f"{name}.json")).data)
        d["mesh"]["cell_diagonals"] = "alternating"
        with pytest.raises(DocumentError, match="cell_diagonals") as err:
            Document.from_dict(d).validate()
        assert err.value.code == code
