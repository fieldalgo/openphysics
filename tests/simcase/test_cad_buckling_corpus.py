# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The buckling corpus is what its builder writes, its gates are the rule it states, and every closed form it gates
against fits its part: the independent solve on a structured mesh of the part stands within CAP / 2 of it."""
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import cad_buckling_reference as R
import cad_buckling_values as V

CORPUS = json.loads((HERE / "cad_buckling_cases.json").read_text(encoding="utf-8"))
OPS = ("start", "set_material", "set_condition", "set_interface", "set_yield", "run", "same_mesh_buckling")


def test_the_file_is_what_the_builder_writes():
    r = subprocess.run([sys.executable, str(HERE / "cad_buckling_values.py"), "--check"], check=False)
    assert r.returncode == 0


def test_cases_and_steps():
    assert [c["id"] for c in CORPUS["cases"]] == [f"BU{i}" for i in range(1, 12)]
    for c in CORPUS["cases"]:
        assert c["status"] == "registered" and c["expect_text"], c["id"]
        labels = [s["label"] for s in c["steps"] if s["op"] == "run"]
        assert len(labels) == len(set(labels)), c["id"]
        for s in c["steps"]:
            assert s["op"] in OPS, s
            if s["op"] == "start":
                assert s["fixture"] in CORPUS["fixtures"]
            if s["op"] == "same_mesh_buckling":
                assert s["label"] in labels
                run = next(r for r in c["steps"] if r["op"] == "run" and r["label"] == s["label"])
                assert run["study"]["count"] == s["count"]
                assert sorted(k for g in s["expect"]["shape_spaces"]["groups"] for k in g) == list(
                    range(1, s["count"] + 1))
            if s["op"] == "run" and s["study"]["kind"] == "buckling" and "refused" not in s:
                assert s["study"]["element_order"] == 2 and 1 <= s["study"]["count"] <= 40


def test_the_gates_are_the_stated_rule():
    assert CORPUS["gates"] == {"floor": 0.001, "cap": 0.01, "pair": 2e-4, "pair_cap": 1e-3, "same": 1e-6,
                               "angle_rad": 1e-4}
    for c in CORPUS["cases"]:
        for s in c["steps"]:
            for key, want in s.get("expect", {}).items():
                if key in ("closed_form", "closed_form_measured"):
                    assert (want["floor"], want["cap"]) == (V.FLOOR, V.CAP)
                elif key == "equal_pair":
                    assert (want["floor"], want["cap"]) == (V.PAIR, V.PAIR_CAP)
                elif key in ("union_of", "factors"):
                    assert want["tol_rel"] == V.SAME
                elif key == "shape_spaces":
                    assert want["angle_rad"] == V.ANGLE
                elif key == "stress_at_factor":
                    assert want["tol_rel"] == 1e-12
                elif key == "prestress_as":
                    assert want["tol_of_scale"] == 1e-9


def test_the_one_dimensional_column():
    e, a, length = 200e9, 0.01, 0.2
    ei = e * a ** 4 / 12
    # a uniform column: Euler's pi^2 E I / (4 L^2) within 1e-9; under its weight alone Greenhill's 7.837 E I / L^3
    assert abs(R.column_factor([(length, ei)], 1.0)[0] / (math.pi ** 2 * ei / (4 * length ** 2)) - 1) < 1e-9
    assert abs(R.column_factor([(length, ei)], 0.0, [1.0])[0] * length ** 3 / ei / R.GREENHILL - 1) < 1e-6
    # one segment split in two is the same column, to the dense eigensolver's rounding (2.4e-9 measured)
    assert abs(R.column_factor([(0.1, ei), (0.1, ei)], 1.0)[0] / R.column_factor([(length, ei)], 1.0)[0] - 1) < 1e-8


def _structured(size_m, cells):
    import skfem as fem
    axes = [np.linspace(0.0, s, n + 1) for s, n in zip(size_m, cells, strict=True)]
    mesh = fem.MeshTet.init_tensor(*axes)
    nodes, tets = mesh.p.T.copy(), mesh.t.T.copy()
    mid = mesh.p[:, mesh.facets].mean(axis=1)

    def plane(axis, at):
        on = np.abs(mid[axis] - at) < 1e-12
        on &= np.isin(np.arange(mesh.facets.shape[1]), mesh.boundary_facets())
        return mesh.facets[:, on].T
    centroid = mesh.p[:, mesh.t].mean(axis=1).T
    return nodes, tets, plane, centroid


def _column_solve(cells, top_pa=1e6, acceleration=None, top_material=None, count=1):
    """The 10 x 10 x 200 mm column fixed at z = 0, pressed by top_pa on z = 200 mm, on a structured mesh."""
    nodes, tets, plane, centroid = _structured((0.01, 0.01, 0.2), cells)
    steel, top = V.STEEL, top_material or V.STEEL
    upper = centroid[:, 2] > 0.1
    young = np.where(upper, top["young_modulus"], steel["young_modulus"])
    nu = np.where(upper, top["poisson_ratio"], steel["poisson_ratio"])
    rho = np.where(upper, top["density"], steel["density"])
    pressures = [(plane(2, 0.2), top_pa)] if top_pa else []
    r = R.same_mesh_buckling(nodes, tets, young, nu, [(plane(2, 0.0), [0, 1, 2])], count, pressures=pressures,
                             density=rho if acceleration else None, acceleration=acceleration)
    return r["factors"]


@pytest.mark.parametrize("name", ["column", "stacked", "greenhill", "weight_top"])
def test_each_closed_form_fits_its_column(name):
    pytest.importorskip("skfem")
    g = [0.0, 0.0, -V.CF["acceleration"]]
    kwargs = {"column": {}, "stacked": {"top_material": V.ALUMINIUM}, "greenhill": {"top_pa": 0.0, "acceleration": g},
              "weight_top": {"top_pa": 50e6, "acceleration": g}}[name]
    got = _column_solve((2, 2, 40), **kwargs)[0]
    off = abs(got / V.CF[name] - 1)
    print(f"{name}: independent solve {got!r}, closed form {V.CF[name]!r}, relative {off:.3e}")
    assert off <= V.CAP / 2


def test_the_wide_plate_closed_form_fits():
    pytest.importorskip("skfem")
    nodes, tets, plane, _ = _structured((0.002, 0.02, 0.1), (1, 4, 40))
    n = len(tets)
    held = [(plane(2, 0.0), [0, 1, 2]), (plane(1, 0.0), [1]), (plane(1, 0.02), [1])]
    got = R.same_mesh_buckling(nodes, tets, [V.STEEL["young_modulus"]] * n, [V.STEEL["poisson_ratio"]] * n, held, 1,
                               pressures=[(plane(2, 0.1), 1e6)])["factors"][0]
    off = abs(got / V.CF["wide_plate"] - 1)
    print(f"wide plate: independent solve {got!r}, closed form {V.CF['wide_plate']!r}, relative {off:.3e}")
    assert off <= V.CAP / 2


def test_the_square_column_pair_splits_within_half_the_pair_cap():
    pytest.importorskip("skfem")
    a, b = _column_solve((2, 2, 40), count=2)
    print(f"square column on a 2 x 2 x 40 tensor mesh: {a!r} and {b!r}, apart by {abs(a / b - 1):.3e}")
    assert abs(a / b - 1) <= V.PAIR_CAP / 2


def test_the_yield_strengths_stand_far_from_the_line():
    y = CORPUS["yield"]
    worst = {b: max(m[b] for m in y["measured_largest_pa"].values()) for b in ("body3", "body8")}
    least = {b: min(m[b] for m in y["measured_largest_pa"].values()) for b in ("body3", "body8")}
    # no warning: each strength at least three times its body's largest stress measured; the polymer's at least three
    # times under the steel's, so that a check against the part's largest stress would warn
    assert y["quiet"]["steel"] >= 3 * worst["body3"] and y["quiet"]["polymer"] >= 3 * worst["body8"]
    assert 3 * y["quiet"]["polymer"] <= least["body3"]
    # a warning for the steel only: its strength at least twice under its largest stress, the polymer's unchanged
    assert 2 * y["steel_warns"]["steel"] <= least["body3"] and y["steel_warns"]["polymer"] == y["quiet"]["polymer"]
