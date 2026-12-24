# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""element_order 2 of mechanics.modes3d (gates N1 to N8, registered 2026-12-24 before the code)."""
from __future__ import annotations

import copy
import hashlib

import galerkin.structural_modes3d
import numpy as np
import pytest
from galerkin import QuadraticMesh3D
from galerkin._solid_operators3d import SolidOperators
from galerkin.mesh3d import box_mesh
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from galerkin.structural_modes3d import solve_structural_modes_3d
from scipy import linalg

from simcase import (Document, DocumentError, build_thermal3d_mesh, check_modes3d, mesh3d_from_arrays, mesh3d_to_arrays,
                     run, solve_modes3d)

ALUMINIUM = {"youngs_modulus": "70 GPa", "poisson_ratio": 0.33, "mass_density": "2700 kg/m^3"}


def slab(size, element_size, supports, count, order=2, material=ALUMINIUM):
    """A box in mm as one layer: the extrude route, sides left, right (x), bottom, top (y)."""
    x, y, z = size
    return {"openphysics": "0.3", "name": "slab", "geometry": {"version": 1, "components": {"slab": {
        "dimension": "3d", "length_unit": "mm", "background": {"material": None},
        "domain": {"xmin": 0, "xmax": x, "ymin": 0, "ymax": y, "zmin": 0, "zmax": z},
        "features": [{"name": "s", "type": "layers", "z0": 0, "layers": [{"name": "s", "thickness": z, "material": "m"}]}]}}},
        "materials": {"m": material},
        "physics": {"modes": {"type": "mechanics.modes3d", "supports": supports, "mode_count": count, "element_order": order}},
        "mesh": {"element_size": f"{element_size} mm"}}


def solved(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def sha(arrays):
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in arrays.items()}


CLAMPED = {"left": "fixed"}


def test_n1_order_1_is_the_document_without_the_key():
    given = slab((120, 18, 12), 6, CLAMPED, 3, order=1)
    absent = copy.deepcopy(given)
    del absent["physics"]["modes"]["element_order"]
    a, b = solved(given), solved(absent)
    assert sha(a.arrays()) == sha(b.arrays()) and a.field_layout == b.field_layout == "modes3d-p1-node-regions-v1"
    assert a.summary()["element_order"] == 1 and "element_order" not in b.summary()


def test_n2_n3_the_run_is_the_direct_solve_and_the_prestressed_one(tmp_path):
    data = slab((120, 18, 12), 9, {"left": "fixed", "bottom": "roller"}, 5)
    result = solved(data)
    mesh = build_thermal3d_mesh(data)
    quadratic = QuadraticMesh3D(mesh)
    x = quadratic.nodes
    held = {(int(n), c): 0.0 for n in np.flatnonzero(np.abs(x[:, 0]) < 1e-12) for c in range(3)}
    held |= {(int(n), 1): 0.0 for n in np.flatnonzero(np.abs(x[:, 1]) < 1e-12)}
    inputs = dict(youngs_modulus={r: 70e9 for r in mesh.region_names}, poisson_ratio={r: 0.33 for r in mesh.region_names},
                  mass_density={r: 2700.0 for r in mesh.region_names}, prescribed_displacement=dict(sorted(held.items())), mode_count=5)
    direct, arrays = solve_structural_modes_3d(quadratic, **inputs), result.arrays()
    for key in ("frequency", "mass_normalized_displacement", "relative_residual"):
        assert np.array_equal(arrays[key], getattr(direct, key)), key
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    check_modes3d(Document.from_dict(copy.deepcopy(data)), back)
    assert sha(solve_modes3d(Document.from_dict(copy.deepcopy(data)), back, verbose=False).arrays()) == sha(arrays)
    assert arrays["tetrahedra"].shape == (mesh.num_tets, 10) and np.array_equal(arrays["node_coordinates"], quadratic.nodes)
    assert set(arrays["prescribed_node_ids"].tolist()) - set(range(mesh.num_nodes))              # mid-edge nodes are held
    summary = result.summary()
    assert summary["element_order"] == 2 and summary["mesh"]["quadratic_nodes"] == quadratic.num_nodes
    assert summary["field_layout"] == "modes3d-p2-node-regions-v1" and "element_order 2" in Document.from_dict(data).summary()
    with np.load(result.save(tmp_path / "saved") / "fields.npz") as saved:
        assert sha({k: saved[k] for k in arrays}) == sha(arrays)
    other = solve_prestressed_modes_3d(quadratic, **inputs)
    print("N3", np.abs(other.frequency / direct.frequency - 1).max())
    assert np.abs(other.frequency / direct.frequency - 1).max() <= 1e-8
    a, b = (m.mass_normalized_displacement.reshape(5, -1).T for m in (direct, other))
    angle = np.abs(np.linalg.svd(np.linalg.qr(a)[0].T @ np.linalg.qr(b)[0], compute_uv=False) - 1).max()
    print("N3 subspaces", angle)
    assert angle <= 1e-6


def timoshenko(length, width, height, young, density):
    """Hz: the first bending frequency of a clamped-free Timoshenko beam (nu 0, shear factor 5/6), from its two conditions."""
    area, inertia, shear = width * height, width * height ** 3 / 12, young / 2 * 5 / 6
    from scipy.optimize import brentq

    def determinant(omega):
        a = density * omega ** 2 / shear                                    # w'' = psi' - a w;  E I psi'' = shear A (psi - w') - rho I w^2 psi
        b = density * omega ** 2 / young
        system = np.array([[0, 1, 0, 0], [-a, 0, 0, 1], [0, 0, 0, 1], [0, -shear * area / (young * inertia), shear * area / (young * inertia) - b, 0]])
        flow = linalg.expm(system * length)                                 # state (w, w', psi, psi'), clamped: w = psi = 0
        end = flow[:, [1, 3]]
        return np.linalg.det(np.array([end[3], end[1] - end[2]]))
    beam = 1.8751040687 ** 2 * np.sqrt(young * inertia / (density * area)) / length ** 2
    return brentq(determinant, 0.9 * beam, 1.05 * beam, rtol=1e-13) / (2 * np.pi), beam / (2 * np.pi)


def test_n4_a_cantilever_against_timoshenko():
    material = {**ALUMINIUM, "poisson_ratio": 0}
    reference, euler = timoshenko(0.12, 0.018, 0.012, 70e9, 2700.0)
    assert 0.99 * euler < reference < euler
    f = [float(solved(slab((120, 18, 12), size, CLAMPED, 1, material=material)).frequency[0]) for size in (12, 6)]
    print("N4", f, reference, [v / reference - 1 for v in f])
    assert max(abs(v / reference - 1) for v in f) <= 0.005 and f[1] <= f[0]


def test_n5_a_clamped_square_plate():
    material = {**ALUMINIUM, "poisson_ratio": 0.3}
    a, h = 0.1, 0.001
    stiffness = 70e9 * h ** 3 / (12 * (1 - 0.3 ** 2))
    reference = 35.985 * np.sqrt(stiffness / (2700.0 * h)) / (2 * np.pi * a ** 2)
    sides = {side: "fixed" for side in ("left", "right", "bottom", "top")}
    found = float(solved(slab((100, 100, 1), 5, sides, 1, material=material)).frequency[0])
    print("N5", found, reference, found / reference - 1)
    assert abs(found / reference - 1) <= 0.02


def test_n9_a_thin_wide_plate_held_at_one_end():
    """4124 Hz on linear tetrahedra (a user exercise of 2026-12-24)."""
    aluminium = {"youngs_modulus": "70 GPa", "poisson_ratio": 0.33, "mass_density": "2700 kg/m^3"}
    first = solved(slab((20, 6, 1), 1, {"left": "fixed"}, 1, material=aluminium)).frequency[0]
    beam = 1.875104 ** 2 / (2 * np.pi * 0.02 ** 2) * 0.001 * np.sqrt(70e9 / (12 * 2700))
    print("N9", first, beam, beam / np.sqrt(1 - 0.33 ** 2))
    assert beam < first < beam / np.sqrt(1 - 0.33 ** 2)


def test_n6_a_free_body_has_six_rigid_motions_and_a_rod_its_axial_frequencies():
    solid = SolidOperators(QuadraticMesh3D(box_mesh(0.12, 0.018, 0.012, 3, 1, 1)), 70e9, 0.33, 2700.0)
    values = linalg.eigh(solid.stiffness.toarray(), solid.mass.toarray(), eigvals_only=True)
    print("N6", np.abs(values[:7]) / values[6])
    assert np.sum(np.abs(values) <= 1e-9 * values[6]) == 6 and values[6] > 0
    steel = {"youngs_modulus": "200 GPa", "poisson_ratio": 0, "mass_density": "7850 kg/m^3"}
    rod = slab((400, 100, 100), 50, {"left": "fixed", "bottom": "roller", "top": "roller", "z0": "roller", "z1": "roller"}, 2, material=steel)
    exact = np.array([1, 3]) / (4 * 0.4) * np.sqrt(200e9 / 7850)
    f = solved(rod).frequency
    axial = [f[np.argmin(np.abs(f - v))] / v - 1 for v in exact[:1]]
    print("N6 rod", f, exact, axial)
    assert 0 <= axial[0] <= 1e-5


def test_n7_a_mesh_above_the_bound_is_refused_before_the_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.structural_modes3d, "solve_structural_modes_3d", boom)
    with pytest.raises(DocumentError, match="at element_order 2; the limit is 76,000") as err:
        solved(slab((100, 100, 100), 8, CLAMPED, 1))
    assert (err.value.path, err.value.code) == ("mesh.element_size", "E-MESH-COUNT")
    with pytest.raises(DocumentError) as err:
        Document.from_dict(slab((100, 100, 100), 50, CLAMPED, 1, order=3))
    assert err.value.path == "physics.modes.element_order"
