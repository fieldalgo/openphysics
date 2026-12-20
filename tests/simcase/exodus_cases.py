# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The Exodus cases of test_exodus_vtu.py: meshes M1-M3 with their variables, and the canonical arrays the
stored VTK and meshio readings are digests of (tests/simcase/data/exodus/readings.json)."""

import hashlib
from pathlib import Path

import numpy as np

from test_mesh_formats import MESHES

TIMES = [0.0, 0.25, 1.5e-3 + 1 / 3]


VARIABLES = Path(__file__).parent / "data" / "exodus" / "case_variables.npz"
_VARIABLE_SET = {"M1": "M1", "M2": "M2", "M3": "M1"}   # M3 has M1's sizes, so the generator gives it M1's arrays
_KEYS = ("temperature", "potential", "von_mises", "power_density")


def _generated_variables(nodes, tets):
    """The variables ``case`` reads, as first generated: seeded normal draws over three times, with one NaN and
    one subnormal value. Not used by the tests: numpy draws normal tail values through the platform's log1p,
    so other platforms (macOS arm64) give other last bits; the arrays generated on Linux are frozen in
    data/exodus/case_variables.npz, the ones the stored VTK and meshio readings were taken from."""
    rng = np.random.default_rng(20261220)
    steps = len(TIMES)
    point_data = {"temperature": rng.normal(300.0, 20.0, (steps, nodes)), "potential": rng.normal(0.0, 1e-3, (steps, nodes))}
    cell_data = {"von_mises": rng.normal(1e8, 1e7, (steps, tets)), "power_density": rng.normal(0.0, 1.0, (steps, tets))}
    point_data["temperature"][1, 3] = np.nan
    cell_data["power_density"][2, 5] = 5e-324
    return point_data, cell_data


def _write_variables(path=VARIABLES):
    """Write the generated variables of M1 and M2 to ``path``."""
    arrays = {}
    for name in ("M1", "M2"):
        mesh = MESHES[name]()
        point_data, cell_data = _generated_variables(len(mesh.nodes), len(mesh.tetrahedra))
        arrays.update({f"{name}/{key}": values for key, values in {**point_data, **cell_data}.items()})
    np.savez(path, **arrays)


def case(name):
    """``(mesh, times, point_data, cell_data)`` of mesh ``name``: two nodal and two element variables of
    float64 over three times, with one NaN and one subnormal value. The meshes are the frozen ones of
    test_mesh_formats (data/exodus/meshes_m1_m2.npz) and the variables the frozen ones of
    data/exodus/case_variables.npz, the same on every platform."""
    mesh = MESHES[name]()
    with np.load(VARIABLES, allow_pickle=False) as f:
        a = {key: f[f"{_VARIABLE_SET[name]}/{key}"] for key in _KEYS}
    steps, nodes, tets = len(TIMES), len(mesh.nodes), len(mesh.tetrahedra)
    assert all(a[k].shape == (steps, nodes) for k in _KEYS[:2]) and all(a[k].shape == (steps, tets) for k in _KEYS[2:])
    point_data = {"temperature": a["temperature"], "potential": a["potential"]}
    cell_data = {"von_mises": a["von_mises"], "power_density": a["power_density"]}
    return mesh, list(TIMES), point_data, cell_data


def digest(values, dtype):
    """sha256 of the C-ordered little-endian bytes of ``values`` as ``dtype`` (``<f8`` or ``<i8``)."""
    return hashlib.sha256(np.ascontiguousarray(np.asarray(values, dtype=dtype)).tobytes()).hexdigest()


def sorted_triples(faces):
    """Faces as sorted node triples, rows sorted: a winding- and order-free face set."""
    rows = np.sort(np.asarray(faces, dtype=np.int64).reshape(-1, 3), axis=1)
    return rows[np.lexsort(rows.T[::-1])] if len(rows) else rows
