# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""G6 of the non-Newtonian flow registration: galerkin.non_newtonian against stored scikit-fem values.

The records are an independent scikit-fem 12.0.2 Taylor–Hood P2–P1 Newton solve of the registered generalized
Newtonian equations, written from the registration only, with the same 36-point Gauss–Duffy rule passed to
scikit-fem as its quadrature (each triangle in its own vertex order, since the rule collapses at the first vertex):
(i) Carreau Stokes flow past a cylinder in a channel (an unstructured meshine mesh), (ii) the power-law (n = 0.5)
lid-driven cavity at Re = 100, (iii) the Papanastasiou-regularized Bingham channel. The mesh arrays are checked
first through their SHA-256 (nodes then triangles, as built); values are compared at coordinate keys rounded to
1e-12, keys matched before values. The cylinder mesh's last digits follow the C library's sin and cos, so macOS and
Windows solve on the registered mesh, stored in ``platform_values/carreau_cylinder_mesh.npz`` and checked against the
same hash (``tests/_support/platform_values.py``); Linux builds it, and the stored file must equal the built one.

Threshold, registered: max(1e-9, 10 (floor of this engine + floor of the stored solve)) on velocity (every P2
location) and vertex pressure, as max |difference| / max |stored|. The floors are each side's largest difference
under 3 node renumberings (each triangle keeping its vertex sequence): stored side up to 1.3e-14, this engine up
to 2.8e-13 (the Bingham channel's pressure), so the threshold is 1e-9. Order of work, stated: a first comparison of
the three cases was run before the floors were measured (it gave at most 2.1e-13); the threshold is max(1e-9, ...)
whatever the floors, so that order does not change it.
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

import stokes_cases as cases
from platform_values import ON_LINUX
from reference_loader import load_reference
from galerkin.mesh import Mesh
import galerkin.non_newtonian as nn

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
THRESHOLD = 1e-9
CYLINDER_MESH = Path(__file__).parent / "platform_values" / "carreau_cylinder_mesh.npz"


def _array_sha(nodes, triangles):
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(nodes, "<f8").tobytes())
    h.update(np.ascontiguousarray(triangles, "<i8").tobytes())
    return h.hexdigest()


def _tagged(nodes, triangles, namer):
    t = triangles
    local = np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])
    _u, inverse, counts = np.unique(np.sort(local, axis=1), axis=0, return_inverse=True, return_counts=True)
    tags = {}
    for a, b in local[counts[inverse.ravel()] == 1].tolist():
        tags.setdefault(namer(0.5 * (nodes[a] + nodes[b])), []).append((a, b))
    edges = {k: np.array(v, dtype=int) for k, v in tags.items()}
    return Mesh(nodes, triangles, {k: np.unique(v) for k, v in edges.items()}, edges,
                np.zeros(len(t), dtype=int), ["fluid"])


def _box_namer(lx, ly):
    def namer(m):
        if np.isclose(m[1], 0.0):
            return "bottom"
        if np.isclose(m[1], ly):
            return "top"
        return "left" if np.isclose(m[0], 0.0) else "right"
    return namer


def cylinder_arrays():
    """[0, 3] x [0, 1] minus the disk r = 0.2 at (1, 0.5) by meshine, then every triangle whose three vertices carry
    prescribed velocity (all but the outlet x = 3) split at its centroid."""
    from meshine import Circle, Domain, box_sides, generate, rectangle
    L, H, CX, CY, R = 3.0, 1.0, 1.0, 0.5, 0.2
    d = Domain(size=0.1)
    d.add_region("fluid", rectangle(0.0, 0.0, L, H), holes=[Circle((CX, CY), R, n=40)], size=0.1)
    sides = box_sides(0.0, L, 0.0, H)
    m = generate(d, lambda mid: "cylinder" if np.hypot(mid[0] - CX, mid[1] - CY) < 1.5 * R else sides(mid),
                 min_angle=28)
    nodes, tri = np.asarray(m.nodes, float), np.asarray(m.triangles, np.int64)
    x, y = nodes[:, 0], nodes[:, 1]
    held = np.isclose(x, 0.0) | np.isclose(y, 0.0) | np.isclose(y, H) | (np.hypot(x - CX, y - CY) < R + 1e-9)
    out, extra = [], []
    for a, b, c in tri.tolist():
        if held[a] and held[b] and held[c]:
            k = len(nodes) + len(extra)
            extra.append(nodes[[a, b, c]].mean(axis=0))
            out += [(a, b, k), (b, c, k), (c, a, k)]
        else:
            out.append((a, b, c))
    if extra:
        nodes = np.concatenate([nodes, np.array(extra)])
    return nodes, np.array(out, dtype=np.int64)


def registered_cylinder_arrays():
    """(nodes, triangles) of the registered cylinder mesh: built on Linux and equal to the stored file; the stored
    file elsewhere."""
    with np.load(CYLINDER_MESH, allow_pickle=False) as z:
        stored = z["nodes"], z["triangles"]
    if not ON_LINUX:
        return stored
    built = cylinder_arrays()
    assert all(np.array_equal(a, b) for a, b in zip(built, stored)), f"{CYLINDER_MESH.name} differs from the built mesh"
    return built


def _case(name):
    """(mesh, law, solve keyword arguments) of each registered case."""
    if name == "bingham_channel":
        mesh = cases.box_mesh(0.5, 1.0, 2, 16)
        tau = lambda y: -6.0 * (y - 0.5)                                                   # noqa: E731
        kwargs = dict(mass_density=0.0, prescribed_velocity={"bottom": (0.0, 0.0), "top": (0.0, 0.0)},
                      traction={"left": lambda x, y: np.stack([0 * y, -tau(y)], axis=-1),
                                "right": lambda x, y: np.stack([3.0 + 0 * y, tau(y)], axis=-1)})
        return mesh, nn.Bingham(plastic_viscosity=1.0, yield_stress=1.0, regularization_time=1e2 / 3.0), kwargs
    if name == "power_cavity_re100":
        mesh = cases.box_mesh(1.0, 1.0, 16, 16)
        lid = lambda x, y: np.stack([np.where((x > 0) & (x < 1), 1.0, 0.0), 0 * x], axis=-1)  # noqa: E731
        kwargs = dict(mass_density=1.0, prescribed_velocity={"top": lid, "bottom": (0.0, 0.0), "left": (0.0, 0.0),
                                                             "right": (0.0, 0.0)})
        law = nn.PowerLaw(reference_dynamic_viscosity=0.01, reference_shear_rate=1.0, flow_behavior_index=0.5,
                          minimum_dynamic_viscosity=1e-5, maximum_dynamic_viscosity=10.0)
        return mesh, law, kwargs
    nodes, tri = registered_cylinder_arrays()
    side = _box_namer(3.0, 1.0)
    mesh = _tagged(nodes, tri, lambda m: "cylinder" if np.hypot(m[0] - 1.0, m[1] - 0.5) < 0.3 else side(m))
    inlet = lambda x, y: np.stack([4 * y * (1 - y), 0 * x], axis=-1)                     # noqa: E731
    kwargs = dict(mass_density=0.0, prescribed_velocity={"bottom": (0.0, 0.0), "top": (0.0, 0.0),
                                                         "cylinder": (0.0, 0.0), "left": inlet})
    law = nn.Carreau(zero_shear_viscosity=1.0, infinite_shear_viscosity=0.01, time_constant=1.0, flow_behavior_index=0.5)
    return mesh, law, kwargs


def _rows(points, values):
    keys = np.round(points, 12)
    rows = np.concatenate([keys, np.asarray(values).reshape(len(points), -1)], axis=1)
    return rows[np.lexsort((rows[:, 1], rows[:, 0]))]


RECORDS = {          # each record named literally in its own load_reference call (the reference audit reads these)
    "carreau_cylinder": lambda: load_reference(HERE / "non_newtonian_carreau_cylinder.json"),
    "power_cavity_re100": lambda: load_reference(HERE / "non_newtonian_power_cavity_re100.json"),
    "bingham_channel": lambda: load_reference(HERE / "non_newtonian_bingham_channel.json"),
}


@pytest.mark.parametrize("name", list(RECORDS))
def test_g6_stored_skfem_non_newtonian(name, record_property):
    ref = RECORDS[name]()
    record = ref.record
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_non_newtonian.py"]
    mesh, law, kwargs = _case(name)
    assert _array_sha(mesh.nodes, mesh.triangles) == record["inputs"]["mesh"]["array_sha256"]
    result = nn.solve_non_newtonian_flow(mesh, viscosity_model=law, **kwargs)
    velocity = _rows(cases.p2_points(mesh, result.edges), result.velocity)
    pressure = _rows(mesh.nodes, result.pressure)
    stored_v, stored_p = ref.arrays["velocity"], ref.arrays["pressure"]
    assert np.array_equal(velocity[:, :2], stored_v[:, :2]) and np.array_equal(pressure[:, :2], stored_p[:, :2])
    dv = float(np.max(np.abs(velocity[:, 2:] - stored_v[:, 2:])) / np.max(np.abs(stored_v[:, 2:])))
    dp = float(np.max(np.abs(pressure[:, 2] - stored_p[:, 2])) / np.max(np.abs(stored_p[:, 2])))
    record_property("velocity_difference", dv)
    record_property("pressure_difference", dp)
    print(name, dv, dp)
    assert dv <= THRESHOLD and dp <= THRESHOLD
