# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""simcase.solve_transient_heat3d and simcase.solve_electric3d, the mesh-level solves of Studio's CAD
transient, electric and Joule routes (cad_document_v10.md section 9), against closed forms on a box
of tetrahedra (six per cube), where P1 is exact for the linear and uniform fields used here:

- a bar of conductivity sigma between two fixed potentials carries I = sigma A V / L, and its Joule
  power is V I; a block of another region with no conductivity, joined to it, carries no current;
- an insulated bar with a uniform source warms at q / (rho c) exactly under backward Euler;
- a fixed face at another temperature than the initial one (a step at t_0) is accepted when the
  initial temperature of its nodes is the fixed value.
"""
import numpy as np
import pytest

import simcase


def box(nx, ny, nz, size, regions=None):
    """A Kuhn-subdivided box: nodes (m), tetrahedra, regions (by the cube's x index through
    ``regions``) and its six faces' triangles by name (x0, x1, y0, y1, z0, z1)."""
    lx, ly, lz = size
    g = np.stack(np.meshgrid(np.linspace(0, lx, nx + 1), np.linspace(0, ly, ny + 1), np.linspace(0, lz, nz + 1),
                             indexing="ij"), axis=-1).reshape(-1, 3)
    idx = lambda i, j, k: (i * (ny + 1) + j) * (nz + 1) + k
    paths = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    tets, reg = [], []
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                for p in paths:
                    c = [i, j, k]
                    t = [idx(*c)]
                    for axis in p:
                        c[axis] += 1
                        t.append(idx(*c))
                    tets.append(t)
                    reg.append(0 if regions is None else regions(i))
    tets = np.array(tets)
    p = g[tets]
    flip = np.linalg.det(p[:, 1:] - p[:, :1]) < 0
    tets[flip] = tets[flip][:, [0, 2, 1, 3]]
    faces = {}
    for name, axis, value in (("x0", 0, 0.0), ("x1", 0, lx), ("y0", 1, 0.0), ("y1", 1, ly), ("z0", 2, 0.0), ("z1", 2, lz)):
        faces[name] = outward(g, tets, np.isclose(g[:, axis], value))
    return g, tets, np.array(reg), faces


def outward(g, tets, on):
    """The faces of ``tets`` whose three nodes are all ``on``, wound with the normal away from the
    tetrahedron's fourth node."""
    tri = []
    for t in tets:
        for skip in range(4):
            f = [v for n, v in enumerate(t) if n != skip]
            if on[f].all():
                a, b, c = g[f]
                if np.dot(np.cross(b - a, c - a), g[t[skip]] - a) > 0:
                    f = [f[0], f[2], f[1]]
                tri.append(f)
    return np.array(tri)


def mesh_of(g, tets, reg, names, faces):
    return simcase.mesh3d_from_mesher(dict(nodes=g, tetrahedra=tets, regions=reg, region_names=names,
                                           boundary_faces=faces))


def by_region(g, tets, reg, faces, names):
    """Each face name split by the region of its tetrahedra: <name>_<region name>."""
    out = {}
    for f, tri in faces.items():
        for r, name in enumerate(names):
            mine = outward(g, tets[reg == r], np.isin(np.arange(len(g)), np.unique(tri)))
            keep = [t for t in mine if set(t) <= set(np.unique(tri))]
            if keep:
                out[f"{f}_{name}"] = np.array(keep)
    return out


def test_a_bar_carries_sigma_a_v_over_l_and_an_insulating_block_carries_nothing():
    # a 20 x 5 x 5 mm bar (z below 5 mm) under a 5 mm board (z above), joined; potentials on the bar's ends
    L, A, sigma, V = 0.02, 0.005 * 0.005, 1e5, 0.1
    g, tets, reg, faces = box(4, 2, 4, (L, 0.005, 0.01))
    reg = np.array([0 if g[t, 2].mean() < 0.005 else 1 for t in tets])
    faces = by_region(g, tets, reg, faces, ["bar", "board"])
    mesh = mesh_of(g, tets, reg, ["bar", "board"], faces)
    solution, version = simcase.solve_electric3d(mesh, {"x0_bar": V, "x1_bar": 0.0}, {"bar": sigma, "board": None})
    I = sigma * A * V / L
    assert solution.inward_current["x0_bar"] == pytest.approx(I, rel=1e-9)
    assert solution.inward_current["x1_bar"] == pytest.approx(-I, rel=1e-9)
    assert solution.joule_power == pytest.approx(V * I, rel=1e-9)
    assert solution.inward_electric_power == pytest.approx(V * I, rel=1e-9)
    assert not solution.conducting[reg == 1].any() and solution.conducting[reg == 0].all()
    assert np.all(solution.joule_power_density[reg == 1] == 0)
    board_only = np.setdiff1d(np.unique(tets[reg == 1]), np.unique(tets[reg == 0]))
    assert np.isnan(solution.electric_potential[board_only]).all()
    assert isinstance(version, str)



def reference_faces(sub_tets, xyz, local, tagged_faces):
    """The face loop that simcase.joule3d._conducting_faces replaced, kept here as its reference: each exterior
    face of the conducting sub-mesh, named by ``tagged_faces`` where it has a name, else INSULATING, wound so
    that the opposite vertex lies on its inner side."""
    from simcase.joule3d import INSULATING
    opposite = ((1, 2, 3, 0), (0, 3, 2, 1), (0, 1, 3, 2), (0, 2, 1, 3))
    count, wound = {}, {}
    for t in sub_tets:
        for a, b, c, d in opposite:
            f = (t[a], t[b], t[c])
            key = tuple(sorted(f))
            count[key] = count.get(key, 0) + 1
            p0, p1, p2 = xyz[list(f)]
            out = np.dot(np.cross(p1 - p0, p2 - p0), xyz[t[d]] - p0) < 0
            wound[key] = f if out else (f[0], f[2], f[1])
    exterior = {k for k, n in count.items() if n == 1}
    faces, named = {}, set()
    for name, tri in tagged_faces.items():
        tri = np.asarray(tri, dtype=np.int64)
        mine = [local[f] for f in tri if (local[f] >= 0).all() and tuple(sorted(local[f])) in exterior]
        if mine:
            faces[name] = np.array(mine, dtype=np.int64)
            named |= {tuple(sorted(f)) for f in mine}
    rest = [wound[k] for k in sorted(exterior - named)]
    if rest:
        faces[INSULATING] = np.array(rest, dtype=np.int64)
    return faces


@pytest.mark.parametrize("conducting", [(0,), (1,), (0, 1)])
def test_the_conducting_faces_are_the_reference_loops(conducting):
    """solve_electric3d's sub-mesh faces (simcase.joule3d._conducting_faces): the same names, faces, order and
    windings as the loop they replaced, on a bar under a board with either or both conducting."""
    from simcase.joule3d import _conducting_faces
    g, tets, reg, faces = box(6, 3, 4, (0.02, 0.005, 0.01))
    reg = np.array([0 if g[t, 2].mean() < 0.005 else 1 for t in tets])
    faces = by_region(g, tets, reg, faces, ["bar", "board"])
    mesh = mesh_of(g, tets, reg, ["bar", "board"], faces)
    all_tets = np.asarray(mesh.tets, dtype=np.int64)
    keep = np.isin(np.asarray(mesh.regions), conducting)
    used = np.unique(all_tets[keep])
    local = np.full(mesh.num_nodes, -1, dtype=np.int64)
    local[used] = np.arange(len(used))
    sub = local[all_tets[keep]]
    xyz = np.asarray(mesh.nodes, dtype=float)[used]
    want = reference_faces(sub, xyz, local, mesh.tagged_faces)
    got = _conducting_faces(sub, xyz, local, mesh.tagged_faces)
    assert list(got) == list(want)
    for name in want:
        assert got[name].dtype == want[name].dtype and np.array_equal(got[name], want[name]), name

def test_no_conducting_region_and_a_terminal_on_an_insulator_are_refused():
    g, tets, reg, faces = box(2, 1, 1, (0.02, 0.01, 0.01))
    mesh = mesh_of(g, tets, reg, ["bar"], faces)
    with pytest.raises(ValueError, match="no region conducts"):
        simcase.solve_electric3d(mesh, {"x0": 1.0, "x1": 0.0}, {"bar": None})
    g, tets, reg, faces = box(2, 1, 1, (0.02, 0.01, 0.01), regions=lambda i: i)
    faces = by_region(g, tets, reg, faces, ["a", "b"])
    mesh = mesh_of(g, tets, reg, ["a", "b"], faces)
    with pytest.raises(ValueError, match="not on a conducting region"):
        simcase.solve_electric3d(mesh, {"x0_a": 1.0, "x1_b": 0.0}, {"a": 1e5})


def test_an_insulated_bar_with_a_source_warms_at_q_over_rho_c():
    g, tets, reg, faces = box(4, 2, 2, (0.02, 0.005, 0.01))
    mesh = mesh_of(g, tets, reg, ["bar"], faces)
    q, rho_c, T0 = 2.5e6, 1e6, 300.0
    times = np.linspace(0.0, 4.0, 9)
    solution, version, level = simcase.solve_transient_heat3d(
        mesh, times, np.full(mesh.num_nodes, T0), {}, {"bar": 10.0}, {"bar": rho_c}, heat_source_density=q)
    expected = T0 + q * times / rho_c
    assert np.allclose(solution.temperature, expected[:, None], rtol=1e-12, atol=0)
    assert level.shape == (8,) and float(level.max()) <= 1e-6 * 310.0


def test_a_step_at_t0_is_accepted_with_the_fixed_value_on_its_nodes():
    g, tets, reg, faces = box(6, 1, 1, (0.006, 0.002, 0.002))
    mesh = mesh_of(g, tets, reg, ["slab"], faces)
    fixed = {int(n): 400.0 for n in np.unique(faces["x0"])}
    initial = np.full(mesh.num_nodes, 300.0)
    initial[list(fixed)] = 400.0
    solution, _version, _level = simcase.solve_transient_heat3d(mesh, np.linspace(0, 0.5, 11), initial, fixed,
                                                                {"slab": 10.0}, {"slab": 1e6})
    T = np.asarray(solution.temperature)
    far = np.unique(faces["x1"])
    assert T[0, far].max() == 300.0 and T[-1, far].min() > 300.0
    assert np.all(T[:, list(fixed)] == 400.0)


def test_a_failed_interval_balance_names_its_interval(monkeypatch):
    import galerkin.transient_heat3d as gt
    g, tets, reg, faces = box(2, 1, 1, (0.02, 0.01, 0.01))
    mesh = mesh_of(g, tets, reg, ["bar"], faces)
    real = gt.solve_transient_heat_3d

    def skewed(*args, **kwargs):
        import dataclasses
        s = real(*args, **kwargs)
        storage = np.array(s.heat_storage_rate)
        storage[1] += 1.0                       # one interval's ledger off by 1 W per node
        return dataclasses.replace(s, heat_storage_rate=storage)
    monkeypatch.setattr(gt, "solve_transient_heat_3d", skewed)
    with pytest.raises(ValueError) as caught:
        simcase.solve_transient_heat3d(mesh, np.linspace(0, 1, 4), np.full(mesh.num_nodes, 300.0), {},
                                       {"bar": 10.0}, {"bar": 1e6}, heat_source_density=1e3)
    assert caught.value.interval == 1 and caught.value.balance_error > 1e-6
