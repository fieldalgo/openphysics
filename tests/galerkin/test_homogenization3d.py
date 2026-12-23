# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.homogenization on tetrahedral cells: exact results, an exact 2D reduction, bounds and stored values.

Criteria T1-T7 were fixed before the first 3D result (docs/packages/galerkin/homogenization.md records the
measured values). The default run holds the exact checks and the levels n = 8, 16 of the cube-inclusion
studies; OPENPHYSICS_HOMOGENIZATION_FULL=1 defines n = 24 and 32, the nested monotonicity through n = 32 and the
finest-level bulk error.
"""
import os
from functools import lru_cache

import meshine
import numpy as np
import pytest
import scipy.sparse as sp

from galerkin.assembly3d import assemble_stiffness_3d
from galerkin.homogenization import (ConductivityHomogenizationResult, ElasticityHomogenization3DResult,
                                     homogenize_conductivity, homogenize_elasticity, mirror_octant_cell,
                                     mirror_quarter_cell, periodic_node_map)
from galerkin.mesh import Mesh
from galerkin.mesh3d import Mesh3D, box_mesh
from refsol import homogenization as ref

FULL = os.environ.get("OPENPHYSICS_HOMOGENIZATION_FULL") == "1"


def _rel(a, b):
    return float(np.linalg.norm(np.asarray(a) - np.asarray(b)) / np.linalg.norm(b))


def _volumes(m):
    q = m.nodes[m.tets]
    return np.abs(np.linalg.det(q[:, 1:] - q[:, :1])) / 6


def _with_regions(m, ids, names):
    return Mesh3D(m.nodes, m.tets, regions=np.asarray(ids, int), region_names=names)


def _permute_axes(m, perm):
    odd = np.linalg.det(np.eye(3)[perm]) < 0
    return Mesh3D(m.nodes[:, perm].copy(), m.tets[:, [1, 0, 2, 3]] if odd else m.tets.copy(), regions=m.regions,
                  region_names=m.region_names)


def _rot_z(theta):
    c, s = np.cos(theta), np.sin(theta)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]])


VOIGT = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]


def _rotated(c6, r):
    """Stiffness of a material whose frame maps to the global one by r (global = r local)."""
    out = np.zeros((6, 6))
    for j, (a, b) in enumerate(VOIGT):
        e = np.zeros((3, 3))
        e[a, b] = e[b, a] = 1.0 if a == b else 0.5
        el = r.T @ e @ r
        sl = c6 @ np.array([el[i, k] * (1 if i == k else 2) for i, k in VOIGT])
        sm = np.zeros((3, 3))
        for i, (p, q) in enumerate(VOIGT):
            sm[p, q] = sm[q, p] = sl[i]
        sg = r @ sm @ r.T
        out[:, j] = [sg[p, q] for p, q in VOIGT]
    return out


def _cube_cell(n):
    m = box_mesh(1, 1, 1, n, n, n)
    c = m.nodes[m.tets].mean(axis=1)
    return _with_regions(m, np.all(np.abs(c - 0.5) < 0.25, axis=1), ["matrix", "inclusion"])


def _jittered_octant():
    m = box_mesh(1, 0.625, 0.4, 3, 2, 2)
    p = m.nodes.copy()
    h = np.array([1 / 3, 0.625 / 2, 0.2])
    inner = np.all((p > 1e-12) & (p < np.array([1, 0.625, 0.4]) - 1e-12), axis=1)
    p[inner] += 0.15 * h * np.random.default_rng(0).uniform(-1, 1, (inner.sum(), 3))
    return Mesh3D(p, m.tets, regions=np.zeros(len(m.tets), int), region_names=["m"])


# ------------------------------------------------------------------------------------------- pairing
def test_node_map_3d_ties_faces_edges_and_corners():
    for n in (2, 3, 8):
        m = box_mesh(1, 1, 1, n, n, n)
        master = periodic_node_map(m)
        assert len(np.unique(master)) == n ** 3
        assert np.all(master[master] == master)
        assert np.allclose(m.nodes[master], np.where(np.isclose(m.nodes, 1.0), 0.0, m.nodes))
    bad = box_mesh(1, 1, 1, 2, 2, 2)
    moved = bad.nodes.copy()
    moved[np.flatnonzero(np.isclose(moved, [1, 0.5, 0.5]).all(axis=1)), 1] += 0.01
    with pytest.raises(ValueError, match="do not pair up"):
        periodic_node_map(Mesh3D(moved, bad.tets))


def test_mirror_octant_cell():
    full = mirror_octant_cell(_jittered_octant())
    full.check()
    assert np.allclose(full.nodes.max(axis=0), [2, 1.25, 0.8]) and _volumes(full).sum() == pytest.approx(2.0, rel=1e-14)
    assert len(full.tets) == 8 * 72 and set(full.tagged_faces) == {"x0", "x1", "y0", "y1", "z0", "z1"}
    periodic_node_map(full)


def test_refusals_3d():
    m = box_mesh(1, 1, 1, 2, 2, 2)
    with pytest.raises(ValueError, match="no plane"):
        homogenize_elasticity(m, youngs_modulus=1e9, poisson_ratio=0.3, plane="strain")
    with pytest.raises(ValueError, match="3, 3"):
        homogenize_conductivity(m, thermal_conductivity=np.eye(2))
    with pytest.raises(ValueError):
        homogenize_conductivity(Mesh3D(m.nodes, m.tets[:-1]), thermal_conductivity=1.0)


# ------------------------------------------------------------------------------------------- T1
@pytest.mark.parametrize("which", ["box", "mirrored_jittered_octant"])
def test_t1_homogeneous_cell(which):
    m = box_mesh(2, 1.25, 0.8, 4, 3, 2) if which == "box" else mirror_octant_cell(_jittered_octant())
    diag = np.linalg.norm([2, 1.25, 0.8])
    for k in (3.7, np.array([[2, .5, .2], [.5, 1, .1], [.2, .1, 1.5]])):
        r = homogenize_conductivity(m, thermal_conductivity=k)
        assert isinstance(r, ConductivityHomogenizationResult) and r.temperature.shape == (3, len(m.nodes))
        assert _rel(r.thermal_conductivity, k * np.eye(3) if np.ndim(k) == 0 else k) <= 1e-12
        assert np.abs(r.temperature).max() <= 1e-12 * diag
    r = homogenize_elasticity(m, youngs_modulus=70e9, poisson_ratio=0.33)
    assert isinstance(r, ElasticityHomogenization3DResult) and r.displacement.shape == (6, len(m.nodes), 3)
    assert _rel(r.elasticity_tensor, ref.isotropic_stiffness_3d(youngs_modulus=70e9, poisson_ratio=0.33)) <= 1e-12
    assert np.abs(r.displacement).max() <= 1e-12 * diag


# ------------------------------------------------------------------------------------------- T2
K3, F3, E3, NU3 = [1.0, 10.0, 3.0], [0.2, 0.5, 0.3], [1e9, 10e9, 3e9], [0.30, 0.25, 0.40]
L = ["l0", "l1", "l2"]


def _layer_ids(s):
    return np.where(s < 0.2, 0, np.where(s < 0.7, 1, 2))


def _laminate(which):
    base = box_mesh(1, 0.7, 0.6, 10, 3, 3)
    xs = _with_regions(base, _layer_ids(base.nodes[base.tets].mean(axis=1)[:, 0]), L)
    if which == "x_stack":
        return xs, np.eye(3)
    if which == "y_stack":
        return _permute_axes(xs, [1, 0, 2]), np.eye(3)[:, [1, 0, 2]]
    if which == "z_stack":
        return _permute_axes(xs, [2, 1, 0]), np.eye(3)[:, [2, 1, 0]]
    sq = box_mesh(1, 1, 1, 10, 10, 2)                  # the planes x - y = c are faces of the Kuhn tetrahedra
    c = sq.nodes[sq.tets].mean(axis=1)
    return _with_regions(sq, _layer_ids(np.mod(c[:, 0] - c[:, 1], 1.0)), L), _rot_z(-np.pi / 4)


@pytest.mark.parametrize("which", ["x_stack", "y_stack", "z_stack", "stripes45"])
def test_t2_laminates_are_exact(which):
    m, r = _laminate(which)
    kref = r @ ref.laminate_conductivity_3d(thermal_conductivity=K3, thickness=F3) @ r.T
    cref = _rotated(ref.laminate_stiffness_3d(youngs_modulus=E3, poisson_ratio=NU3, thickness=F3), r)
    k = homogenize_conductivity(m, thermal_conductivity=dict(zip(L, K3))).thermal_conductivity
    c = homogenize_elasticity(m, youngs_modulus=dict(zip(L, E3)), poisson_ratio=dict(zip(L, NU3))).elasticity_tensor
    assert _rel(k, kref) <= 1e-11
    assert _rel(c, cref) <= 1e-11


# ------------------------------------------------------------------------------------------- T3
def _circle_cell2d(f, h):
    a, half = np.sqrt(f / np.pi), 0.5
    n = max(4, int(np.ceil(a * np.pi / 2 / h)))
    arc = [(half + a * np.cos(t), half + a * np.sin(t)) for t in np.linspace(np.pi, 1.5 * np.pi, n + 1)]
    d = meshine.Domain(size=h)
    d.add_region("inclusion", [(half, half)] + arc)
    d.add_region("matrix", [(0, 0), (half, 0)] + arc[::-1][:-1] + [(half - a, half), (0, half)])
    q = meshine.generate(d, meshine.box_sides(0, half, 0, half))
    return mirror_quarter_cell(Mesh(q.nodes, q.triangles, {}, {}, q.regions, list(q.region_names)))


def _extrude_one_layer(m2, depth):
    """One layer of prisms, each split by global node order (conforming); the top and bottom nodes pair."""
    n = len(m2.nodes)
    nodes = np.vstack([np.column_stack([m2.nodes, np.zeros(n)]), np.column_stack([m2.nodes, np.full(n, depth)])])
    tets = np.array([t for a, b, c in np.sort(m2.triangles, axis=1)
                     for t in ([a, b, c, c + n], [a, b, b + n, c + n], [a, a + n, b + n, c + n])])
    q = nodes[tets]
    neg = np.linalg.det(q[:, 1:] - q[:, :1]) < 0
    tets[neg] = tets[neg][:, [1, 0, 2, 3]]
    return Mesh3D(nodes, tets, regions=np.repeat(m2.regions, 3), region_names=list(m2.region_names))


def test_t3_extrusion_reduces_exactly_to_the_2d_cell():
    m2 = _circle_cell2d(0.3, 0.04)
    m3 = _extrude_one_layer(m2, 0.1)
    kk = {"matrix": 1.0, "inclusion": 10.0}
    k2 = homogenize_conductivity(m2, thermal_conductivity=kk).thermal_conductivity
    k3 = homogenize_conductivity(m3, thermal_conductivity=kk).thermal_conductivity
    q = m2.nodes[m2.triangles]
    u, v = q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]
    area = 0.5 * np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0])
    kmean = np.sum(area * np.array([kk[n] for n in m2.region_names])[m2.regions]) / area.sum()
    assert _rel(k3[:2, :2], k2) <= 1e-11                                       # (a)
    assert abs(k3[2, 2] - kmean) <= 1e-12 * kmean
    assert max(abs(k3[0, 2]), abs(k3[1, 2])) <= 1e-12 * k3[2, 2]
    e, nu = {"matrix": 3e9, "inclusion": 70e9}, {"matrix": 0.35, "inclusion": 0.22}
    c3 = homogenize_elasticity(m3, youngs_modulus=e, poisson_ratio=nu).elasticity_tensor
    c2 = homogenize_elasticity(m2, youngs_modulus=e, poisson_ratio=nu, plane="strain").elasticity_tensor
    assert _rel(c3[np.ix_([0, 1, 5], [0, 1, 5])], c2) <= 1e-11               # (b) plane strain block
    mu = {k: e[k] / (2 * (1 + nu[k])) for k in e}
    km = homogenize_conductivity(m2, thermal_conductivity=mu).thermal_conductivity
    # (c) antiplane shear u_z(x, y): gamma_xz = du_z/dx, gamma_yz = du_z/dy; Voigt 4 = yz, 5 = xz
    expected = np.array([[km[1, 1], km[1, 0]], [km[0, 1], km[0, 0]]])        # C44 = K_yy, C55 = K_xx, C45 = K_xy
    assert _rel(c3[np.ix_([3, 4], [3, 4])], expected) <= 1e-11


# ------------------------------------------------------------------------------------------- T4, T5
def _e_nu(lam, mu):
    return mu * (3 * lam + 2 * mu) / (lam + mu), lam / (2 * (lam + mu))


MU = 1e9
(EM, NM), (EI, NI) = _e_nu(1e9, MU), _e_nu(10e9, MU)
LEVELS = (8, 16, 24, 32) if FULL else (8, 16)


def _equal_shear(n):
    c = homogenize_elasticity(_cube_cell(n), youngs_modulus={"matrix": EM, "inclusion": EI},
                              poisson_ratio={"matrix": NM, "inclusion": NI}).elasticity_tensor
    dev = max([abs(c[i, i] - MU) / MU for i in (3, 4, 5)]
              + [abs(c[i, i] - c[i, j] - 2 * MU) / MU for i in range(3) for j in range(3) if i != j]
              + [abs(c[i, j]) / MU for i in range(3) for j in range(3, 6)]
              + [abs(c[i, j]) / MU for i in range(3, 6) for j in range(3, 6) if i != j])
    return dev, c[:3, :3].sum() / 9


def test_t4_equal_shear_deviatoric_exact_and_bulk_upper_bound():
    cref = ref.equal_shear_stiffness_3d(youngs_modulus=(EM, EI), poisson_ratio=(NM, NI), length=(1.0, 0.5))
    exact = cref[:3, :3].sum() / 9
    rows = {n: _equal_shear(n) for n in LEVELS}
    assert all(dev <= 1e-11 for dev, _ in rows.values())
    assert all(bulk >= exact for _, bulk in rows.values())
    assert rows[16][1] < rows[8][1]
    if FULL:
        assert rows[32][1] < rows[16][1]
        assert (rows[32][1] - exact) / exact <= 5e-3


@lru_cache(maxsize=None)
def _cube_elasticity(n):
    """The composite cube cell and its homogenized elasticity: T5 reads the tensor, T6 its fields."""
    m = _cube_cell(n)
    return m, homogenize_elasticity(m, youngs_modulus={"matrix": 3e9, "inclusion": 70e9},
                                    poisson_ratio={"matrix": 0.35, "inclusion": 0.22})


def test_t5_bounds():
    lo, hi = ref.wiener_conductivity_bounds_3d(thermal_conductivity=(1.0, 10.0), length=(1.0, 0.5))
    reuss, voigt = ref.voigt_reuss_stiffness_3d(youngs_modulus=(3e9, 70e9), poisson_ratio=(0.35, 0.22),
                                                length=(1.0, 0.5))
    kxx = {}
    for n in LEVELS:
        m, elastic = _cube_elasticity(n)
        k = homogenize_conductivity(m, thermal_conductivity={"matrix": 1.0, "inclusion": 10.0}).thermal_conductivity
        ev = np.linalg.eigvalsh((k + k.T) / 2)
        assert lo <= ev.min() and ev.max() <= hi
        kxx[n] = k[0, 0]
        c = elastic.elasticity_tensor
        cs, n2 = (c + c.T) / 2, np.linalg.norm(c, 2)
        assert min(np.linalg.eigvalsh(cs - reuss).min(), np.linalg.eigvalsh(voigt - cs).min()) >= -1e-12 * n2
    if FULL:
        assert kxx[8] > kxx[16] > kxx[32]


# ------------------------------------------------------------------------------------------- T6
def _check_heat(m, k):
    r = homogenize_conductivity(m, thermal_conductivity=k)
    t = r.thermal_conductivity
    vol = _volumes(m)
    assert np.linalg.norm(t - t.T) <= 1e-12 * np.linalg.norm(t) and np.linalg.eigvalsh((t + t.T) / 2).min() > 0
    assert _rel(-np.einsum("t,jtd->dj", vol, r.heat_flux) / vol.sum(), t) <= 1e-11
    kt = (np.array([k[n] * np.eye(3) for n in m.region_names])[m.regions] if isinstance(k, dict)
          else np.broadcast_to(np.asarray(k, float), (len(m.tets), 3, 3)))
    a = sp.csr_array(assemble_stiffness_3d(Mesh3D(m.nodes, m.tets), kt))
    res = a @ (m.nodes + r.temperature.T)
    master = periodic_node_map(m)
    ind, col = np.unique(master, return_inverse=True)
    red = np.zeros((len(ind), 3))
    np.add.at(red, col, res)
    assert np.abs(red).max() <= 1e-12 * abs(a).sum(axis=1).max() * np.linalg.norm(m.nodes.max(0) - m.nodes.min(0))


def _check_elastic(m, r):
    c = r.elasticity_tensor
    vol = _volumes(m)
    assert np.linalg.norm(c - c.T) <= 1e-12 * np.linalg.norm(c) and np.linalg.eigvalsh((c + c.T) / 2).min() > 0
    assert _rel(np.einsum("t,jti->ij", vol, r.stress) / vol.sum(), c) <= 1e-11


def test_t6_consistency():
    _check_heat(box_mesh(2, 1.25, 0.8, 4, 3, 2), np.array([[2, .5, .2], [.5, 1, .1], [.2, .1, 1.5]]))
    stripes, _ = _laminate("stripes45")
    _check_heat(stripes, dict(zip(L, K3)))
    _check_elastic(stripes, homogenize_elasticity(stripes, youngs_modulus=dict(zip(L, E3)),
                                                  poisson_ratio=dict(zip(L, NU3))))
    cube, elastic = _cube_elasticity(16)
    _check_heat(cube, {"matrix": 1.0, "inclusion": 10.0})
    _check_elastic(cube, elastic)


# ------------------------------------------------------------------------------------------- T7
#: scikit-fem 12.0.2 (BSD-3-Clause), stored before the 3D code of galerkin.homogenization existed, by a script
#: that imports only NumPy, SciPy and scikit-fem: it builds the Kuhn subdivision of the 8^3 grid itself (3072
#: tetrahedra; the cubes of box_mesh), assembles with MeshTet, ElementTetP1 and ElementVector, and ties the periodic
#: nodes by grid index in SciPy. Regions by centroid: the centred cube of side 0.5 (384 tetrahedra) and the sphere of
#: volume fraction 0.2 (672 tetrahedra).
SKFEM = {
    "cube": [[1.3822393989191122, 0.0001777359340447114, 0.0001777359340435986],
             [0.00017773593404533244, 1.382239398919109, 0.00017773593404327506],
             [0.0001777359340456924, 0.00017773593404461253, 1.3822393989191095]],
    "cube_anisotropic_matrix": [[2.4975710387948693, 0.49943345692115904, -0.00024326336159963442],
                                [0.49943345692116203, 1.402399517334788, -9.05673532138225e-05],
                                [-0.0002432633615964755, -9.056735321266197e-05, 1.9685927024663372]],
    "sphere_elasticity": [
        [8093706460.188033, 3168487539.011893, 3168487539.0118957, 6041332.049436806, 16063559.226751203,
         16063559.226746177],
        [3168487539.0118957, 8093706460.188066, 3168487539.011897, 16063559.226760536, 6041332.049432772,
         16063559.226773096],
        [3168487539.0118847, 3168487539.0118833, 8093706460.1881, 16063559.22677709, 16063559.226776866,
         6041332.049424076],
        [6041332.049428385, 16063559.226760097, 16063559.226787087, 1836404368.7115192, 21642384.612146925,
         21642384.612140514],
        [16063559.226743814, 6041332.049430542, 16063559.226788446, 21642384.61214924, 1836404368.7115145,
         21642384.612124853],
        [16063559.226745874, 16063559.226770137, 6041332.049436359, 21642384.612141103, 21642384.612131853,
         1836404368.7115068]],
}
SPHERE_RADIUS = 0.362783167859781


def test_t7_matches_stored_scikit_fem_values():
    m = _cube_cell(8)
    assert m.regions.sum() == 384
    k = homogenize_conductivity(m, thermal_conductivity={"matrix": 1.0, "inclusion": 10.0}).thermal_conductivity
    assert _rel(k, SKFEM["cube"]) <= 1e-10
    aniso = np.array([[2.0, 0.5, 0.0], [0.5, 1.0, 0.0], [0.0, 0.0, 1.5]])
    k = homogenize_conductivity(m, thermal_conductivity={"matrix": aniso, "inclusion": 10.0}).thermal_conductivity
    assert _rel(k, SKFEM["cube_anisotropic_matrix"]) <= 1e-10
    b = box_mesh(1, 1, 1, 8, 8, 8)
    s = _with_regions(b, np.linalg.norm(b.nodes[b.tets].mean(axis=1) - 0.5, axis=1) < SPHERE_RADIUS,
                      ["matrix", "inclusion"])
    assert s.regions.sum() == 672
    c = homogenize_elasticity(s, youngs_modulus={"matrix": 3e9, "inclusion": 70e9},
                              poisson_ratio={"matrix": 0.35, "inclusion": 0.22}).elasticity_tensor
    assert _rel(c, SKFEM["sphere_elasticity"]) <= 1e-10


@pytest.mark.parametrize("shift", [2.0 ** -3, 4.0])
def test_a_cell_far_from_the_origin_gives_the_same_result(shift):
    """As in 2D: a 3 um cell on a grid of 2^-21 m, moved exactly; only the engine can make a difference."""
    def results(at):
        base = box_mesh(6.0, 6.0, 6.0, 6, 6, 6)
        c = base.nodes[base.tets].mean(axis=1)
        inside = np.linalg.norm(c - 3.0, axis=1) < 1.9
        m = _with_regions(Mesh3D(np.round(base.nodes) * 2.0 ** -21 + at * np.array([1.0, -0.5, 0.25]), base.tets, {}),
                          inside, ["matrix", "inclusion"])
        k = homogenize_conductivity(m, thermal_conductivity={"matrix": 0.2, "inclusion": 400.0})
        e = homogenize_elasticity(m, youngs_modulus={"matrix": 3e9, "inclusion": 70e9},
                                  poisson_ratio={"matrix": 0.35, "inclusion": 0.22})
        return k.thermal_conductivity, k.temperature, k.heat_flux, e.elasticity_tensor, e.displacement, e.stress
    for far, near in zip(results(shift), results(0.0)):
        assert _rel(far, near) <= 1e-12
