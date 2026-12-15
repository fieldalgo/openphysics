# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes and closed-form references of the 3D vibro-acoustic checks.

- ``two_region_box``: ``box_mesh`` cut at x = x_cut into a solid ("solid", x < x_cut) and a fluid ("fluid"),
  each box face tag split into "<tag>_solid" and "<tag>_fluid" by the owning tetrahedron.
- ``rod_column``: the exact 1D answer of an elastic rod (constrained modulus, lateral rollers) driven by a
  traction at x = 0 and coupled at x = Ls to a fluid column ending in a rigid wall or an anechoic end.
- ``octant_two_shells``: an octant of a spherical shell 0.1 < r < 0.5 cut at r = 0.2 into a solid ("solid")
  and a fluid ("fluid") shell; ``sphere_shells`` its exact radial answer with a traction-free inner surface
  and a prescribed outer pressure.
- ``clamped_column_modes``: the exact coupled frequencies of a clamped rod and a rigid-ended fluid column.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.special import spherical_jn, spherical_yn

from galerkin.mesh3d import Mesh3D, box_mesh

ALUMINIUM = dict(youngs_modulus=70e9, poisson_ratio=0.33, mass_density=2700.0)
POLYMER = dict(youngs_modulus=3e9, poisson_ratio=0.35, mass_density=1200.0)
WATER = dict(mass_density=1000.0, speed_of_sound=1500.0)
ROD_LENGTH, COLUMN_LENGTH = 0.5, 1.0
INNER, CUT, OUTER = 0.1, 0.2, 0.5


def lame(young, poisson):
    """(lambda, mu, constrained modulus lambda + 2 mu) in Pa."""
    lam = young * poisson / ((1 + poisson) * (1 - 2 * poisson))
    mu = young / (2 * (1 + poisson))
    return lam, mu, lam + 2 * mu


def _owners(nodes, tets, faces):
    """Index of the tetrahedron owning each exterior face (F, 3)."""
    n = np.int64(len(nodes))
    keys, owner = [], []
    for local in ((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)):
        tri = np.sort(tets[:, local], axis=1).astype(np.int64)
        keys.append((tri[:, 0] * n + tri[:, 1]) * n + tri[:, 2])
        owner.append(np.arange(len(tets)))
    keys, owner = np.concatenate(keys), np.concatenate(owner)
    order = np.argsort(keys)
    keys, owner = keys[order], owner[order]
    tri = np.sort(faces, axis=1).astype(np.int64)
    return owner[np.searchsorted(keys, (tri[:, 0] * n + tri[:, 1]) * n + tri[:, 2])]


def split_by_region(nodes, tets, regions, names, tagged_faces):
    """A Mesh3D with every face tag split into "<tag>_<region name>" (empty parts dropped)."""
    tags = {}
    for tag, faces in tagged_faces.items():
        owner_region = regions[_owners(nodes, tets, faces)]
        for index, name in enumerate(names):
            part = faces[owner_region == index]
            if len(part):
                tags[f"{tag}_{name}"] = part
    return Mesh3D(nodes, tets, regions=regions, region_names=list(names), tagged_faces=tags)


def layered_box(lx, ly, lz, nx, ny, nz, cuts, names, *, shear=None):
    """Box with regions between successive x cuts (tetrahedron centroids), named ``names``; optional shear
    (callable nodes -> nodes) applied after the regions are set."""
    block = box_mesh(lx, ly, lz, nx, ny, nz)
    regions = np.searchsorted(np.asarray(cuts), block.nodes[block.tets, 0].mean(axis=1))
    nodes = block.nodes if shear is None else shear(block.nodes.copy())
    return split_by_region(nodes, block.tets, regions, names, block.tagged_faces)


def two_region_box(lx, ly, lz, nx, ny, nz, x_cut, *, shear=None):
    """Box cut at x = x_cut: region 0 "solid" below, 1 "fluid" above; optional affine shear of the nodes
    (callable nodes -> nodes) applied after the regions are set."""
    block = box_mesh(lx, ly, lz, nx, ny, nz)
    regions = (block.nodes[block.tets, 0].mean(axis=1) > x_cut).astype(int)
    nodes = block.nodes if shear is None else shear(block.nodes.copy())
    return split_by_region(nodes, block.tets, regions, ("solid", "fluid"), block.tagged_faces)


def rod_column(x, *, frequency, end, traction=1.0, solid=ALUMINIUM, fluid=WATER, rod_length=ROD_LENGTH,
               column_length=COLUMN_LENGTH):
    """(u_x on x <= Ls, p on x >= Ls) at points x for a traction vector (traction, 0, 0) Pa on the face
    x = 0 (sigma_xx(0) = -traction); end "rigid" (p' = 0) or "anechoic" (p' = i k p) at Ls + Lf."""
    lam, mu, modulus = lame(solid["youngs_modulus"], solid["poisson_ratio"])
    omega = 2 * np.pi * frequency
    ks = omega / np.sqrt(modulus / solid["mass_density"])
    k = omega / fluid["speed_of_sound"]
    rho = fluid["mass_density"]
    ls, lf = rod_length, column_length
    a = np.zeros((4, 4), dtype=complex)
    b = np.zeros(4, dtype=complex)
    # u = A cos ks x + B sin ks x;  p = C e^{ik(x - Ls)} + D e^{-ik(x - Ls)}
    a[0] = [0, modulus * ks, 0, 0]
    b[0] = -traction
    a[1] = [-modulus * ks * np.sin(ks * ls), modulus * ks * np.cos(ks * ls), 1, 1]
    a[2] = [-omega ** 2 * rho * np.cos(ks * ls), -omega ** 2 * rho * np.sin(ks * ls), 1j * k, -1j * k]
    e = np.exp(1j * k * lf)
    if end == "rigid":
        a[3] = [0, 0, 1j * k * e, -1j * k / e]
    elif end == "anechoic":
        a[3] = [0, 0, 0, -2j * k / e]
    else:
        raise ValueError(end)
    coef = np.linalg.solve(a, b)
    x = np.asarray(x, dtype=float)
    u = coef[0] * np.cos(ks * x) + coef[1] * np.sin(ks * x)
    p = coef[2] * np.exp(1j * k * (x - ls)) + coef[3] * np.exp(-1j * k * (x - ls))
    return u, p


def clamped_column_modes(count, *, solid=ALUMINIUM, fluid=WATER, rod_length=ROD_LENGTH,
                         column_length=COLUMN_LENGTH, limit=20000.0):
    """The ``count`` lowest nonzero coupled frequencies (Hz): rod clamped at x = 0, rigid fluid end."""
    _, _, modulus = lame(solid["youngs_modulus"], solid["poisson_ratio"])
    cp = np.sqrt(modulus / solid["mass_density"])
    c, rho = fluid["speed_of_sound"], fluid["mass_density"]

    def det(f):
        omega = 2 * np.pi * f
        ks, k = omega / cp, omega / c
        return (modulus * ks * np.cos(ks * rod_length) * k * np.sin(k * column_length)
                + np.cos(k * column_length) * omega ** 2 * rho * np.sin(ks * rod_length))

    grid = np.linspace(1.0, limit, 200001)
    values = det(grid)
    roots = [brentq(det, grid[i], grid[i + 1], xtol=1e-12, rtol=1e-15)
             for i in np.flatnonzero(np.sign(values[:-1]) != np.sign(values[1:]))]
    return np.array(roots[:count])


def octant_two_shells(n, m):
    """Octant of the shell INNER < r < OUTER: three cube-corner patches of n x n cells mapped to the unit
    sphere, m radial layers (m a multiple of 4 so r = CUT is a layer), each hexahedron split around its centre
    into 12 tetrahedra; region "solid" for r < CUT, "fluid" beyond. Tags "inner_solid", "outer_fluid" and the
    symmetry planes "x0_solid", "x0_fluid", ... ."""
    if m % 4:
        raise ValueError("m must be a multiple of 4")
    grid = np.linspace(0.0, 1.0, n + 1)
    points, index, patches = [], {}, []
    for axis in range(3):
        ids = np.empty((n + 1, n + 1), dtype=int)
        for i, u in enumerate(grid):
            for j, v in enumerate(grid):
                q = [0.0, 0.0, 0.0]
                q[axis] = 1.0
                others = [a for a in range(3) if a != axis]
                q[others[0]], q[others[1]] = u, v
                key = tuple(q)
                if key not in index:
                    index[key] = len(points)
                    points.append(key)
                ids[i, j] = index[key]
        patches.append(ids)
    q = np.array(points)
    d = q / np.linalg.norm(q, axis=1)[:, None]
    ns = len(d)
    radii = INNER + (OUTER - INNER) * np.arange(m + 1) / m
    nodes = np.vstack([d * r for r in radii])
    tets, centres, layers = [], [], []
    faces_of_hex = ((0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))
    for ids in patches:
        for i in range(n):
            for j in range(n):
                s4 = (ids[i, j], ids[i + 1, j], ids[i + 1, j + 1], ids[i, j + 1])
                for layer in range(m):
                    hexv = [layer * ns + s for s in s4] + [(layer + 1) * ns + s for s in s4]
                    centre = len(nodes) + len(centres)
                    centres.append(nodes[hexv].mean(axis=0))
                    for face in faces_of_hex:
                        quad = [hexv[k] for k in face]
                        lo = int(np.argmin(quad))
                        quad = quad[lo:] + quad[:lo]
                        tets.append((centre, quad[0], quad[1], quad[2]))
                        tets.append((centre, quad[0], quad[2], quad[3]))
                        layers += [layer, layer]
    nodes = np.vstack([nodes, np.array(centres)])
    tets = np.array(tets)
    p = nodes[tets]
    vol = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0])
    flip = vol < 0
    tets[flip, 2], tets[flip, 3] = tets[flip, 3].copy(), tets[flip, 2].copy()
    regions = (np.array(layers) >= m // 4).astype(int)            # radii[m // 4] = CUT
    faces = np.concatenate([tets[:, [1, 2, 3]], tets[:, [0, 3, 2]], tets[:, [0, 1, 3]], tets[:, [0, 2, 1]]])
    key = np.sort(faces, axis=1)
    _, inverse, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    faces = faces[counts[inverse.ravel()] == 1]
    r = np.linalg.norm(nodes[faces], axis=2)
    xyz = nodes[faces]
    tags = {"inner": np.all(np.abs(r - INNER) <= 1e-12, axis=1), "outer": np.all(np.abs(r - OUTER) <= 1e-12, axis=1),
            "x0": np.all(xyz[:, :, 0] == 0.0, axis=1), "y0": np.all(xyz[:, :, 1] == 0.0, axis=1),
            "z0": np.all(xyz[:, :, 2] == 0.0, axis=1)}
    assert np.all(sum(t.astype(int) for t in tags.values()) == 1)
    return split_by_region(nodes, tets, regions, ("solid", "fluid"), {k: faces[v] for k, v in tags.items()})


def sphere_shells(r, *, frequency, outer_pressure=1.0, solid=POLYMER, fluid=WATER):
    """(u_r for INNER <= r <= CUT, p for CUT <= r <= OUTER) of the radial problem: traction-free r = INNER,
    sigma_rr(CUT) = -p(CUT), p'(CUT) = omega^2 rho u_r(CUT), p(OUTER) = outer_pressure."""
    lam, mu, modulus = lame(solid["youngs_modulus"], solid["poisson_ratio"])
    omega = 2 * np.pi * frequency
    ks = omega / np.sqrt(modulus / solid["mass_density"])
    k = omega / fluid["speed_of_sound"]
    rho = fluid["mass_density"]

    def disp(x):
        return np.array([spherical_jn(1, ks * x), spherical_yn(1, ks * x)])

    def stress(x):
        d = ks * np.array([spherical_jn(1, ks * x, True), spherical_yn(1, ks * x, True)])
        return modulus * d + 2 * lam * disp(x) / x

    a = np.zeros((4, 4))
    b = np.zeros(4)
    a[0, :2] = stress(INNER)
    a[1, :2] = stress(CUT)
    a[1, 2:] = [spherical_jn(0, k * CUT), spherical_yn(0, k * CUT)]
    a[2, :2] = -omega ** 2 * rho * disp(CUT)
    a[2, 2:] = [k * spherical_jn(0, k * CUT, True), k * spherical_yn(0, k * CUT, True)]
    a[3, 2:] = [spherical_jn(0, k * OUTER), spherical_yn(0, k * OUTER)]
    b[3] = outer_pressure
    coef = np.linalg.solve(a, b)
    r = np.asarray(r, dtype=float)
    u = coef[0] * spherical_jn(1, ks * r) + coef[1] * spherical_yn(1, ks * r)
    p = coef[2] * spherical_jn(0, k * r) + coef[3] * spherical_yn(0, k * r)
    return u, p
