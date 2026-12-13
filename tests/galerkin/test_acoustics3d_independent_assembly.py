# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.acoustics3d without a PML against an independent assembly of the same discrete problem.

The test assembles the Helmholtz system itself, with NumPy only and nothing from galerkin but the meshes:
P1 element matrices from their closed forms, P2 (ten-node) element and six-node face matrices by exact
integration of barycentric monomials, int lam^a dV = 6 V a! / (|a| + 3)! and int mu^a dS = 2 A a! / (|a| + 2)!,
the edge node of each local position identified by its coordinates (the midpoint of two vertices). Then

- driven solve: the pressure galerkin returns must solve the independent system to rounding, a normwise
  backward error ||A p - b||_inf / (||A||_inf ||p||_inf + ||b||_inf) <= 1e-12 on the free rows, and equal the
  prescribed value exactly on the prescribed nodes;
- mode solve: every returned pair (omega^2, phi) must have the eigen-residual
  ||K phi - omega^2 M phi||_inf / ((||K||_inf + omega_max^2 ||M||_inf) ||phi||_inf) <= 1e-10 on the free rows,
  omega^2 equal to the Rayleigh quotient of phi within 1e-10 omega_max^2, unit modal mass phi^T M phi within
  1e-10, and phi = 0 exactly on the pressure-released nodes.

The bounds are ratios of norms, so they hold whatever the last bits of a CPU's kernels: a backward-stable
sparse LU leaves a backward error of order n eps (about 1e-14 here), and ARPACK at its default tolerance
(machine precision) an eigen-residual of the same order. A change of 1e-6 relative to any one term of the
discrete problem leaves a residual about 1e-6 times that term's share of the row, orders of magnitude above
the bounds. The cases use two regions, complex velocities and impedances on several tags and a complex
prescribed pressure, so that each input path enters the residual.
"""
from math import factorial

import numpy as np
import pytest

from galerkin.acoustics3d import solve_acoustic_modes_3d, solve_acoustic_pressure_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

DRIVEN_BOUND = 1e-12
MODE_BOUND = 1e-10

BOX = (1.0, 0.5, 0.4)
CELLS = (6, 3, 2)
FREQUENCY = 200.0                                         # k h about 0.6 in the air region
DENSITY = {"air": 1.2, "gas": 2.5}                        # kg/m^3
SPEED = {"air": 343.0, "gas": 600.0}                      # m/s
VELOCITY = {"x0": (1.0 - 0.5j) * 1e-3, "y0": (-0.3 + 0.8j) * 1e-3}            # m/s
IMPEDANCE = {"x1": 1.2 * 343.0 * (0.7 + 0.4j), "y1": 2.0 * 1.2 * 343.0}      # Pa s/m
PRESSURE = {"z1": 0.3 - 0.2j}                             # Pa
RELEASED = {"x1": 0.0, "z1": 0.0}


# ------------------------------------------------------------------------------------------- the mesh

def two_region_box(order):
    """box_mesh's tetrahedra, those with centroid x < 0.5 in "air" and the rest in "gas"."""
    box = box_mesh(*BOX, *CELLS)
    centroid_x = box.nodes[box.tets].mean(axis=1)[:, 0]
    mesh = Mesh3D(box.nodes, box.tets, regions=(centroid_x >= 0.5 * BOX[0]).astype(int),
                  region_names=["air", "gas"], tagged_faces=dict(box.tagged_faces))
    return mesh if order == 1 else QuadraticMesh3D.from_mesh(mesh)


def linear_of(mesh):
    return mesh if isinstance(mesh, Mesh3D) else mesh.linear_mesh


def per_tet(mesh, table):
    linear = linear_of(mesh)
    names = list(linear.region_names)
    return np.array([table[names[r]] for r in linear.regions], dtype=float)


# ------------------------------------------------------------------------- exact barycentric integrals

def monomial_integral(exponents, dim):
    """int lam^a over the unit-measure simplex of dimension dim (lam has dim + 1 components)."""
    return factorial(dim) * np.prod([factorial(k) for k in exponents]) / factorial(sum(exponents) + dim)


def lagrange_basis(pairs, nvert):
    """Quadratic Lagrange basis as {exponent tuple: coefficient}: vertices lam_i (2 lam_i - 1), then
    4 lam_a lam_b for each (a, b) in pairs, in the order of pairs."""
    basis = []
    for i in range(nvert):
        e2, e1 = [0] * nvert, [0] * nvert
        e2[i], e1[i] = 2, 1
        basis.append({tuple(e2): 2.0, tuple(e1): -1.0})
    for a, b in pairs:
        e = [0] * nvert
        e[a] += 1
        e[b] += 1
        basis.append({tuple(e): 4.0})
    return basis


def poly_product_integral(p, q, dim):
    return sum(cp * cq * monomial_integral([x + y for x, y in zip(ep, eq)], dim)
               for ep, cp in p.items() for eq, cq in q.items())


def poly_derivative(p, k):
    out = {}
    for e, c in p.items():
        if e[k]:
            d = list(e)
            d[k] -= 1
            out[tuple(d)] = out.get(tuple(d), 0.0) + c * e[k]
    return out


def quadratic_tables(pairs, nvert):
    """Mass (n, n) per unit measure and, for tetrahedra, S (n, n, 4, 4) = int dphi_i/dlam_k dphi_j/dlam_l per
    unit volume."""
    dim = nvert - 1
    basis = lagrange_basis(pairs, nvert)
    n = len(basis)
    mass = np.array([[poly_product_integral(basis[i], basis[j], dim) for j in range(n)] for i in range(n)])
    load = np.array([sum(c * monomial_integral(e, dim) for e, c in p.items()) for p in basis])
    if nvert != 4:
        return mass, load, None
    deriv = [[poly_derivative(p, k) for k in range(4)] for p in basis]
    s = np.zeros((n, n, 4, 4))
    for i in range(n):
        for j in range(n):
            for k in range(4):
                for m in range(4):
                    s[i, j, k, m] = poly_product_integral(deriv[i][k], deriv[j][m], dim)
    return mass, load, s


def edge_pairs(nodes, cells, nvert):
    """(C, n - nvert, 2) vertex pairs of each edge node, found as the midpoint of two of the cell's vertices."""
    vert = nodes[cells[:, :nvert]]                                          # (C, nvert, 3)
    candidates = [(a, b) for a in range(nvert) for b in range(a + 1, nvert)]
    mids = np.stack([(vert[:, a] + vert[:, b]) / 2 for a, b in candidates], axis=1)
    out = []
    for j in range(nvert, cells.shape[1]):
        dist = np.linalg.norm(mids - nodes[cells[:, j]][:, None, :], axis=2)
        best = np.argmin(dist, axis=1)
        scale = np.linalg.norm(vert[:, 1] - vert[:, 0], axis=1)
        assert np.all(dist[np.arange(len(cells)), best] <= 1e-12 * scale)
        out.append(np.array(candidates)[best])
    return np.stack(out, axis=1)


def barycentric_gradients(points):
    """(T, 4, 3) gradients of the barycentric coordinates and (T,) volumes of tetrahedra (T, 4, 3)."""
    t = np.concatenate([np.ones(points.shape[:2] + (1,)), points], axis=2)   # rows (1, x, y, z)
    inv = np.linalg.inv(t)                                                   # lam_k(x) = (1, x) . inv[:, k]
    return np.transpose(inv[:, 1:, :], (0, 2, 1)), np.abs(np.linalg.det(t)) / 6.0


# --------------------------------------------------------------------------- the independent assembly

def element_matrices(mesh):
    """Element stiffness int grad phi_i . grad phi_j and mass int phi_i phi_j, (T, n, n) each."""
    linear = linear_of(mesh)
    grads, volume = barycentric_gradients(linear.nodes[linear.tets])
    if mesh is linear:
        k = volume[:, None, None] * np.einsum("tid,tjd->tij", grads, grads)
        m = volume[:, None, None] * (np.ones((4, 4)) + np.eye(4)) / 20.0
        return mesh.tets, k, m
    cells = np.asarray(mesh.tets)
    pairs = edge_pairs(mesh.nodes, cells, 4)
    k, m = np.zeros((len(cells), 10, 10)), np.zeros((len(cells), 10, 10))
    for pattern in np.unique(pairs.reshape(len(cells), -1), axis=0):
        sel = np.all(pairs.reshape(len(cells), -1) == pattern, axis=1)
        mass, _, s = quadratic_tables([tuple(p) for p in pattern.reshape(-1, 2)], 4)
        g = np.einsum("tkd,tld->tkl", grads[sel], grads[sel])
        k[sel] = volume[sel, None, None] * np.einsum("ijkl,tkl->tij", s, g)
        m[sel] = volume[sel, None, None] * mass
    return cells, k, m


def face_matrices(mesh, faces):
    """Face mass int phi_i phi_j dS (F, n, n) and load int phi_i dS (F, n)."""
    faces = np.asarray(faces)
    p = mesh.nodes[faces[:, :3]]
    area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    if faces.shape[1] == 3:
        return area[:, None, None] * (np.ones((3, 3)) + np.eye(3)) / 12.0, area[:, None] * np.full(3, 1.0 / 3.0)
    pairs = edge_pairs(mesh.nodes, faces, 3)
    mass, load = np.zeros((len(faces), 6, 6)), np.zeros((len(faces), 6))
    for pattern in np.unique(pairs.reshape(len(faces), -1), axis=0):
        sel = np.all(pairs.reshape(len(faces), -1) == pattern, axis=1)
        fm, fl, _ = quadratic_tables([tuple(q) for q in pattern.reshape(-1, 2)], 3)
        mass[sel], load[sel] = area[sel, None, None] * fm, area[sel, None] * fl
    return mass, load


def scatter(n, cells, local):
    out = np.zeros((n, n), dtype=local.dtype)
    np.add.at(out, (cells[:, :, None], cells[:, None, :]), local)
    return out


def reference_operators(mesh):
    """Dense K = sum int (1/rho) grad.grad and M = sum int phi phi / (rho c^2)."""
    rho, c = per_tet(mesh, DENSITY), per_tet(mesh, SPEED)
    cells, k, m = element_matrices(mesh)
    n = mesh.num_nodes
    return (scatter(n, cells, k / rho[:, None, None]),
            scatter(n, cells, m / (rho * c * c)[:, None, None]))


def reference_driven_system(mesh, omega):
    k, m = reference_operators(mesh)
    n = mesh.num_nodes
    a = (k - omega ** 2 * m).astype(complex)
    b = np.zeros(n, dtype=complex)
    for tag, z in IMPEDANCE.items():
        faces = np.asarray(mesh.tagged_faces[tag])
        fm, _ = face_matrices(mesh, faces)
        a -= 1j * omega / z * scatter(n, faces, fm)
    for tag, v in VELOCITY.items():
        faces = np.asarray(mesh.tagged_faces[tag])
        _, fl = face_matrices(mesh, faces)
        np.add.at(b, faces, 1j * omega * v * fl)
    return a, b


# ------------------------------------------------------------------------------- self-checks of the reference

@pytest.mark.parametrize("order", [1, 2])
def test_reference_element_matrices_are_consistent(order):
    """The reference matrices integrate what they should: the mass sums to the volume (faces: mass and load to
    the area, all faces to the box's surface), the stiffness annihilates constants and gives the energy of a
    field of the space exactly."""
    mesh = two_region_box(order)
    cells, k, m = element_matrices(mesh)
    linear = linear_of(mesh)
    _, volume = barycentric_gradients(linear.nodes[linear.tets])
    assert np.allclose(m.sum(axis=(1, 2)), volume, rtol=1e-13, atol=0)
    assert np.max(np.abs(k.sum(axis=2))) <= 1e-13 * np.max(np.abs(k))
    assert np.isclose(volume.sum(), np.prod(BOX), rtol=1e-13, atol=0)
    # the energy of a field of the space: u = x (P1), int |grad u|^2 = volume; u = x^2 (P2), int 4 x^2 dV
    u = mesh.nodes[cells][:, :, 0] ** order                                  # (T, n)
    energy = float(np.einsum("ti,tij,tj->", u, k, u))
    exact = np.prod(BOX) if order == 1 else 4 * BOX[0] ** 3 / 3 * BOX[1] * BOX[2]
    assert np.isclose(energy, exact, rtol=1e-13, atol=0), (energy, exact)
    for tag, faces in mesh.tagged_faces.items():
        fm, fl = face_matrices(mesh, faces)
        assert np.allclose(fm.sum(axis=(1, 2)), fl.sum(axis=1), rtol=1e-13, atol=0)
    total = sum(face_matrices(mesh, f)[1].sum() for f in mesh.tagged_faces.values())
    assert np.isclose(total, 2 * (BOX[0] * BOX[1] + BOX[0] * BOX[2] + BOX[1] * BOX[2]), rtol=1e-13, atol=0)


def test_reference_p2_unit_tables_match_the_textbook():
    """The ten-node mass per unit volume: vertex-vertex 6 (i = j) or 1, vertex-edge -4 (edge through the
    vertex) or -6, edge-edge 32 (same), 16 (sharing a vertex) or 8, all over 420."""
    pairs = [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)]
    mass, load, _ = quadratic_tables(pairs, 4)
    expected = np.zeros((10, 10))
    for i in range(4):
        for j in range(4):
            expected[i, j] = 6 if i == j else 1
        for e, (a, b) in enumerate(pairs):
            expected[i, 4 + e] = expected[4 + e, i] = -4 if i in (a, b) else -6
    for e, pe in enumerate(pairs):
        for f, pf in enumerate(pairs):
            shared = len(set(pe) & set(pf))
            expected[4 + e, 4 + f] = {2: 32, 1: 16, 0: 8}[shared]
    assert np.allclose(mass, expected / 420.0, rtol=1e-14, atol=0)
    assert np.allclose(load, [-1 / 20] * 4 + [1 / 5] * 6, rtol=1e-14, atol=0)


# ------------------------------------------------------------------------------------------- the checks

def backward_error(a, x, b):
    r = a @ x - b
    return float(np.max(np.abs(r)) / (np.max(np.abs(a).sum(axis=1)) * np.max(np.abs(x)) + np.max(np.abs(b))))


@pytest.mark.parametrize("order", [1, 2])
def test_driven_pressure_solves_the_independent_system(order):
    mesh = two_region_box(order)
    omega = 2 * np.pi * FREQUENCY
    p = solve_acoustic_pressure_3d(mesh, frequency=FREQUENCY, mass_density=DENSITY, speed_of_sound=SPEED,
                                   prescribed_acoustic_pressure=PRESSURE, outward_normal_velocity=VELOCITY,
                                   specific_acoustic_impedance=IMPEDANCE).acoustic_pressure
    a, b = reference_driven_system(mesh, omega)
    fixed = np.zeros(mesh.num_nodes, dtype=bool)
    for tag, value in PRESSURE.items():
        nodes = np.unique(np.asarray(mesh.tagged_faces[tag]))
        assert np.all(p[nodes] == value)
        fixed[nodes] = True
    free = ~fixed
    eta = backward_error(a[free], p, b[free])
    reference = p.copy()
    reference[free] = np.linalg.solve(a[np.ix_(free, free)], b[free] - a[np.ix_(free, fixed)] @ p[fixed])
    forward = float(np.max(np.abs(p - reference)) / np.max(np.abs(reference)))
    print(f"driven P{order}: {mesh.num_nodes} nodes, {fixed.sum()} prescribed; backward error {eta:.2e} "
          f"(bound {DRIVEN_BOUND:.0e}); forward difference to the dense reference solve {forward:.2e} (reported)")
    assert eta <= DRIVEN_BOUND, eta


@pytest.mark.parametrize("released", [False, True], ids=["rigid", "released"])
@pytest.mark.parametrize("order", [1, 2])
def test_modes_are_eigenpairs_of_the_independent_pencil(order, released):
    mesh = two_region_box(order)
    count = 4
    modes = solve_acoustic_modes_3d(mesh, mass_density=DENSITY, speed_of_sound=SPEED, mode_count=count,
                                    prescribed_acoustic_pressure=RELEASED if released else None)
    k, m = reference_operators(mesh)
    fixed = np.zeros(mesh.num_nodes, dtype=bool)
    if released:
        for tag in RELEASED:
            fixed[np.unique(np.asarray(mesh.tagged_faces[tag]))] = True
    free = ~fixed
    phi = modes.acoustic_pressure
    lam = (2 * np.pi * modes.frequency) ** 2
    assert phi.shape == (mesh.num_nodes, count)
    assert np.all(phi[fixed] == 0.0)
    lam_max = float(lam.max())
    k_norm, m_norm = np.max(np.abs(k[free]).sum(axis=1)), np.max(np.abs(m[free]).sum(axis=1))
    worst = {"residual": 0.0, "rayleigh": 0.0, "mass": 0.0}
    for i in range(count):
        v = phi[:, i]
        r = k[free] @ v - lam[i] * (m[free] @ v)
        worst["residual"] = max(worst["residual"],
                                float(np.max(np.abs(r)) / ((k_norm + lam_max * m_norm) * np.max(np.abs(v)))))
        modal_mass = float(v @ m @ v)
        worst["rayleigh"] = max(worst["rayleigh"], abs(lam[i] - float(v @ k @ v) / modal_mass) / lam_max)
        worst["mass"] = max(worst["mass"], abs(modal_mass - 1.0))
    print(f"modes P{order} {'released' if released else 'rigid'}: frequencies {modes.frequency}; worst {worst} "
          f"(bound {MODE_BOUND:.0e})")
    assert all(value <= MODE_BOUND for value in worst.values()), worst
