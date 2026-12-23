# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The acceptance cases and beam references of galerkin.rotating_modes3d (unshipped test support).

Steel bars pinned at both ends and spinning about their own axis z, and a cantilever blade spinning about an
axis through its clamped end. References use beam theory in the rotating frame, written here.
"""
import numpy as np
from numpy.polynomial import legendre
from scipy import linalg, sparse
from scipy.sparse.linalg import eigs

import buckling3d_cases as C
import prestressed_cases as P
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.rotating_modes3d import SpinningSolid

E, NU, RHO, G = P.E, P.NU, P.RHO, C.G
AXIS = dict(rotation_axis=(0.0, 0.0, 1.0), position=(0.0, 0.0, 0.0))


def section(width, depth):
    """(area, I for bending in x, I for bending in y) of a width (x) by depth (y) rectangle."""
    return width * depth, depth * width ** 3 / 12, width * depth ** 3 / 12


def shaft_omega(length, half_waves, speed, width=C.B, depth=C.B):
    """All roots omega (rotating frame) of a pinned spinning Timoshenko beam, one half-wave number.

    Unknowns: deflections u, v and rotations a, b (u_z = -(x a + y b)) times sin or cos of q z. The rotations'
    fibre motion is axial, so it feels no Coriolis force; the centrifugal stress acts on it with
    int sigma_xx dA = rho Omega^2 I. In the fixed frame that is the gyroscopic moment of the polar inertia.
    """
    q = half_waves * np.pi / length
    area, ix, iy = section(width, depth)
    s = C.KAPPA * G * area
    k = np.zeros((4, 4))
    for i, inertia in ((0, ix), (1, iy)):
        k[i, i] = s * q * q - RHO * area * speed ** 2
        k[i, i + 2] = k[i + 2, i] = -s * q
        k[i + 2, i + 2] = s + E * inertia * q * q + RHO * inertia * speed ** 2
    m = np.diag([RHO * area, RHO * area, RHO * ix, RHO * iy])
    c = np.zeros((4, 4))
    c[0, 1], c[1, 0] = -2 * RHO * area * speed, 2 * RHO * area * speed
    zero, one = np.zeros((4, 4)), np.eye(4)
    rate = linalg.eigvals(np.block([[zero, one], [-linalg.solve(m, k), -linalg.solve(m, c)]]))
    return 1j * rate


def fixed_frame_shaft_omega(length, half_waves, speed):
    """Real roots of the same shaft written in the fixed frame, with the polar inertia 2 I (square bar)."""
    q = half_waves * np.pi / length
    area, inertia, _ = section(C.B, C.B)
    s = C.KAPPA * G * area
    p = np.polymul([-RHO * area, 0, s * q * q], [-RHO * inertia, 2 * RHO * inertia * speed, s + E * inertia * q * q])
    return np.sort(np.roots(np.polysub(p, [(s * q) ** 2])).real)


def shaft_critical_speed(length, half_waves, width, depth, plane):
    """(s q^2 - rho A W^2)(s + E I q^2 + rho I W^2) = (s q)^2, the lower root W."""
    q = half_waves * np.pi / length
    area, *inertias = section(width, depth)
    s, inertia = C.KAPPA * G * area, inertias[plane]
    a, b, ra, ri = s * q * q, s + E * inertia * q * q, RHO * area, RHO * inertia
    # -ra ri X^2 + (a ri - ra b) X + a b - (s q)^2 = 0 with X = W^2 has one positive root
    p, c = ra * b - a * ri, a * E * inertia * q * q
    return np.sqrt(2 * c / (p + np.sqrt(p * p + 4 * ra * ri * c)))


def shaft_mesh(slender, n, width=C.B, depth=C.B):
    """(mesh, supports) of a pinned bar along z, centred on the z axis; the centre is held axially at mid-length."""
    length = C.B * slender
    base = box_mesh(width, depth, length, n, n, slender * n)
    base = Mesh3D(base.nodes - [width / 2, depth / 2, 0], base.tets, tagged_faces=base.tagged_faces)
    mesh = QuadraticMesh3D.from_mesh(base)
    nodes = mesh.nodes
    ends = np.r_[C.on_plane(nodes, 2, 0.0, length), C.on_plane(nodes, 2, length, length)]
    pinned = {(int(i), c): 0.0 for i in ends for c in (0, 1)}
    pinned[(C.at(nodes, 0, 0, length / 2, length), 2)] = 0.0
    return mesh, pinned


def static_supports(mesh, slender):
    """Only the rigid motions held, on the axis, so that the ends can widen as in a long shaft."""
    length, nodes = C.B * slender, mesh.nodes
    a, b = C.at(nodes, 0, 0, 0, length), C.at(nodes, 0, 0, length, length)
    side = int(np.argmin(np.linalg.norm(nodes - [nodes[:, 0].max(), 0, 0], axis=1)))
    return {(a, 0): 0.0, (a, 1): 0.0, (a, 2): 0.0, (b, 0): 0.0, (b, 1): 0.0, (side, 1): 0.0}


def blade_omega(eta, count=2, terms=14):
    """Flapping frequencies omega L^2 sqrt(rho A / (E I)) of a uniform Euler-Bernoulli blade from hub radius 0 at the
    speed eta (same scale), by Legendre-Ritz; the lag frequencies are sqrt(omega^2 - eta^2)."""
    x, w = legendre.leggauss(60)
    x, w = (x + 1) / 2, w / 2
    values, slopes, bends = [], [], []
    for k in range(terms):
        shifted = np.poly1d(legendre.leg2poly([0] * k + [1])[::-1])(np.poly1d([2, -1])) if k else np.poly1d([1.0])
        p = np.poly1d([1, 0, 0]) * shifted
        values.append(p(x)), slopes.append(p.deriv()(x)), bends.append(p.deriv(2)(x))
    values, slopes, bends = map(np.array, (values, slopes, bends))
    k = (bends * w) @ bends.T + eta ** 2 * (slopes * w * (1 - x ** 2) / 2) @ slopes.T
    return np.sqrt(linalg.eigh(k, (values * w) @ values.T, eigvals_only=True)[:count])


def blade_mesh(slender, n):
    """(mesh, clamp, scale) of a square blade along x from the origin; scale = sqrt(E I / (rho A)) / L^2."""
    length = C.B * slender
    base = box_mesh(length, C.B, C.B, slender * n, n, n)
    base = Mesh3D(base.nodes - [0, C.B / 2, C.B / 2], base.tets, tagged_faces=base.tagged_faces)
    mesh = QuadraticMesh3D.from_mesh(base)
    clamp = {(int(i), c): 0.0 for i in C.on_plane(mesh.nodes, 0, 0.0, length) for c in range(3)}
    return mesh, clamp, np.sqrt(E * C.B ** 2 / 12 / RHO) / length ** 2


def ring_mesh(around, ratio):
    """A square-section ring of mean radius 1 and thickness ``ratio`` about z, straight-sided P2."""
    base = box_mesh(1.0, 1.0, 1.0, around, 1, 1)
    angle = 2 * np.pi * base.nodes[:, 0]
    radius = 1 + ratio * (base.nodes[:, 1] - 0.5)
    points = np.column_stack([radius * np.cos(angle), radius * np.sin(angle), ratio * (base.nodes[:, 2] - 0.5)])
    # the last plane of nodes is the first one
    target = np.arange(len(points))
    index = {tuple(np.round(p[1:], 9)): i for i, p in enumerate(base.nodes) if p[0] == 0}
    for i in np.flatnonzero(base.nodes[:, 0] == 1.0):
        target[i] = index[tuple(np.round(base.nodes[i, 1:], 9))]
    kept, tets = np.unique(target[base.tets], return_inverse=True)
    return QuadraticMesh3D.from_mesh(Mesh3D(points[kept], tets.reshape(-1, 4)))


NO_LOADS = dict(traction=None, body_force_density=None, temperature=None, stress_free_temperature=None,
                linear_expansion_coefficient=None)
#: a proper rotation without special directions
TURN = linalg.qr(np.random.default_rng(3).standard_normal((3, 3)))[0]
TURN = TURN * np.sign(linalg.det(TURN))


def free_block(quadratic):
    """(matrices, axis, mass centre) of a coarse free block of two materials spinning about a principal axis of inertia
    through its mass centre, in a general orientation. Only then is the centrifugal force in equilibrium by itself: about
    any other axis it leaves a net moment or force, which the points that hold the static solve would have to carry."""
    base = box_mesh(3.0, 2.0, 1.5, 3, 2, 2)
    region = (base.nodes[base.tets, 0].mean(axis=1) + base.nodes[base.tets, 1].mean(axis=1) > 2.4).astype(int)
    linear = Mesh3D(base.nodes @ TURN.T, base.tets.copy(), regions=region, region_names=["a", "b"])
    mesh = QuadraticMesh3D.from_mesh(linear) if quadratic else linear
    corner = [int(np.argmin(np.linalg.norm(base.nodes - p, axis=1))) for p in ([0, 0, 0], [3, 0, 0], [0, 2, 0])]
    given = dict(youngs_modulus={"a": 200.0, "b": 70.0}, poisson_ratio={"a": 0.3, "b": 0.2},
                 mass_density={"a": 8.0, "b": 3.0}, prescribed_displacement={}, allow_rigid_modes=True, **NO_LOADS)

    def solid(axis, point):
        # six components that hold the rigid motions; their reactions vanish for a load in equilibrium
        held = {(corner[0], 0): 0.0, (corner[0], 1): 0.0, (corner[0], 2): 0.0}
        edge, side = mesh.nodes[corner[1]] - mesh.nodes[corner[0]], mesh.nodes[corner[2]] - mesh.nodes[corner[0]]
        along = int(np.argmax(np.abs(edge)))
        held.update({(corner[1], c): 0.0 for c in range(3) if c != along})
        arms = np.delete(side, along)
        held[(corner[2], [c for c in range(3) if c != along][1 - int(np.argmax(np.abs(arms)))])] = 0.0
        return SpinningSolid(mesh, rotation_axis=axis, position=point, prestress_displacement=held, **given)

    weight = np.asarray(solid((1.0, 0, 0), (0, 0, 0)).scalar_mass.sum(axis=1)).ravel()
    centre = weight @ mesh.nodes / weight.sum()
    scalar = solid((1.0, 0, 0), centre).scalar_mass
    offset = mesh.nodes - centre
    axis = linalg.eigh(offset.T @ (scalar @ offset))[1][:, 0]
    return solid(axis, centre), axis, centre


def ring_omega(half_waves, speed, ratio):
    """The two |omega| of the in-plane bending waves of a spinning thin ring of mean radius 1 (inextensional; bending
    E I / (rho A) = E ratio^2 / (12 rho)): 2 n W / (n^2 + 1) +- the root below."""
    n = half_waves
    root = np.sqrt(n ** 2 * (n ** 2 - 1) ** 2 / (n ** 2 + 1) * E * ratio ** 2 / 12 / RHO
                   + (n * (n ** 2 - 1) / (n ** 2 + 1) * speed) ** 2)
    return root - 2 * n * speed / (n ** 2 + 1), root + 2 * n * speed / (n ** 2 + 1)


def omega_near(solid, speed, target):
    """The root omega of the solid's pencil nearest to ``target``, by shift and invert of the first-order form."""
    k, c, m = solid.stiffness + speed ** 2 * (solid.stiffening - solid.softening), speed * solid.coriolis, solid.mass
    first = sparse.bmat([[None, m], [-k, -c]], format="csc").astype(complex)
    second = sparse.block_diag([m, m], format="csc").astype(complex)
    rate = eigs(first, k=4, M=second, sigma=-1j * target * 1.0003, which="LM",
                v0=np.random.default_rng(0).standard_normal(first.shape[0]))[0]
    omega = 1j * rate
    return omega[np.argmin(np.abs(omega - target))]
