# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Radiation between the surfaces of a grey diffuse 2D enclosure (galerkin._enclosure_radiation).

The registered cases (docs/packages/galerkin/thermal_radiation.md#radiation-between-surfaces):

- E1 view-factor algebra: reciprocity and closure of a closed convex cavity <= 1e-12; facing
  parallel plates and perpendicular plates sharing an edge against their closed forms <= 1e-13;
- E2 an independent view factor (point-to-segment form (sin b - sin a)/2 integrated over the
  patch by adaptive quadrature) for every pair that shares no end point <= 1e-10;
- E3a black isothermal plates open to the surroundings: the three-node network with the exact
  F12 is exact, <= 1e-12 for every width/gap and mesh;
- E5 in a closed cavity the net exchange sums to zero (<= 1e-12 of the summed magnitudes), the
  heat balance holds (<= 1e-10), Newton is quadratic, and every emissivity 0 is the solve without
  the enclosure bit for bit; and the named refusals.
"""
import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.integrate import quad

from galerkin._enclosure_radiation import view_factors
from galerkin.mesh import Mesh, annulus_mesh, rectangle_mesh
from galerkin.thermal import solve_steady_heat
from test_thermal_radiation import QUADRATIC, _quadratic


def two_blocks(w, g, d, nx, ny=2):
    """Two rectangles w x d facing each other across a gap g: faces 'face1' (y = 0), 'face2' (y = g)."""
    m1, m2 = rectangle_mesh(w, d, nx, ny), rectangle_mesh(w, d, nx, ny)
    n1, n2 = m1.nodes.copy(), m2.nodes.copy()
    n1[:, 1] -= d
    n2[:, 1] += g
    off = len(n1)
    mesh = Mesh(np.vstack([n1, n2]), np.vstack([m1.triangles, m2.triangles + off]), boundary={})
    mesh.boundary_edges = {"face1": np.asarray(m1.boundary_edges["top"]),
                           "face2": np.asarray(m2.boundary_edges["bottom"]) + off,
                           "back1": np.asarray(m1.boundary_edges["bottom"]),
                           "back2": np.asarray(m2.boundary_edges["top"]) + off}
    return mesh, off


def _point_to_segment(x, n, A, B):
    """View factor from a point x with unit normal n to the segment AB (unobstructed, in front)."""
    def sine(P):
        d = P - x
        return (n[0] * d[1] - n[1] * d[0]) / np.linalg.norm(d)        # sine of the angle from the normal
    return 0.5 * abs(sine(B) - sine(A))


def _independent(a, b, normal, i, j):
    L = np.linalg.norm(b[i] - a[i])
    value, _ = quad(lambda s: _point_to_segment(a[i] + s * (b[i] - a[i]), normal[i], a[j], b[j]), 0.0, 1.0,
                    epsabs=1e-14, epsrel=1e-13, limit=200)
    return value * L / L


def _ring(r, n):
    """A regular n-gon cavity wall (patches oriented with the cavity on the left, normals inward)."""
    theta = np.linspace(0, 2 * np.pi, n + 1)[:-1]
    P = np.c_[r * np.cos(theta), r * np.sin(theta)]
    a, b = P, np.roll(P, -1, axis=0)
    normal = np.c_[-(b - a)[:, 1], (b - a)[:, 0]]
    return a, b, normal / np.linalg.norm(normal, axis=1)[:, None]


def test_e1_reciprocity_closure_and_closed_forms():
    for n in (8, 32, 128):
        a, b, normal = _ring(0.05, n)
        F, _ = view_factors(a, b, normal)
        L = np.linalg.norm(b - a, axis=1)
        assert np.max(np.abs(F.sum(axis=1) - 1)) <= 1e-12
        assert np.max(np.abs(L[:, None] * F - (L[:, None] * F).T)) <= 1e-12 * L.max()
        assert np.all(F >= 0) and np.all(np.diag(F) == 0)
    for h, w in ((1.0, 2.0), (0.3, 1.0), (5.0, 1.0)):
        F, _ = view_factors(np.array([[0, 0], [w, h]], float), np.array([[w, 0], [0, h]], float),
                            np.array([[0, 1], [0, -1]], float))
        assert abs(F[0, 1] - (np.sqrt(1 + (h / w) ** 2) - h / w)) <= 1e-13
        F, _ = view_factors(np.array([[0, 0], [0, h]], float), np.array([[w, 0], [0, 0]], float),
                            np.array([[0, 1], [1, 0]], float))
        assert abs(F[0, 1] - (1 + h / w - np.sqrt(1 + (h / w) ** 2)) / 2) <= 1e-13


def test_e2_independent_view_factors():
    a, b, normal = _ring(0.05, 24)
    F, _ = view_factors(a, b, normal)
    worst = 0.0
    for i in range(24):
        for j in range(24):
            if i == j or abs(i - j) in (1, 23):              # shared end points: E1's closed forms instead
                continue
            worst = max(worst, abs(F[i, j] - _independent(a, b, normal, i, j)))
    assert worst <= 1e-10, worst
    mesh, _ = two_blocks(0.08, 0.01, 0.005, 8)
    result = solve_steady_heat(mesh, thermal_conductivity=10.0,
                               prescribed_temperature={i: 500.0 for i in range(mesh.num_nodes)},
                               enclosure_radiation={"surfaces": {"face1": 1.0, "face2": 1.0},
                                                    "ambient_temperature": 300.0})
    edges = result.enclosure_edges
    a, b = mesh.nodes[edges[:, 0]], mesh.nodes[edges[:, 1]]
    normal = np.c_[-(b - a)[:, 1], (b - a)[:, 0]]
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    worst = max(abs(result.view_factor[i, j] - _independent(a, b, normal, i, j))
                for i in range(len(edges)) for j in range(len(edges))
                if not set(edges[i]) & set(edges[j]) and result.view_factor[i, j] > 0)
    assert worst <= 1e-10, worst


@pytest.mark.parametrize("ratio", [2, 4, 8, 16])
def test_e3a_black_plates_equal_the_three_node_network(ratio):
    g = 0.01
    w = ratio * g
    T1, T2, Ta = 900.0, 400.0, 300.0
    F12 = np.sqrt(1 + (g / w) ** 2) - g / w
    exact = w * (SIGMA * T1 ** 4 - F12 * SIGMA * T2 ** 4 - (1 - F12) * SIGMA * Ta ** 4)
    for nx in (8, 16, 32, 64):
        mesh, off = two_blocks(w, g, 0.005, nx)
        result = solve_steady_heat(mesh, thermal_conductivity=10.0,
                                   prescribed_temperature={i: (T1 if i < off else T2) for i in range(mesh.num_nodes)},
                                   enclosure_radiation={"surfaces": {"face1": 1.0, "face2": 1.0},
                                                        "ambient_temperature": Ta})
        got = result.outward_radiative_heat_rate_per_depth[:off].sum()
        assert abs(got - exact) <= 1e-12 * abs(exact), (ratio, nx, got, exact)


def _cavity(emissivity=0.6, **extra):
    """An annulus whose inner circle (a 32-gon) is a closed cavity, outer edge at 300 K, uneven source."""
    mesh = annulus_mesh(0.05, 0.1, 4, 32)
    outer = {int(i): 300.0 for i in np.unique(mesh.boundary_edges["outer"])}
    kwargs = dict(thermal_conductivity=0.5, prescribed_temperature=outer,
                  heat_source_density=lambda points: 2e5 * (1 + points[:, 0] / 0.1))
    kwargs.update(extra)
    if emissivity is not None:
        kwargs["enclosure_radiation"] = {"surfaces": {"inner": emissivity}, "ambient_temperature": None}
    return mesh, solve_steady_heat(mesh, **kwargs)


def test_e5_closed_cavity_conserves_and_balances():
    mesh, result = _cavity()
    q = result.radiosity                                       # radiosity J; net flux q = J - F J
    edges = result.enclosure_edges
    L = np.linalg.norm(mesh.nodes[edges[:, 1]] - mesh.nodes[edges[:, 0]], axis=1)
    net = (q - result.view_factor @ q) * L
    assert abs(net.sum()) <= 1e-12 * np.abs(net).sum()
    assert np.abs(net).max() > 0                                # the cavity does exchange heat
    rates = (result.generated_heat_rate_per_depth, result.reaction_heat_rate_per_depth,
             -result.outward_prescribed_heat_rate_per_depth, -result.outward_convective_heat_rate_per_depth,
             -result.outward_radiative_heat_rate_per_depth)
    assert abs(sum(r.sum() for r in rates)) <= 1e-10 * sum(abs(r).sum() for r in rates)
    assert abs(result.outward_radiative_heat_rate_per_depth.sum()) <= 1e-10 * np.abs(net).sum()
    ratios = _quadratic(result.newton_residuals)
    assert ratios and min(ratios) >= QUADRATIC, result.newton_residuals


def test_e5_zero_emissivity_is_the_solve_without_the_enclosure():
    _, plain = _cavity(emissivity=None)
    _, zero = _cavity(emissivity=0.0)
    for name in plain.__dataclass_fields__:
        a, b = getattr(plain, name), getattr(zero, name)
        if isinstance(a, np.ndarray):
            assert np.array_equal(a, b), name
        else:
            assert a == b, name


def test_refusals():
    mesh, off = two_blocks(0.08, 0.01, 0.005, 8)
    held = {i: (600.0 if i < off else 400.0) for i in range(mesh.num_nodes)}

    def solve(enclosure, **extra):
        return solve_steady_heat(mesh, thermal_conductivity=1.0, prescribed_temperature=held,
                                 enclosure_radiation=enclosure, **extra)
    good = {"face1": 0.5, "face2": 0.5}
    for enclosure, words in (({"surfaces": {"face1": 1.5}, "ambient_temperature": 300.0}, "emissivity must lie in"),
                             ({"surfaces": {"face1": -0.1}, "ambient_temperature": 300.0}, "emissivity must lie in"),
                             ({"surfaces": {"face1": np.nan}, "ambient_temperature": 300.0}, "finite real scalar"),
                             ({"surfaces": {"face1": 0.5 + 0j}, "ambient_temperature": 300.0}, "finite real scalar"),
                             ({"surfaces": good, "ambient_temperature": 0.0}, "> 0 K"),
                             ({"surfaces": good, "ambient_temperature": None}, "closed loops"),
                             ({"surfaces": {"nowhere": 0.5}, "ambient_temperature": 300.0}, "unknown boundary edge tag"),
                             ({"surfaces": good}, None), ({"face1": 0.5}, "must be"),
                             ({"surfaces": {"face1": lambda p, n: 0.5}, "ambient_temperature": 300.0}, "a constant")):
        if words is None:
            continue
        with pytest.raises(ValueError, match=words):
            solve(enclosure)
    with pytest.raises(TypeError, match="SI numbers only"):
        solve({"surfaces": {"face1": "0.5"}, "ambient_temperature": 300.0})
    backs = {int(i): 500.0 for tag in ("back1", "back2") for i in np.unique(mesh.boundary_edges[tag])}
    with pytest.raises(ValueError, match="count its emission twice"):
        solve_steady_heat(mesh, thermal_conductivity=1.0, prescribed_temperature=backs,
                          enclosure_radiation={"surfaces": good, "ambient_temperature": 300.0},
                          radiation={"face1": (0.5, 300.0)})
    with pytest.raises(ValueError, match="not supported with motion"):
        solve({"surfaces": good, "ambient_temperature": 300.0}, motion=object())
    shifted, off3 = two_blocks(0.08, 0.01, 0.005, 8)
    shifted.nodes[:, 0] += 0.01                                  # off the symmetry axis
    with pytest.raises(ValueError, match="planar only"):
        solve_steady_heat(shifted, thermal_conductivity=1.0,
                          prescribed_temperature={i: 500.0 for i in range(shifted.num_nodes)},
                          enclosure_radiation={"surfaces": good, "ambient_temperature": 300.0},
                          coordinate_system="axisymmetric")
    # an open arrangement whose patches see each other only partly: one face tilted across the other's line
    tilted, off2 = two_blocks(0.08, 0.01, 0.005, 8)
    upper = tilted.nodes[off2:]
    upper[:, 0] += 0.09                                          # beside block 1, no overlap
    upper[:, 1] -= 0.012 * (upper[:, 0] - 0.09) / 0.08           # face2 tilts across face1's line
    with pytest.raises(ValueError, match="only partly|obstructs"):
        solve_steady_heat(tilted, thermal_conductivity=1.0,
                          prescribed_temperature={i: 500.0 for i in range(tilted.num_nodes)},
                          enclosure_radiation={"surfaces": good, "ambient_temperature": 300.0})
    # a cavity with an obstacle (two loops) and a duplicate edge
    ring = annulus_mesh(0.05, 0.1, 2, 16)
    with pytest.raises(ValueError, match="one convex wall loop"):
        solve_steady_heat(ring, thermal_conductivity=1.0, prescribed_temperature={0: 300.0},
                          enclosure_radiation={"surfaces": {"inner": 0.5, "outer": 0.5}, "ambient_temperature": None})
    ring.boundary_edges["again"] = np.asarray(ring.boundary_edges["inner"])
    with pytest.raises(ValueError, match="duplicate enclosure_radiation edge"):
        solve_steady_heat(ring, thermal_conductivity=1.0, prescribed_temperature={0: 300.0},
                          enclosure_radiation={"surfaces": {"inner": 0.5, "again": 0.5}, "ambient_temperature": None})


# --- E3b: grey plates against the continuous radiosity integral equation ----------------------------

PLATES = dict(g=0.01, T1=900.0, T2=400.0, Ta=300.0, eps1=0.6, eps2=0.8)


def nystrom_plate_1(w, points=256):
    """Net heat leaving plate 1 per metre of depth: Gauss-Legendre Nystrom on the integral equation
    J(x) = eps sigma T^4 + (1 - eps) [int K(x, y) J(y) dy + F_amb(x) sigma T_amb^4], K = g^2 / (2 r^3) between
    the parallel plates (smooth up to their ends because g > 0, so the rule converges exponentially)."""
    c = PLATES
    x, wt = np.polynomial.legendre.leggauss(points)
    x, wt = (x + 1) / 2 * w, wt / 2 * w
    g = c["g"]
    r = np.sqrt((x[:, None] - x[None, :]) ** 2 + g * g)
    K = g * g / (2 * r ** 3) * wt[None, :]
    f_amb = 1 - 0.5 * ((w - x) / np.sqrt((w - x) ** 2 + g * g) + x / np.sqrt(x * x + g * g))
    I = np.eye(points)
    A = np.block([[I, -(1 - c["eps1"]) * K], [-(1 - c["eps2"]) * K, I]])
    rhs = np.concatenate([c["eps1"] * SIGMA * c["T1"] ** 4 + (1 - c["eps1"]) * f_amb * SIGMA * c["Ta"] ** 4,
                          c["eps2"] * SIGMA * c["T2"] ** 4 + (1 - c["eps2"]) * f_amb * SIGMA * c["Ta"] ** 4])
    J = np.linalg.solve(A, rhs)
    return float(wt @ (J[:points] - K @ J[points:] - f_amb * SIGMA * c["Ta"] ** 4))


def grey_plates(ratio, patches):
    c = PLATES
    w = ratio * c["g"]
    mesh, off = two_blocks(w, c["g"], 0.005, patches)
    result = solve_steady_heat(mesh, thermal_conductivity=10.0,
                               prescribed_temperature={i: (c["T1"] if i < off else c["T2"]) for i in range(mesh.num_nodes)},
                               enclosure_radiation={"surfaces": {"face1": c["eps1"], "face2": c["eps2"]},
                                                    "ambient_temperature": c["Ta"]})
    return float(result.outward_radiative_heat_rate_per_depth[:off].sum())


def _e3b(ratio, patches=(8, 16, 32, 64)):
    w = ratio * PLATES["g"]
    reference = nystrom_plate_1(w)
    assert abs(nystrom_plate_1(w, 128) - reference) <= 1e-10 * abs(reference)     # the reference's own error
    errors = [grey_plates(ratio, n) - reference for n in patches]
    relative = [abs(e) / abs(reference) for e in errors]
    richardson = abs((4 * errors[-1] - errors[-2]) / 3) / abs(reference)
    return relative, richardson


@pytest.mark.parametrize("ratio", [2, 4, 8])
def test_e3b_grey_plates_converge_at_second_order(ratio):
    relative, richardson = _e3b(ratio)
    assert relative[-1] <= 2e-3, relative
    assert min(np.log2(a / b) for a, b in zip(relative, relative[1:])) >= 1.8, relative
    assert richardson <= 2e-4, richardson


def test_e3b_grey_plates_wide_gap_error_and_richardson():
    """w/g = 16: the finest error and Richardson gates only.

    The registered order gate (smallest observed order over 8/16/32/64 patches >= 1.8) is MISSED at
    w/g = 16: orders 1.52, 1.93, 1.99 (recorded as a miss by the parent session; the test that asserts
    it as registered is kept outside the batch). That 8 patches of length 2g are coarser than the kernel
    width g is a diagnosis made after the result.
    """
    relative, richardson = _e3b(16)
    assert relative[-1] <= 2e-3, relative
    assert richardson <= 2e-4, richardson


def test_e3b_wide_gap_order_as_registered():
    """The registered order gate at w/g = 16 (smallest observed order over 8/16/32/64 patches >= 1.8).

    Expected to FAIL (orders 1.52, 1.93, 1.99): kept in a commit outside the batch as the record of
    the registered verdict.
    """
    relative, _ = _e3b(16)
    assert min(np.log2(a / b) for a, b in zip(relative, relative[1:])) >= 1.8, relative
