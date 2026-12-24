# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.magnetostatics against the pre-registered cases and criteria it can check by itself.

The cases and criteria were registered before any code. This
file holds the patch X1 (criterion 1), the manufactured solutions P4 and X3 (criterion 2, exact
solutions written here), the energy and flux-linkage routes of the inductance matrix (criterion 3) and
the refusals (criterion 6). The analytic cases P1-P3 and X2 compare with refsol.magnetostatics in
test_magnetostatics_refsol.py.
"""
import numpy as np
import pytest
from numpy.polynomial.legendre import leggauss
from scipy.constants import mu_0
from scipy.integrate import dblquad

from galerkin.mesh import Mesh, rectangle_mesh
from galerkin import magnetostatics as ms
from galerkin.magnetostatics import (AxisymmetricMagnetostaticsResult, MagnetostaticsResult, inductance_matrix,
                                     solve_magnetostatics)

NU = 1/mu_0
SIDES = ("left", "right", "bottom", "top")


def grid(xs, ys, region=None, names=None):
    """A structured triangulation of the rectangle xs x ys (alternating diagonals) with edge tags
    left/right/bottom/top and, given ``region(xc, yc)`` at the centroids, regions named ``names``."""
    xs, ys = np.asarray(xs, float), np.asarray(ys, float)
    nx, ny = len(xs) - 1, len(ys) - 1
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    nodes = np.column_stack([X.ravel(), Y.ravel()])

    def nid(i, j):
        return i*(ny + 1) + j
    triangles = []
    for i in range(nx):
        for j in range(ny):
            a, b, c, d = nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)
            triangles += [[a, b, c], [a, c, d]] if (i + j) % 2 else [[a, b, d], [b, c, d]]
    triangles = np.array(triangles)
    edges = {"left": [[nid(0, j), nid(0, j + 1)] for j in range(ny)],
             "right": [[nid(nx, j), nid(nx, j + 1)] for j in range(ny)],
             "bottom": [[nid(i, 0), nid(i + 1, 0)] for i in range(nx)],
             "top": [[nid(i, ny), nid(i + 1, ny)] for i in range(nx)]}
    edges = {k: np.array(v) for k, v in edges.items()}
    regions = None
    if region is not None:
        c = nodes[triangles].mean(axis=1)
        regions = region(c[:, 0], c[:, 1])
    return Mesh(nodes, triangles, {k: np.unique(v) for k, v in edges.items()}, edges, regions, names)


def _triangle_rule(n=7):
    x, w = leggauss(n)
    s, ws = (x + 1)/2, w/2
    points = [(si*(1 - ti), si*ti) for si in s for ti in s]
    weights = [wi*wt*si for si, wi in zip(s, ws) for ti, wt in zip(s, ws)]
    return np.array(points), np.array(weights)          # reference triangle, weights sum to 1/2


_RULE = _triangle_rule()


def norms(mesh, A, exact, gradient, axisymmetric=False):
    """L2 error of A and H1 seminorm error (dV = 2 pi r dr dz axisymmetric) by a 49-point rule."""
    p = mesh.nodes[mesh.triangles]
    d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    det = d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0]
    g1 = np.stack([d2[:, 1], -d2[:, 0]], 1)/det[:, None]
    g2 = np.stack([-d1[:, 1], d1[:, 0]], 1)/det[:, None]
    gh = np.einsum("ti,tid->td", A[mesh.triangles], np.stack([-g1 - g2, g1, g2], 1))
    l2 = h1 = 0.0
    for (u, v), w in zip(*_RULE):
        x = p[:, 0] + u*d1 + v*d2
        ah = A[mesh.triangles]@np.array([1 - u - v, u, v])
        weight = w*np.abs(det)*(2*np.pi*x[:, 0] if axisymmetric else 1.0)
        l2 += np.sum(weight*(ah - exact(x[:, 0], x[:, 1]))**2)
        gx, gy = gradient(x[:, 0], x[:, 1])
        h1 += np.sum(weight*((gh[:, 0] - gx)**2 + (gh[:, 1] - gy)**2))
    return np.sqrt(l2), np.sqrt(h1)


def orders(errors):
    return np.log2(np.asarray(errors[:-1])/np.asarray(errors[1:]))


def check_criterion_2(energies, reference, l2, h1):
    """Pre-registered criterion 2 on a halving sequence: finest relative energy error <= 2e-3, the
    last two observed orders >= 1.8 (energy, A in L2) and >= 0.9 (H1 seminorm), and the Richardson
    value (order 2) within 2e-4."""
    error = np.abs(np.asarray(energies) - reference)/abs(reference)
    assert error[-1] <= 2e-3, error
    assert np.all(orders(error)[-2:] >= 1.8), orders(error)
    assert np.all(orders(l2)[-2:] >= 1.8), orders(l2)
    assert np.all(orders(h1)[-2:] >= 0.9), orders(h1)
    richardson = energies[-1] + (energies[-1] - energies[-2])/3
    assert abs(richardson - reference)/abs(reference) <= 2e-4


# -- criterion 1: X1 ------------------------------------------------------------------------------

def test_x1_uniform_field_patch_is_exact_on_a_distorted_mesh():
    mesh = grid(np.linspace(0, 1, 9), np.linspace(0, 1, 9))
    nodes = mesh.nodes.copy()
    inner = (nodes[:, 0] > 0) & (nodes[:, 0] < 1) & (nodes[:, 1] > 0) & (nodes[:, 1] < 1)
    nodes[inner] += np.random.default_rng(0).uniform(-0.03, 0.03, (inner.sum(), 2))
    mesh = Mesh(nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges)
    B0 = 1.0
    result = solve_magnetostatics(mesh, relative_permeability=1.0, coordinate_system="axisymmetric",
                                  prescribed_magnetic_vector_potential={t: (lambda r, z: B0*r/2)
                                                                        for t in ("right", "bottom", "top")})
    exact = B0*mesh.nodes[:, 0]/2
    assert np.max(np.abs(result.magnetic_vector_potential - exact))/np.max(exact) <= 1e-10
    assert np.max(np.abs(result.magnetic_flux_density - [0.0, B0]))/B0 <= 1e-10
    assert np.max(np.abs(result.magnetic_field*mu_0 - [0.0, B0]))/B0 <= 1e-10


def test_inverse_radius_integral_matches_high_precision():
    """``int 1/r`` over a triangle is twice its area times the second divided difference of r ln r (50 digits)."""
    import mpmath as mp
    rng, shapes = np.random.default_rng(1), []
    for k in range(300):
        spread = 10.0**rng.uniform(-4, 1)
        r = 10.0**rng.uniform(-3, 3)*(k % 5 != 0) + rng.random(3)*spread
        if k % 5 == 0:
            r[0] = 0.0                                       # a vertex on the axis
        if k % 7 == 0:
            r[1] = r[2]*(1 + 1e-12)                          # two vertices almost at one radius
        shapes.append(np.stack([r, rng.random(3)*spread], axis=1))
    with mp.workdps(50):
        for p in shapes:
            if np.linalg.det(np.c_[p, np.ones(3)]) < 0:
                p = p[[0, 2, 1]]
            (x0, y0), (x1, y1), (x2, y2) = [[mp.mpf(float(v)) for v in row] for row in p]
            area = abs((x1 - x0)*(y2 - y0) - (x2 - x0)*(y1 - y0))/2
            a, b, c = sorted((x0, x1, x2))

            def slope(u, v):
                return (v*mp.log(v) - (u*mp.log(u) if u else 0))/(v - u)
            exact = float(2*area*(slope(b, c) - slope(a, b))/(c - a))
            assert ms._inverse_radius_integral(p, np.array([[0, 1, 2]]))[0] == pytest.approx(exact, rel=1e-12, abs=0)
    axis_edge, level = np.array([[0, 0], [1, 0.4], [0, 1.0]]), np.array([[2, 0], [2.5, 0], [2, 1.0]])
    assert ms._inverse_radius_integral(axis_edge, np.array([[0, 1, 2]]))[0] == 0
    assert ms._inverse_radius_integral(level, np.array([[0, 1, 2]]))[0] == pytest.approx(2.5*np.log(1.25)/0.5 - 1, rel=1e-13)


# -- criterion 2: P4 and X3 -----------------------------------------------------------------------

def test_p4_planar_manufactured_solution_converges():
    energies, l2, h1 = [], [], []
    for n in (8, 16, 32, 64):
        mesh = grid(np.linspace(0, 1, n + 1), np.linspace(0, 1, n + 1))
        result = solve_magnetostatics(
            mesh, relative_permeability=1.0,
            current_density=lambda x, y: 2*np.pi**2*NU*np.sin(np.pi*x)*np.sin(np.pi*y),
            prescribed_magnetic_vector_potential={t: 0.0 for t in SIDES})
        energies.append(result.magnetic_energy_per_depth)
        e = norms(mesh, result.magnetic_vector_potential, lambda x, y: np.sin(np.pi*x)*np.sin(np.pi*y),
                  lambda x, y: (np.pi*np.cos(np.pi*x)*np.sin(np.pi*y), np.pi*np.sin(np.pi*x)*np.cos(np.pi*y)))
        l2.append(e[0])
        h1.append(e[1])
    check_criterion_2(energies, NU*np.pi**2/4, l2, h1)          # W = nu/2 int |grad A|^2 = nu pi^2/4


def test_x3_axisymmetric_manufactured_solution_converges():
    # A = r (1 - r) sin(pi z): B_r = -pi r (1 - r) cos(pi z), B_z = dA/dr + A/r = (2 - 3 r) sin(pi z),
    # J_phi = nu (3 + pi^2 r (1 - r)) sin(pi z).
    reference = 0.5*NU*dblquad(lambda z, r: ((np.pi*r*(1 - r)*np.cos(np.pi*z))**2
                                             + ((2 - 3*r)*np.sin(np.pi*z))**2)*2*np.pi*r,
                               0, 1, 0, 1, epsabs=1e-14, epsrel=1e-13)[0]
    energies, l2, h1 = [], [], []
    for n in (8, 16, 32, 64):
        mesh = grid(np.linspace(0, 1, n + 1), np.linspace(0, 1, n + 1))
        result = solve_magnetostatics(
            mesh, relative_permeability=1.0, coordinate_system="axisymmetric",
            current_density=lambda r, z: NU*(3 + np.pi**2*r*(1 - r))*np.sin(np.pi*z),
            prescribed_magnetic_vector_potential={t: 0.0 for t in ("right", "bottom", "top")})
        assert isinstance(result, AxisymmetricMagnetostaticsResult)
        assert np.all(result.magnetic_vector_potential[mesh.nodes[:, 0] == 0] == 0)
        energies.append(result.magnetic_energy)
        e = norms(mesh, result.magnetic_vector_potential, lambda r, z: r*(1 - r)*np.sin(np.pi*z),
                  lambda r, z: ((1 - 2*r)*np.sin(np.pi*z), np.pi*r*(1 - r)*np.cos(np.pi*z)), axisymmetric=True)
        l2.append(e[0])
        h1.append(e[1])
    check_criterion_2(energies, reference, l2, h1)


# -- criterion 3: the two routes of the inductance matrix -----------------------------------------

MM = 1e-3


def _two_wires_and_plate():
    def region(x, y):
        a = (np.abs(x - 1.25*MM) < 0.5*MM) & (np.abs(y) < 0.1*MM)
        b = (np.abs(x + 0.75*MM) < 0.5*MM) & (np.abs(y) < 0.1*MM)
        plate = (np.abs(x) < 4*MM) & (np.abs(y + 2*MM) < 0.5*MM)
        return np.where(a, 1, np.where(b, 2, np.where(plate, 3, 0)))
    mesh = grid(np.linspace(-5*MM, 5*MM, 41), np.linspace(-5*MM, 5*MM, 51), region, ["air", "a", "b", "plate"])
    return mesh, dict(relative_permeability={"air": 1.0, "a": 1.0, "b": 1.0, "plate": 1000.0},
                      conductors={"a": "a", "b": ["b"]},
                      prescribed_magnetic_vector_potential={t: 0.0 for t in SIDES})


def _two_loops():
    def region(r, z):
        one = (r > 2*MM) & (r < 3*MM) & (np.abs(z) < 0.5*MM)
        two = (r > 4*MM) & (r < 6*MM) & (np.abs(z - 2*MM) < 1*MM)
        return np.where(one, 1, np.where(two, 2, 0))
    mesh = grid(np.linspace(0, 10*MM, 41), np.linspace(-5*MM, 5*MM, 41), region, ["air", "one", "two"])
    return mesh, dict(relative_permeability=1.0, conductors={"one": "one", "two": "two"},
                      prescribed_magnetic_vector_potential={t: 0.0 for t in ("right", "bottom", "top")},
                      coordinate_system="axisymmetric")


@pytest.mark.parametrize("case", [_two_wires_and_plate, _two_loops])
def test_energy_and_flux_linkage_routes_agree_symmetric_psd(case):
    mesh, kwargs = case()
    flux, energy = ms._routes(mesh, kwargs["relative_permeability"], kwargs["conductors"],
                              kwargs["prescribed_magnetic_vector_potential"],
                              kwargs.get("coordinate_system", "cartesian"))
    scale = np.max(np.abs(flux))
    assert np.max(np.abs(energy - flux)) <= 1e-10*scale
    assert np.max(np.abs(flux - flux.T)) <= 1e-12*scale
    L = inductance_matrix(mesh, **kwargs)
    assert np.array_equal(L, L.T)
    assert np.all(np.linalg.eigvalsh(L) >= 0)
    # W = I^T L I / 2 equals the energy of the solve with those currents
    currents = np.array([1.5, -0.4])
    result = solve_magnetostatics(mesh, relative_permeability=kwargs["relative_permeability"],
                                  conductors={name: (sel, i) for (name, sel), i in
                                              zip(kwargs["conductors"].items(), currents)},
                                  prescribed_magnetic_vector_potential=kwargs["prescribed_magnetic_vector_potential"],
                                  coordinate_system=kwargs.get("coordinate_system", "cartesian"))
    energy_of_solve = getattr(result, "magnetic_energy", None) or result.magnetic_energy_per_depth
    assert energy_of_solve == pytest.approx(0.5*currents@L@currents, rel=1e-10, abs=0)


# -- results ---------------------------------------------------------------------------------------

def test_result_surface_units_and_naming():
    from physmat import units
    mesh = rectangle_mesh(1.0, 1.0, 4, 4)
    planar = solve_magnetostatics(mesh, relative_permeability=2.0, current_density=1.0,
                                  prescribed_magnetic_vector_potential={"left": 0.0})
    assert isinstance(planar, MagnetostaticsResult)
    axisymmetric = solve_magnetostatics(mesh, relative_permeability=2.0, current_density=1.0,
                                        coordinate_system="axisymmetric")
    for result in (planar, axisymmetric):
        for name, unit in result.units.items():
            assert units.quantity(name).unit == unit, name
        assert not result.magnetic_vector_potential.flags.writeable
        assert np.allclose(result.magnetic_field*mu_0*2.0, result.magnetic_flux_density)
    with pytest.raises(AttributeError, match="magnetic_energy_per_depth"):
        planar.magnetic_energy
    with pytest.raises(AttributeError, match="full revolution"):
        axisymmetric.magnetic_energy_per_depth
    # A conductor's current is spread uniformly over its area: J = I / S.
    result = solve_magnetostatics(mesh, relative_permeability=1.0, conductors={"w": (np.arange(4), 2.0)},
                                  prescribed_magnetic_vector_potential={"left": 0.0, "right": 0.0})
    assert result.current == {"w": 2.0}
    assert np.allclose(result.current_density[:4], 2.0/mesh.areas()[:4].sum())
    assert np.all(result.current_density[4:] == 0)


# -- criterion 6: refusals -------------------------------------------------------------------------

def _square():
    return rectangle_mesh(1.0, 1.0, 4, 4)


def test_refuses_prescribed_potential_only_on_the_axis():
    with pytest.raises(ValueError, match="only on the symmetry axis"):
        solve_magnetostatics(_square(), relative_permeability=1.0, current_density=1.0,
                             coordinate_system="axisymmetric", prescribed_magnetic_vector_potential={"left": 0.0})
    with pytest.raises(ValueError, match="must be 0 on the symmetry axis"):
        solve_magnetostatics(_square(), relative_permeability=1.0, coordinate_system="axisymmetric",
                             prescribed_magnetic_vector_potential={"bottom": 1.0})


def test_refuses_a_natural_only_planar_component_without_one_gauge():
    with pytest.raises(ValueError, match="exactly one reference_magnetic_vector_potential"):
        solve_magnetostatics(_square(), relative_permeability=1.0)
    with pytest.raises(ValueError, match="exactly one reference_magnetic_vector_potential"):
        solve_magnetostatics(_square(), relative_permeability=1.0,
                             reference_magnetic_vector_potential={0: 0.0, 3: 0.0})
    with pytest.raises(ValueError, match="unnecessary"):
        solve_magnetostatics(_square(), relative_permeability=1.0, reference_magnetic_vector_potential={7: 0.0},
                             prescribed_magnetic_vector_potential={"left": 0.0})


def test_refuses_net_current_on_a_natural_only_planar_component():
    with pytest.raises(ValueError, match="nonzero net current"):
        solve_magnetostatics(_square(), relative_permeability=1.0, current_density=1.0,
                             reference_magnetic_vector_potential={0: 0.0})
    with pytest.raises(ValueError, match="no return path"):
        inductance_matrix(_square(), relative_permeability=1.0, conductors={"w": np.arange(4)})
    # a go-and-return pair is accepted
    result = solve_magnetostatics(_square(), relative_permeability=1.0,
                                  conductors={"go": (np.arange(4), 1.0), "return": (np.arange(28, 32), -1.0)},
                                  reference_magnetic_vector_potential={0: 0.0})
    assert result.magnetic_energy_per_depth > 0


@pytest.mark.parametrize("value, error, match", [
    (0.0, ValueError, "strictly positive"), (-2.0, ValueError, "strictly positive"),
    (1.0 + 0.1j, ValueError, "must be real"), (np.nan, ValueError, "finite"), (True, ValueError, "booleans"),
    ("1000", TypeError, "SI numbers only"), (np.ones(32), ValueError, "element array")])
def test_refuses_bad_relative_permeability(value, error, match):
    with pytest.raises(error, match=match):
        solve_magnetostatics(_square(), relative_permeability=value, prescribed_magnetic_vector_potential={"left": 0.0})


def test_refuses_text_quantities_and_region_mismatch():
    with pytest.raises(TypeError, match="SI numbers only"):
        solve_magnetostatics(_square(), relative_permeability=1.0, conductors={"w": (np.arange(4), "1 A")},
                             prescribed_magnetic_vector_potential={"left": 0.0})
    with pytest.raises(TypeError, match="SI numbers only"):
        solve_magnetostatics(_square(), relative_permeability=1.0, current_density="1 A/m^2",
                             prescribed_magnetic_vector_potential={"left": 0.0})
    mesh = grid(np.linspace(0, 1, 5), np.linspace(0, 1, 5), lambda x, y: (x > 0.5).astype(int), ["a", "b"])
    with pytest.raises(ValueError, match="match mesh.region_names exactly"):
        solve_magnetostatics(mesh, relative_permeability={"a": 1.0}, prescribed_magnetic_vector_potential={"left": 0})


def test_refuses_overlapping_conductors():
    mesh = grid(np.linspace(0, 1, 5), np.linspace(0, 1, 5), lambda x, y: (x > 0.5).astype(int), ["a", "b"])
    with pytest.raises(ValueError, match="overlap"):
        solve_magnetostatics(mesh, relative_permeability=1.0,
                             conductors={"one": ("a", 1.0), "two": (np.array([0, 1]), 1.0)},
                             prescribed_magnetic_vector_potential={"left": 0.0})
    with pytest.raises(ValueError, match="overlap"):
        inductance_matrix(mesh, relative_permeability=1.0, conductors={"one": ["a", "b"], "two": "b"},
                          prescribed_magnetic_vector_potential={"left": 0.0})


def test_refuses_an_undetermined_axisymmetric_component_and_external_fields_in_inductance():
    annulus = grid(np.linspace(1, 2, 5), np.linspace(0, 1, 5))
    with pytest.raises(ValueError, match="neither touches the symmetry axis"):
        solve_magnetostatics(annulus, relative_permeability=1.0, current_density=1.0,
                             coordinate_system="axisymmetric")
    with pytest.raises(ValueError, match="planar only"):
        solve_magnetostatics(_square(), relative_permeability=1.0, coordinate_system="axisymmetric",
                             reference_magnetic_vector_potential={5: 0.0})
    with pytest.raises(ValueError, match="flux walls only"):
        inductance_matrix(_square(), relative_permeability=1.0, conductors={"w": np.arange(4)},
                          prescribed_magnetic_vector_potential={"right": 1e-3})
    with pytest.raises(ValueError, match="coordinate_system"):
        solve_magnetostatics(_square(), relative_permeability=1.0, coordinate_system="polar")
