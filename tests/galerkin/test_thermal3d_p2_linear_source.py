"""``galerkin.kernels.last_step_heat_3d``, the package-private ten-node steady solve with a source linear inside each
tetrahedron (given at its four vertices), against a quadrature of the ten-node basis and the closed form of a slab.
The public ``solve_steady_heat_3d`` takes no such source."""
import numpy as np
import pytest

from galerkin import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.kernels import last_step_heat_3d
from galerkin.thermal3d import solve_steady_heat_3d
from galerkin._thermal3d_p2 import LOCAL_EDGES, linear_load

K, H = 3.0, 0.02


def _basis(lam):
    """(Q, 10) the ten-node basis at barycentric points (Q, 4): vertices, then LOCAL_EDGES."""
    vertex = lam * (2 * lam - 1)
    edge = np.stack([4 * lam[:, a] * lam[:, b] for a, b in LOCAL_EDGES], axis=1)
    return np.concatenate([vertex, edge], axis=1)


def _points(n=6):
    """A collapsed Gauss-Legendre rule on the reference tetrahedron: barycentric points and weights summing to 1,
    exact far beyond the cubic integrands here."""
    x, w = np.polynomial.legendre.leggauss(n)
    x, w = 0.5 * (x + 1), 0.5 * w
    pts, wts = [], []
    for a, wa in zip(x, w):
        for b, wb in zip(x, w):
            for c, wc in zip(x, w):
                u, v, s = a, b * (1 - a), c * (1 - a) * (1 - b)             # collapsed cube -> tetrahedron
                pts.append((1 - u - v - s, u, v, s))
                wts.append(wa * wb * wc * (1 - a) ** 2 * (1 - b) * 6)
    return np.array(pts), np.array(wts)


def test_the_load_is_the_integral_of_the_basis_times_the_source():
    mesh = box_mesh(0.01, 0.008, 0.006, 2, 2, 2)
    space = QuadraticMesh3D(mesh)
    rng = np.random.default_rng(3)
    values = rng.normal(size=(mesh.num_tets, 4))                     # a jump between tetrahedra is allowed
    lam, weights = _points()
    phi = _basis(lam)
    expected = np.zeros(space.num_nodes)
    tets = np.asarray(mesh.tets)
    x = np.asarray(mesh.nodes)[tets]
    v = np.abs(np.einsum("ij,ij->i", x[:, 1] - x[:, 0], np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 0]))) / 6
    own = np.asarray(space.tets)
    for t in range(mesh.num_tets):
        # the source at the quadrature points in the caller's vertex order; the basis in the space's order
        order = [list(tets[t]).index(n) for n in own[t, :4]]
        at = lam @ values[t][order]
        np.add.at(expected, own[t], v[t] * (weights[:, None] * phi * at[:, None]).sum(axis=0))
    assert np.allclose(linear_load(space, mesh.tets, values), expected, rtol=1e-12, atol=1e-18)


def _slab(n, linear):
    """-k T'' = q z on 0 < z < H, T(0) = 0, insulated above: T = q/(6k) (3 H^2 z - z^3)."""
    q = 4e6 / H
    mesh = box_mesh(0.004, 0.004, H, n // 4, n // 4, n)                # one shape of tetrahedron at every size
    z = np.asarray(mesh.nodes)[np.asarray(mesh.tets)][:, :, 2]
    if linear:
        heat = last_step_heat_3d(mesh, thermal_conductivity=K, prescribed_temperature={"z0": 0.0},
                                 linear_heat_source_density=q * z)
    else:
        heat = solve_steady_heat_3d(mesh, thermal_conductivity=K, prescribed_temperature={"z0": 0.0}, element_order=2,
                                    heat_source_density=q * z.mean(axis=1))
    zz = np.asarray(heat.quadratic_mesh.nodes)[:, 2]
    exact = q / (6 * K) * (3 * H ** 2 * zz - zz ** 3)
    return float(np.max(np.abs(np.asarray(heat.full_temperature) - exact)) / np.max(exact))


def test_a_linear_source_in_a_slab_against_its_closed_form():
    linear = [_slab(n, True) for n in (4, 8, 16)]
    mean = [_slab(n, False) for n in (4, 8, 16)]
    orders = np.log2(np.array(linear[:-1]) / np.array(linear[1:]))
    assert linear[-1] < 1e-4 and np.all(orders > 2.8), (linear, orders)
    assert np.all(np.array(linear) < 0.5 * np.array(mean)), (linear, mean)    # the mean loses the slope


def test_the_public_solve_takes_no_such_source_and_a_wrong_shape_is_refused():
    mesh = box_mesh(0.01, 0.01, 0.01, 1, 1, 1)
    with pytest.raises(TypeError):
        solve_steady_heat_3d(mesh, thermal_conductivity=K, prescribed_temperature={"z0": 0.0}, element_order=2,
                             linear_heat_source_density=np.zeros((mesh.num_tets, 4)))
    with pytest.raises(ValueError, match="four finite values per tetrahedron"):
        last_step_heat_3d(mesh, thermal_conductivity=K, prescribed_temperature={"z0": 0.0},
                          linear_heat_source_density=np.zeros((mesh.num_tets, 3)))


def test_the_last_step_solve_iterates_as_the_public_steady_solve_does(monkeypatch):
    """Passing no preconditioner would factor at every size (31.7 s and 1.7 GB on 66,000 tetrahedra against 6.2 s)."""
    import galerkin._last_step_heat3d as last
    seen = []
    inner = last._thermal3d_p2.solve_steady_heat

    def watched(*args, **kwargs):
        seen.append(kwargs.get("preconditioner"))
        return inner(*args, **kwargs)
    monkeypatch.setattr(last._thermal3d_p2, "solve_steady_heat", watched)
    mesh = box_mesh(0.004, 0.004, H, 1, 1, 4)
    last_step_heat_3d(mesh, thermal_conductivity=K, prescribed_temperature={"z0": 0.0},
                      linear_heat_source_density=np.ones((mesh.num_tets, 4)))
    assert seen == ["diagonal"]
