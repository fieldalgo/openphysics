# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The buckling answer and the refusal do not depend on the numbering of the nodes.

A bar held at one end and pulled at the other: the held face stops the lateral contraction and leaves compression beside
it, so the discrete pencil has a positive factor, 909,219, at a mean stress of 13 times Young's modulus. Until 2026-12-23
two of twelve numberings refused the bar and ten returned that number, by whether the first search converged. Registered
before the change: refusals in the same words, factors within 1e-8, for every numbering; no factor of a real buckling load
moves by more than 1e-8.
"""
import itertools

import numpy as np
import pytest
from galerkin import buckling3d
from galerkin.buckling3d import solve_linear_buckling_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin._stress_level import stress_level

E, NU, PULL = 69e9, 0.33, 1e6
WORDS = "no positive load factor up to 6.9e\\+04, the load at which the prestress reaches Young's modulus"


def bar(seed):
    base = box_mesh(1.0, 0.05, 0.05, 16, 2, 2)
    new = np.random.default_rng(seed).permutation(len(base.nodes)) if seed else np.arange(len(base.nodes))
    nodes = np.empty_like(base.nodes)
    nodes[new] = base.nodes
    mesh = QuadraticMesh3D.from_mesh(Mesh3D(
        nodes, new[base.tets], {name: np.sort(new[ids]) for name, ids in base.boundary.items()},
        tagged_faces={name: new[faces] for name, faces in base.tagged_faces.items()}))
    return mesh, {(int(n), c): 0.0 for n in np.flatnonzero(mesh.nodes[:, 0] < 1e-9) for c in range(3)}


def solve(seed, stress, nu=NU, **options):
    mesh, held = bar(seed)
    return solve_linear_buckling_3d(mesh, youngs_modulus=E, poisson_ratio=nu, prescribed_displacement=held,
                                    traction={"x1": (stress, 0.0, 0.0)}, **options)


def pencil(stress, nu=NU):
    mesh, held = bar(0)
    sigma, _ = buckling3d.prestress_state(mesh, youngs_modulus=E, poisson_ratio=nu, prestress_displacement=held,
                                          traction={"x1": (stress, 0.0, 0.0)}, body_force_density=None, temperature=None,
                                          stress_free_temperature=None, linear_expansion_coefficient=None)
    free = np.setdiff1d(np.arange(3 * mesh.num_nodes), [3 * n + c for n, c in held])
    return (-buckling3d.geometric_stiffness(mesh, sigma)[free][:, free],
            buckling3d.elastic_stiffness(mesh, E, nu)[free][:, free])


def test_a_pulled_bar_is_refused_in_the_same_words_by_every_numbering():
    said = set()
    for seed in range(12):
        with pytest.raises(ValueError, match=f"^{WORDS}") as err:
            solve(seed, PULL)
        said.add(str(err.value))
    assert len(said) == 1, said


def test_the_discrete_factor_of_the_pulled_bar_lies_beyond_linear_elasticity():
    minus, stiffness = pencil(PULL)
    factor = 1 / buckling3d._inverse(minus, stiffness, 1, 1e6)[0][0]            # what the dense pencil gives
    assert abs(factor / 909218.949683 - 1) <= 1e-9 and factor * PULL > 13 * E
    minus, stiffness = pencil(PULL, nu=0.0)                                     # without the contraction there is none
    assert buckling3d.definite_factor(stiffness - 1e8 * minus) is not None


def test_an_inverse_iteration_that_stalls_is_widened(monkeypatch):
    minus, stiffness = pencil(-PULL)
    expected, real, calls = buckling3d._inverse(minus, stiffness, 3, 1e4)[0][:3], buckling3d.eigsh, []

    def eigsh(*args, **options):
        calls.append(options)
        return real(*args, **({**options, "ncv": options["k"] + 1, "maxiter": 1} if len(calls) == 1 else options))
    monkeypatch.setattr(buckling3d, "eigsh", eigsh)
    assert np.allclose(buckling3d._inverse(minus, stiffness, 3, 1e4)[0][:3], expected, rtol=1e-8, atol=0)
    assert len(calls) == 2 and calls[1]["ncv"] > calls[0]["k"] + 1


def test_a_pushed_bar_has_the_same_factors_under_every_numbering(monkeypatch):
    direct = solve(0, -PULL, mode_count=3).load_factor
    for seed in range(1, 6):
        assert np.allclose(solve(seed, -PULL, mode_count=3).load_factor, direct, rtol=1e-8, atol=0)
    minus, stiffness = pencil(-PULL)
    assert np.allclose(1 / buckling3d._inverse(minus, stiffness, 3, 1e4)[0][:3], direct, rtol=1e-8, atol=0)
    # neither search finds them: inverse iteration does
    monkeypatch.setattr(buckling3d, "LA_ITERATIONS", 1)
    monkeypatch.setattr(buckling3d, "LM_LIMIT", 1)
    monkeypatch.setattr(buckling3d, "eigsh", _nothing_positive(buckling3d.eigsh))
    assert np.allclose(solve(0, -PULL, mode_count=3).load_factor, direct, rtol=1e-8, atol=0)


def _nothing_positive(original):
    def search(operator, **options):
        theta, vectors = original(operator, **options)
        return (-np.abs(theta) if options["which"] == "LM" and "sigma" not in options else theta), vectors
    return search


def grid(xs, ys, zs, keep):
    """Kuhn tetrahedra of the kept cells of a tensor grid."""
    p = np.stack(np.meshgrid(xs, ys, zs, indexing="ij"), axis=-1).reshape(-1, 3)
    cells = np.stack(np.meshgrid(*(np.arange(len(v) - 1) for v in (xs, ys, zs)), indexing="ij"), axis=-1).reshape(-1, 3)
    centre = np.stack([(v[c] + v[c + 1]) / 2 for v, c in zip((xs, ys, zs), cells.T)], axis=1)
    cells = cells[keep(centre)]
    tets = []
    for order in itertools.permutations(range(3)):
        corner = np.zeros((4, 3), int)
        for step, axis in enumerate(order):
            corner[step + 1:, axis] += 1
        q = cells[:, None] + corner
        tets.append((q[..., 0] * len(ys) + q[..., 1]) * len(zs) + q[..., 2])
    used, tets = np.unique(np.concatenate(tets), return_inverse=True)
    p, tets = p[used], tets.reshape(-1, 4)
    a, b, c, d = (p[tets[:, i]] for i in range(4))
    left = np.einsum("ti,ti->t", np.cross(b - a, c - a), d - a) < 0
    tets[left] = tets[left][:, [0, 2, 1, 3]]
    return p, tets


def graded(low, high, at, smallest, largest):
    def side(length):
        points, step = [0.0], smallest
        while points[-1] + 1.3 * step < length:
            points.append(points[-1] + step)
            step = min(1.6 * step, largest)
        return np.array([*points, length])
    return np.concatenate([at - side(at - low)[::-1] if at > low else [], at + side(high - at)])


def held_by_lines(cells):
    """A 10 x 10 x 100 mm column pushed up from below; a cap joins it to two straps, held along a line each at their lower
    ends and therefore pulled. The cells beside the lines are 10 mm / ``cells`` wide. SI, (mesh, supports)."""
    h = 0.01 / cells
    strap = graded(0.010, 0.014, 0.012, h, 0.002)
    xs = np.unique(np.round(np.concatenate([np.linspace(-5e-3, 5e-3, 5), strap, -strap, [7.5e-3, -7.5e-3]]), 14))
    zs = np.unique(np.round(np.concatenate([graded(0.0, 0.1, 0.0, h, 0.005), [0.105, 0.11]]), 14))
    p, tets = grid(xs, np.linspace(0, 0.01, 3), zs, lambda c: (abs(c[:, 0]) < 5e-3) | (c[:, 2] > 0.1) | (abs(c[:, 0]) > 0.01))
    mesh = Mesh3D(p, tets, {})
    faces = mesh.outward_boundary_faces()
    push = np.all((p[faces][:, :, 2] < 1e-9) & (abs(p[faces][:, :, 0]) < 5.001e-3), axis=1)
    mesh.tagged_faces = {"push": faces[push], "rest": faces[~push]}
    mesh.boundary = {name: np.unique(f) for name, f in mesh.tagged_faces.items()}
    line = np.flatnonzero((abs(abs(p[:, 0]) - 0.012) < 1e-9) & (p[:, 2] < 1e-9))
    return mesh, {**{(int(n), c): 0.0 for n in line for c in range(3)},
                  **{(int(n), c): 0.0 for n in mesh.boundary["push"] for c in (0, 1)}}


def test_a_real_buckling_load_is_kept_where_a_held_line_concentrates_the_stress(monkeypatch):
    """Review BN-1: the largest stress of an element grows as the mesh is refined at the lines; it set the limit, which fell
    from 32,000 to 560 times the load and below the column's own factor, 1,806 on quadratic elements."""
    limits, original = [], buckling3d._stress_limit
    monkeypatch.setattr(buckling3d, "_stress_limit", lambda *a: limits.append(original(*a)[0]) or original(*a))
    factors = []
    for cells in (4, 256):
        mesh, held = held_by_lines(cells)
        factors.append(solve_linear_buckling_3d(mesh, youngs_modulus=200e9, poisson_ratio=0.3, prescribed_displacement=held,
                                                traction={"push": (0.0, 0.0, 1e6)}).load_factor[0])
    print("limits", limits, "factors", factors)
    assert abs(limits[1] / limits[0] - 1) <= 0.2 and min(limits) > 5 * max(factors)
    assert abs(factors[1] / factors[0] - 1) <= 0.05


def test_the_level_of_a_stress():
    # beside a held point the stress falls as 1/r^2 from r = h: its share of the integral goes with h
    def body(h):
        r = np.geomspace(h, 0.05, 4000)
        middle, shell = np.sqrt(r[1:] * r[:-1]), 4 / 3 * np.pi * np.diff(r ** 3)
        return stress_level([*(1 + 1e-4 / middle ** 2), 1.0], [*shell, 1e-2])
    assert abs(body(1e-6) / body(1e-3) - 1) <= 1e-3
    assert stress_level([1.0, 0.0], [1.0, 1e6]) == 1.0                          # a part that carries nothing
    assert stress_level([0.0, 0.0], [1.0, 1.0]) == 0.0


def test_the_refusal_names_the_region_that_reaches_its_modulus():
    base = box_mesh(1.0, 0.05, 0.05, 16, 2, 2)
    soft = (base.nodes[base.tets].mean(axis=1)[:, 0] > 0.5).astype(int)
    mesh = Mesh3D(base.nodes, base.tets, base.boundary, tagged_faces=base.tagged_faces, regions=soft,
                  region_names=["steel", "rubber"])
    with pytest.raises(ValueError, match=r"^no positive load factor up to .*, the load at which the prestress in region 'rubber' "
                                         r"reaches Young's modulus: .* a larger factor of the discrete equations is not returned"):
        solve_linear_buckling_3d(mesh, youngs_modulus={"steel": 2e11, "rubber": 1e7}, poisson_ratio=NU,
                                 prescribed_displacement={(int(n), c): 0.0 for n in base.boundary["x0"] for c in range(3)},
                                 traction={"x1": (1e3, 0.0, 0.0)})
