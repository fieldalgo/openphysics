# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The buckling answer and the refusal do not depend on the numbering of the nodes.

A bar held at one end and pulled at the other: the held face stops the lateral contraction and leaves compression beside
it, so the discrete pencil has a positive factor, 909,219, at a mean stress of 13 times Young's modulus. Until 2026-12-23
two of twelve numberings refused the bar and ten returned that number, by whether the first search converged. Registered
before the change: refusals in the same words, factors within 1e-8, for every numbering; no factor of a real buckling load
moves by more than 1e-8.
"""
import numpy as np
import pytest
from galerkin import buckling3d
from galerkin.buckling3d import solve_linear_buckling_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

E, NU, PULL = 69e9, 0.33, 1e6
WORDS = "no positive load factor: the prestress does not compress any mode before its largest principal stress reaches"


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
    assert buckling3d._definite(stiffness - 1e8 * minus) is not None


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
