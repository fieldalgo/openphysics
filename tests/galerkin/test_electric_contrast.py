# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Terminal currents of 2D steady conduction with conductivity ratios up to 1e8.

Registered before the implementation: two layers in series within 1e-10 of the exact current with the good conductor on
either terminal; JAX and PyTorch within 1e-10 of NumPy with one forward factorization, and the derivative of the current
to a layer's conductivity within 1e-8 of the exact one and in agreement with a finite difference; the checks refuse a
wrong solve. The currents used to come from ``K @ V``, and a valid pair of layers was refused from a ratio of 1e5.
"""
import numpy as np
import pytest

from galerkin import Mesh
from galerkin.core import solve as core_solve
from galerkin.electric import solve_steady_electric
from galerkin.mesh import rectangle_mesh

HEIGHT = 0.6


def layers():
    base = rectangle_mesh(1.0, HEIGHT, 8, 12)
    upper = base.nodes[base.triangles].mean(axis=1)[:, 1] > HEIGHT/2
    mesh = Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges, regions=upper.astype(int),
                region_names=["a", "b"])
    return mesh, np.unique(base.boundary["bottom"]), np.unique(base.boundary["top"])


def exact(a, b):
    """A/m through 1 m of the two layers at 1 V."""
    return 1/(HEIGHT/2/a + HEIGHT/2/b)


def solve(mesh, bottom, top, a, b, volts=1.0, **more):
    held = {**{int(i): 0.0 for i in bottom}, **{int(i): volts for i in top}}
    return solve_steady_electric(mesh, electrical_conductivity={"a": a, "b": b}, prescribed_electric_potential=held,
                                 **more)


@pytest.mark.parametrize("ratio", [1.0, 1e4, 1e6, 1e8])
def test_the_exact_current_with_the_good_conductor_on_either_terminal(ratio):
    mesh, bottom, top = layers()
    for a, b in ((1.0, ratio), (ratio, 1.0)):
        solved = solve(mesh, bottom, top, a, b)
        assert solved.reaction_current_per_depth[top].sum() == pytest.approx(exact(a, b), rel=1e-10, abs=0)
        assert solved.reaction_current_per_depth[bottom].sum() == pytest.approx(-exact(a, b), rel=1e-10, abs=0)
        assert solved.joule_power_per_depth == pytest.approx(exact(a, b), rel=1e-10, abs=0)
        assert np.max(np.abs(solved.current_density - [0.0, -exact(a, b)])) <= 1e-10*exact(a, b)


@pytest.mark.parametrize("library", ["jax", "torch"])
@pytest.mark.parametrize("ratio", [1.0, 1e6])
def test_live_values_and_derivatives(library, ratio, monkeypatch):
    module = pytest.importorskip(library)
    mesh, bottom, top = layers()

    def current(a, b):
        return solve(mesh, bottom, top, a, b).reaction_current_per_depth[top].sum()
    made, factor = [], core_solve.splu

    def count(matrix, **options):
        made.append(matrix.shape[0])
        return factor(matrix, **options)
    for a, b in ((1.0, ratio), (ratio, 1.0)):
        plain = current(a, b)
        monkeypatch.setattr(core_solve, "splu", count)
        if library == "jax":
            module.config.update("jax_enable_x64", True)
            made.clear()
            value = current(*map(module.numpy.asarray, (a, b)))
            forward = len(made)
            slopes = module.grad(current, argnums=(0, 1))(*map(module.numpy.asarray, (a, b)))
        else:
            inputs = [module.tensor(v, dtype=module.float64, requires_grad=True) for v in (a, b)]
            made.clear()
            value = current(*inputs)
            forward = len(made)
            slopes = module.autograd.grad(value, inputs)
        assert forward == 1 and float(value) == pytest.approx(plain, rel=1e-10, abs=0)
        for slope, own, step in zip(map(float, slopes), (a, b), ((1e-4*a, 0.0), (0.0, 1e-4*b))):
            assert slope == pytest.approx(exact(a, b)**2*HEIGHT/2/own**2, rel=1e-8, abs=0)
            up, down = current(a + step[0], b + step[1]), current(a - step[0], b - step[1])
            assert slope == pytest.approx((up - down)/(2*sum(step)), rel=2e-8, abs=1e-11*exact(a, b)/own)
        monkeypatch.undo()


FAULTS = ("one wrong node", "held nodes missing", "current density dropped", "factor off",
          "factor of another conductivity")


@pytest.mark.parametrize("fault", FAULTS)
@pytest.mark.parametrize("ratio", [2.0, 1e8])
def test_the_checks_refuse_a_wrong_solve(ratio, fault, monkeypatch):
    mesh, bottom, top = layers()
    plain, matrices, kept = core_solve.scipy_solve_dirichlet, [], {}
    more = {"inward_current_density": {"right": 2.0}}

    def keep(K, *args, **options):
        matrices.append(K)
        return plain(K, *args, **options)
    monkeypatch.setattr(core_solve, "scipy_solve_dirichlet", keep)
    solve(mesh, bottom, top, 1.0, 1.01*ratio, **more)

    def faulty(K, load, held, **options):
        """The fault is in the first solve and in its correction alike."""
        free = np.setdiff1d(np.arange(K.shape[0]), np.concatenate([np.asarray(key) for key in held]))
        if fault == "held nodes missing":
            held = dict(list(held.items())[:-3])
        if fault == "current density dropped":
            load = 0*load
        if fault == "factor of another conductivity":
            K, options = matrices[0], {**options, "cache": kept}
        v = plain(K, load, held, **options)
        if fault == "one wrong node":
            v[free[len(free)//2]] += 1e-3
        if fault == "factor off":
            v[free] *= 1.001
        return v
    monkeypatch.setattr(core_solve, "scipy_solve_dirichlet", faulty)
    with pytest.raises(ValueError, match="electric solve"):
        solve(mesh, bottom, top, 1.0, ratio, **more)
