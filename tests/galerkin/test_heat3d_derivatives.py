# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Derivatives of steady 3D heat conduction with respect to its data (JAX and PyTorch).

Pre-registered on 2026-12-07 before the implementation ran (HQ work file
openphysics-galerkin-heat3d-derivatives, C1-C6); every comparison is relative (abs=0):

- C1 closed forms on a slab box (Dirichlet at x0, convection or flux at x1, insulated sides): P1 is
  exact for the linear temperature, so T(L), the heat rate and their derivatives with respect to k,
  h, the ambient and the Dirichlet value are within 1e-10 (the reduced system's 1-norm condition
  estimate is 1.6e3 on this mesh: kappa * eps = 3.5e-13). A uniform source's reaction total is -Q V
  exactly, its derivative -V.
- C2 central differences (relative step 1e-6) of a weighted temperature sum on a two-region box with
  every input live: within 1e-7.
- C3 every field of the live solve against the NumPy solve of the same numbers: within 1e-12 of the
  field's largest magnitude.
- C4 the adjoint (jax.jacrev) against the direct sensitivity method (pre-registered as jax.jacfwd, which
  JAX refuses through core.solve's custom_vjp), and JAX against PyTorch: within 1e-12.
- C6 without JAX or PyTorch these cases skip (pytest.importorskip), as the 2D derivative tests do.
The cases call the internal entry ``_thermal3d_live.solve_steady_heat_3d_live`` with the ordinary
solve; the public solver dispatches to it.
"""
from __future__ import annotations

import numpy as np
import pytest

from galerkin import thermal3d
from galerkin._thermal3d_live import solve_steady_heat_3d_live
from galerkin.core.tets import tet_gradients
from galerkin.mesh3d import Mesh3D, box_mesh

BACKENDS = ["jax", "torch"]
L, WIDTH = 1.0, 0.2
AREA = WIDTH * WIDTH
SLAB = box_mesh(L, WIDTH, WIDTH, 20, 4, 4)
HOT = {int(i): 350.0 for i in SLAB.boundary["x0"]}
FAR = np.flatnonzero(np.isclose(SLAB.nodes[:, 0], L))
NEAR = np.flatnonzero(np.isclose(SLAB.nodes[:, 0], 0.0))


def ordinary(mesh, **inputs):
    return thermal3d._solve_steady_heat_3d(mesh, iterate=True, **inputs)


def solve(mesh, **inputs):
    return solve_steady_heat_3d_live(mesh, solve=ordinary, **inputs)


def _jax():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    return jax


def _torch():
    return pytest.importorskip("torch")


def gradient(name, function, values):
    """d function / d values (a list of floats) through the backend's reverse mode."""
    if name == "jax":
        jax = _jax()
        args = [jax.numpy.asarray(v, dtype=jax.numpy.float64) for v in values]
        return np.asarray(jax.grad(function, argnums=tuple(range(len(args))))(*args), dtype=float)
    torch = _torch()
    args = [torch.tensor(v, dtype=torch.float64, requires_grad=True) for v in values]
    function(*args).backward()
    return np.array([a.grad.item() for a in args])


def value(name, function, values):
    if name == "jax":
        jnp = _jax().numpy
        return float(function(*[jnp.asarray(v, dtype=jnp.float64) for v in values]))
    torch = _torch()
    return float(function(*[torch.tensor(v, dtype=torch.float64) for v in values]).detach())


def mean(x, nodes):
    return x[nodes].sum() / len(nodes)


# -- C1 closed forms ------------------------------------------------------------------------------

@pytest.mark.parametrize("name", BACKENDS)
def test_c1_convection_slab_temperature_heat_rate_and_derivatives_are_the_closed_forms(name):
    k, h, hot, ambient = 2.0, 5.0, 350.0, 300.0

    def far_temperature(k, h, hot, ambient):
        result = solve(SLAB, thermal_conductivity=k, prescribed_temperature={i: hot for i in HOT},
                       convection={"x1": (h, ambient)})
        return mean(result.temperature, FAR)

    def heat_rate(k, h, hot, ambient):
        result = solve(SLAB, thermal_conductivity=k, prescribed_temperature={i: hot for i in HOT},
                       convection={"x1": (h, ambient)})
        return result.reaction_heat_rate[NEAR].sum()

    R = L / k + 1 / h
    D = hot - ambient
    T_far = ambient + D / (h * R)
    expected_T = [D * L / (k ** 2 * h * R ** 2),             # dT/dk
                  -D * L / (k * (h * R) ** 2),               # dT/dh
                  1 / (h * R),                               # dT/dT_hot
                  1 - 1 / (h * R)]                           # dT/dT_ambient
    q = D * AREA / R
    expected_q = [D * AREA * L / (k * k * R * R), D * AREA / (h * h * R * R), AREA / R, -AREA / R]
    inputs = [k, h, hot, ambient]
    assert value(name, far_temperature, inputs) == pytest.approx(T_far, rel=1e-10, abs=0)
    assert value(name, heat_rate, inputs) == pytest.approx(q, rel=1e-10, abs=0)
    assert gradient(name, far_temperature, inputs) == pytest.approx(expected_T, rel=1e-10, abs=0)
    assert gradient(name, heat_rate, inputs) == pytest.approx(expected_q, rel=1e-10, abs=0)


@pytest.mark.parametrize("name", BACKENDS)
def test_c1_flux_slab_temperature_and_derivatives_are_the_closed_forms(name):
    k, flux, hot = 2.0, 30.0, 350.0

    def far_temperature(k, flux, hot):
        result = solve(SLAB, thermal_conductivity=k, prescribed_temperature={i: hot for i in HOT},
                       inward_heat_flux={"x1": flux})
        return mean(result.temperature, FAR)

    inputs = [k, flux, hot]
    assert value(name, far_temperature, inputs) == pytest.approx(hot + flux * L / k, rel=1e-10, abs=0)
    assert gradient(name, far_temperature, inputs) == pytest.approx([-flux * L / k ** 2, L / k, 1.0],
                                                                    rel=1e-10, abs=0)


@pytest.mark.parametrize("name", BACKENDS)
@pytest.mark.parametrize("form", ["scalar", "callback"])
def test_c1_a_uniform_source_s_reaction_total_is_minus_q_v_and_its_derivative_minus_v(name, form):
    volume = L * AREA

    def reaction_total(Q):
        source = Q if form == "scalar" else (lambda centroids: _ones_like(Q, len(centroids)) * Q)
        result = solve(SLAB, thermal_conductivity=2.0, prescribed_temperature=HOT, heat_source_density=source)
        return result.reaction_heat_rate.sum()

    assert value(name, reaction_total, [1e4]) == pytest.approx(-1e4 * volume, rel=1e-10, abs=0)
    assert gradient(name, reaction_total, [1e4]) == pytest.approx([-volume], rel=1e-10, abs=0)


def _ones_like(Q, count):
    """A live (count,) array of ones in Q's library (the callback must return live values)."""
    if type(Q).__module__.startswith("torch"):
        import torch
        return torch.ones(count, dtype=torch.float64)
    import jax.numpy as jnp
    return jnp.ones(count, dtype=jnp.float64)


# -- a two-region box with every input live (C2-C4) ------------------------------------------------

def two_regions():
    box = box_mesh(1.0, 0.4, 0.3, 8, 4, 3)
    centroids = box.nodes[box.tets].mean(axis=1)
    regions = (centroids[:, 0] > 0.5).astype(int)
    return Mesh3D(box.nodes, box.tets, regions=regions, region_names=["core", "shell"],
                  tagged_faces=box.tagged_faces)


TWO = two_regions()
WEIGHTS = np.random.default_rng(20261207).uniform(0.5, 1.5, TWO.num_nodes)
#: k_core, k_shell, Q_core, Q_shell, T_hot, flux, h, ambient
POINT = [3.0, 0.7, 2e3, -5e2, 350.0, 40.0, 8.0, 290.0]


def inputs_of(values):
    k0, k1, q0, q1, hot, flux, h, ambient = values
    return dict(thermal_conductivity={"core": k0, "shell": k1}, heat_source_density={"core": q0, "shell": q1},
                prescribed_temperature={int(i): hot for i in TWO.boundary["x0"]},
                inward_heat_flux={"y0": flux}, convection={"x1": (h, ambient), "z1": (0.5 * h, ambient + 10.0)})


def weighted(*values):
    result = solve(TWO, **inputs_of(values))
    T = result.temperature
    if type(T).__module__.startswith("torch"):
        import torch
        return (T * torch.as_tensor(WEIGHTS)).sum()
    return (T * WEIGHTS).sum()


@pytest.mark.parametrize("name", BACKENDS)
def test_c2_every_input_s_derivative_matches_central_differences(name):
    grad = gradient(name, weighted, POINT)

    def numbers(values):
        T = ordinary(TWO, **inputs_of(values)).temperature
        return float((T * WEIGHTS).sum())

    central = []
    for i, x in enumerate(POINT):
        step = 1e-6 * abs(x)
        up, down = list(POINT), list(POINT)
        up[i] += step
        down[i] -= step
        central.append((numbers(up) - numbers(down)) / (2 * step))
    assert grad == pytest.approx(central, rel=1e-7, abs=0)


FIELDS = ("temperature", "heat_flux", "generated_heat_rate", "reaction_heat_rate", "residual_heat_rate",
          "thermal_conductivity", "heat_source_density", "outward_prescribed_heat_rate",
          "outward_convective_heat_rate")


@pytest.mark.parametrize("name", BACKENDS)
def test_c3_the_live_solve_gives_the_numbers_of_the_numpy_solve(name):
    if name == "jax":
        jnp = _jax().numpy
        live = [jnp.asarray(v, dtype=jnp.float64) for v in POINT]
    else:
        torch = _torch()
        live = [torch.tensor(v, dtype=torch.float64) for v in POINT]
    result = solve(TWO, **inputs_of(live))
    numpy = ordinary(TWO, **inputs_of(POINT))
    for field in FIELDS:
        got = np.asarray(getattr(result, field) if name == "jax" else getattr(result, field).detach().numpy())
        want = np.asarray(getattr(numpy, field))
        scale = float(np.abs(want).max())
        assert float(np.abs(got - want).max()) <= 1e-12 * scale, field
    assert result.relative_conservation_residual == numpy.relative_conservation_residual
    assert np.array_equal(result.prescribed_node_ids, numpy.prescribed_node_ids)


def _face_terms(mesh, tag):
    """The unit convection matrix (P1 face mass) and unit face load (area / 3 per node) of one tag."""
    import scipy.sparse as sp
    faces = mesh.tagged_faces[tag]
    p = mesh.nodes[faces]
    area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    entries = area[:, None, None] / 12 * (np.ones((3, 3)) + np.eye(3))
    mass = sp.coo_matrix((entries.ravel(), (np.repeat(faces, 3, axis=1).ravel(), np.tile(faces, (1, 3)).ravel())),
                         shape=(mesh.num_nodes,) * 2).tocsr()
    load = np.zeros(mesh.num_nodes)
    np.add.at(load, faces, (area / 3)[:, None])
    return mass, load


def direct_sensitivities(values):
    """d(weighted)/d(values) by the direct method: the tangent system A dT = db - dA T, assembled in NumPy
    from the inputs' unit terms (A and b are linear in each input) and solved by SciPy's LU."""
    import scipy.sparse.linalg as sla
    from galerkin.assembly3d import assemble_stiffness_3d
    k0, k1, q0, q1, hot, flux, h, ambient = values
    in_region = [TWO.regions == r for r in (0, 1)]
    K_unit = [assemble_stiffness_3d(TWO, mask.astype(float)).tocsr() for mask in in_region]
    _, volume = tet_gradients(TWO)
    b_unit = []
    for mask in in_region:
        load = np.zeros(TWO.num_nodes)
        np.add.at(load, TWO.tets, (mask * volume / 4)[:, None])
        b_unit.append(load)
    H1, c1 = _face_terms(TWO, "x1")
    H2, c2 = _face_terms(TWO, "z1")
    _, f_y0 = _face_terms(TWO, "y0")
    A = k0 * K_unit[0] + k1 * K_unit[1] + h * H1 + 0.5 * h * H2
    T = np.asarray(ordinary(TWO, **inputs_of(values)).temperature)
    fixed = np.unique(TWO.boundary["x0"])
    free = np.setdiff1d(np.arange(TWO.num_nodes), fixed)
    # (dA/dp, db/dp, dT_fixed/dp) for each input, in POINT's order
    derivatives = [(K_unit[0], np.zeros(TWO.num_nodes), 0.0), (K_unit[1], np.zeros(TWO.num_nodes), 0.0),
                   (None, b_unit[0], 0.0), (None, b_unit[1], 0.0), (None, np.zeros(TWO.num_nodes), 1.0),
                   (None, f_y0, 0.0), (H1 + 0.5 * H2, ambient * c1 + 0.5 * (ambient + 10.0) * c2, 0.0),
                   (None, h * c1 + 0.5 * h * c2, 0.0)]
    lu = sla.splu(A[free][:, free].tocsc())
    out = []
    for dA, db, dfixed in derivatives:
        dT = np.zeros(TWO.num_nodes)
        dT[fixed] = dfixed
        rhs = db - (dA @ T if dA is not None else 0.0) - A @ dT
        dT[free] = lu.solve(rhs[free])
        out.append(float(WEIGHTS @ dT))
    return np.array(out)


def test_c4_the_adjoint_equals_the_direct_method():
    """C4 was pre-registered against jax.jacfwd; core.solve is a jax.custom_vjp, which JAX does not run in
    forward mode, so the direct side is the direct sensitivity method above (independent of the adjoint)."""
    jax = _jax()
    jnp = jax.numpy
    x = jnp.asarray(POINT, dtype=jnp.float64)
    reverse = np.asarray(jax.jacrev(lambda v: weighted(*[v[i] for i in range(len(POINT))]))(x))
    assert reverse == pytest.approx(direct_sensitivities(POINT), rel=1e-12, abs=0)


def test_c4_jax_and_pytorch_give_the_same_gradient():
    assert gradient("jax", weighted, POINT) == pytest.approx(gradient("torch", weighted, POINT), rel=1e-12, abs=0)


def test_jax_and_pytorch_together_or_single_precision_are_refused():
    jax = _jax()
    torch = _torch()
    with pytest.raises(TypeError):
        solve(SLAB, thermal_conductivity=jax.numpy.asarray(2.0), prescribed_temperature=HOT,
              convection={"x1": (torch.tensor(5.0, dtype=torch.float64), 300.0)})
    with pytest.raises(TypeError, match="float64"):
        solve(SLAB, thermal_conductivity=torch.tensor(2.0, dtype=torch.float32), prescribed_temperature=HOT)


# -- the public solver (thermal3d.solve_steady_heat_3d dispatches live data to the entry above) -----------

@pytest.mark.parametrize("name", BACKENDS)
def test_the_public_solver_gives_the_internal_entry_s_values_and_derivatives(name):
    def far(k, h):
        result = thermal3d.solve_steady_heat_3d(SLAB, thermal_conductivity=k, prescribed_temperature=HOT,
                                                convection={"x1": (h, 300.0)})
        return mean(result.temperature, FAR)

    def internal(k, h):
        result = solve(SLAB, thermal_conductivity=k, prescribed_temperature=HOT, convection={"x1": (h, 300.0)})
        return mean(result.temperature, FAR)

    assert value(name, far, [2.0, 5.0]) == value(name, internal, [2.0, 5.0])
    assert list(gradient(name, far, [2.0, 5.0])) == list(gradient(name, internal, [2.0, 5.0]))


@pytest.mark.parametrize("option, words", [
    (dict(radiation={"x1": (0.5, 300.0)}), "radiation: its Newton solve is nonlinear in T"),
    (dict(natural_convection={"x1": (2.0, 300.0)}), "natural_convection: its Newton solve is nonlinear in T"),
    (dict(thermal_contact_conductance={("x1", "y1"): 1.0}), "thermal_contact_conductance: the contact solve"),
])
def test_live_data_with_a_nonlinear_or_contact_term_is_refused_with_its_reason(option, words):
    jnp = _jax().numpy
    with pytest.raises(TypeError, match=words):
        thermal3d.solve_steady_heat_3d(SLAB, thermal_conductivity=jnp.asarray(2.0), prescribed_temperature=HOT,
                                       **option)


def test_live_data_with_a_motion_is_refused_with_its_reason():
    jnp = _jax().numpy
    from galerkin.shape import MeshMotion
    motion = MeshMotion(design_velocity=np.zeros((SLAB.num_nodes, 3)), t=jnp.asarray(0.0))
    with pytest.raises(TypeError, match="motion: a shape derivative takes NumPy data"):
        thermal3d.solve_steady_heat_3d(SLAB, thermal_conductivity=jnp.asarray(2.0), prescribed_temperature=HOT,
                                       motion=motion)


def test_a_numpy_callback_is_called_once_and_the_numpy_solve_is_unchanged():
    calls = []

    def source(centroids):
        calls.append(centroids.shape)
        return 1e3 * centroids[:, 0]

    with_callback = thermal3d.solve_steady_heat_3d(SLAB, thermal_conductivity=2.0, prescribed_temperature=HOT,
                                                   heat_source_density=source, convection={"x1": (5.0, 300.0)})
    assert calls == [(SLAB.num_tets, 3)]
    centroids = SLAB.nodes[SLAB.tets].mean(axis=1)
    with_array = ordinary(SLAB, thermal_conductivity=2.0, prescribed_temperature=HOT,
                          heat_source_density=1e3 * centroids[:, 0], convection={"x1": (5.0, 300.0)})
    assert np.array_equal(with_callback.temperature, with_array.temperature)
    assert np.array_equal(with_callback.heat_source_density, with_array.heat_source_density)
