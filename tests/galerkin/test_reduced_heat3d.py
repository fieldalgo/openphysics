# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Reduced basis for 3D steady heat: build_reduced_steady_heat_3d against closed forms and full solves.

The cases (R1, R2, R2f) and gates were registered before any result; see
docs/packages/galerkin/reduced_heat3d.md. Training: 512 log-uniform parameters (seed 0). Test set: 64
log-uniform parameters (seed 1), disjoint from the training set. The relative energy error is
||T_h - T_N||_mu / ||T_h - lift||_mu, with lift the constant first prescribed temperature plus the zero
extension of the other prescribed differences.
"""
import numpy as np
import pytest

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.reduced_heat3d import ReducedSteadyHeat3DResult, build_reduced_steady_heat_3d

T0, T_AMBIENT = 300.0, 400.0


def regioned(box, labels, names):
    return Mesh3D(box.nodes, box.tets, regions=labels, region_names=names, tagged_faces=box.tagged_faces)


def slab():
    """R1: x in [0, 1], regions a (x < 1/2) and b, T = 300 K on x0, convection to 400 K on x1."""
    box = box_mesh(1.0, 0.1, 0.1, 40, 2, 2)
    centroid = box.nodes[box.tets].mean(axis=1)
    return regioned(box, (centroid[:, 0] > 0.5).astype(int), ["a", "b"])


SLAB_RANGE = {"thermal_conductivity": {"a": (1.0, 100.0), "b": (1.0, 100.0)},
              "heat_transfer_coefficient": {"x1": (1.0, 1000.0)}}


def slab_model(mesh, **options):
    return build_reduced_steady_heat_3d(mesh, parameter_range=SLAB_RANGE,
                                        prescribed_temperature={int(i): T0 for i in mesh.boundary["x0"]},
                                        ambient_temperature={"x1": T_AMBIENT}, **options)


def slab_exact(x, ka, kb, h):
    """Series resistances: q = (T_amb - T0)/(1/(2 ka) + 1/(2 kb) + 1/h), piecewise linear T."""
    q = (T_AMBIENT - T0)/(0.5/ka + 0.5/kb + 1/h)
    return np.where(x <= 0.5, T0 + q*x/ka, T0 + q*0.5/ka + q*(x - 0.5)/kb)


def sample_set(bounds, seed=1, size=64):
    logs = np.log(np.asarray(bounds))
    return np.exp(logs[:, 0] + np.random.default_rng(seed).random((size, len(logs)))*(logs[:, 1] - logs[:, 0]))


@pytest.fixture(scope="module")
def r1():
    mesh = slab()
    return mesh, slab_model(mesh)


# -- R1: the slab against its closed form -------------------------------------------------------------------

def test_r1_basis_size_and_closed_form(r1, record_property):
    # Registered: N <= 4 (predicted 2: T - lift = q/k_a phi_1 + q/k_b phi_2), nodal difference from the
    # closed form <= 1e-10 (T_amb - T0) on every test parameter.
    mesh, model = r1
    assert model.reduced_basis_size <= 4
    tests = sample_set(model.parameter_bounds)
    assert not (tests[:, None, :] == model.training_parameters[None]).all(axis=2).any()
    worst = 0.0
    for ka, kb, h in tests:
        result = model.solve(thermal_conductivity={"a": ka, "b": kb}, heat_transfer_coefficient={"x1": h})
        exact = slab_exact(mesh.nodes[:, 0], ka, kb, h)
        worst = max(worst, float(np.max(np.abs(result.temperature - exact)))/(T_AMBIENT - T0))
    record_property("r1", {"basis_size": model.reduced_basis_size, "nodal_difference": worst})
    assert worst <= 1e-10, worst


def _energy_errors(model, mu):
    """Relative energy error and the effectivity of the bound at mu (from the full-order free solve)."""
    affine = model._affine
    full = affine.full(mu)
    coefficients, bound = affine.online(mu, model.reference_parameter)
    reduced = model.basis @ coefficients
    matrix = sum(t*op for t, op in zip(mu, affine.operators))
    error = full - reduced
    energy = np.sqrt(error @ (matrix @ error))
    size = np.sqrt(full @ (matrix @ full))
    reduced_size = np.sqrt(reduced @ (matrix @ reduced))
    ratios = mu/model.reference_parameter
    return energy/size, bound*reduced_size/energy if energy else np.inf, np.sqrt(ratios.max()/ratios.min())


def test_r1_bound_is_an_upper_bound(r1, record_property):
    # Registered (2), reported for R1: 1 <= eta <= sqrt(gamma_UB/alpha_LB) (<= 31.6) at every test parameter
    # whose relative error exceeds 1e-12; the excluded count is reported.
    _, model = r1
    etas, excluded = [], 0
    for mu in sample_set(model.parameter_bounds):
        relative, eta, ceiling = _energy_errors(model, mu)
        if relative <= 1e-12:
            excluded += 1
            continue
        etas.append(eta)
        assert 1.0 <= eta <= ceiling, (mu, eta, ceiling)
    record_property("r1_effectivity", {"excluded": excluded, "max": max(etas, default=None)})


# -- (6) properties ------------------------------------------------------------------------------------------

def test_basis_is_x_orthonormal_and_reproduces_the_chosen_parameters(r1):
    _, model = r1
    inner = model._affine.inner
    gram = model.basis.T @ (inner @ model.basis)
    assert np.max(np.abs(gram - np.eye(len(gram)))) <= 1e-12
    for mu in model.chosen_parameters:
        relative, *_ = _energy_errors(model, mu)
        assert relative <= 1e-10, (mu, relative)


def test_same_seed_builds_are_bit_identical():
    # Registered: same process, BLAS threads as the process started; basis, chosen parameters and training
    # bounds bit identical.
    mesh = slab()
    first, second = slab_model(mesh), slab_model(mesh)
    assert np.array_equal(first.basis, second.basis)
    assert np.array_equal(first.chosen_parameters, second.chosen_parameters)
    assert np.array_equal(first.training_bound, second.training_bound)


def test_result_surface(r1):
    _, model = r1
    result = model.solve(thermal_conductivity={"a": 2.0, "b": 3.0}, heat_transfer_coefficient={"x1": 5.0})
    assert isinstance(result, ReducedSteadyHeat3DResult)
    assert result.reduced_basis_size == model.reduced_basis_size == len(result.reduced_coefficients)
    assert not result.temperature.flags.writeable
    bare = model.solve(thermal_conductivity={"a": 2.0, "b": 3.0}, heat_transfer_coefficient={"x1": 5.0},
                       reconstruct=False)
    assert bare.temperature is None and bare.relative_error_bound == result.relative_error_bound
    import json
    from importlib import resources
    quantities = json.loads(resources.files("physmat").joinpath("quantities.json").read_text())["quantities"]
    for name, unit in result.units.items():
        assert name in quantities and quantities[name]["unit"] == unit, name


# -- (5) refusals ---------------------------------------------------------------------------------------------

def test_refusals(r1):
    mesh, model = r1
    ok = {"thermal_conductivity": {"a": 2.0, "b": 3.0}, "heat_transfer_coefficient": {"x1": 5.0}}
    with pytest.raises(ValueError, match="outside the trained range"):
        model.solve(**{**ok, "thermal_conductivity": {"a": 0.5, "b": 3.0}})
    with pytest.raises(ValueError, match="needs a value for 'b'"):
        model.solve(**{**ok, "thermal_conductivity": {"a": 2.0}})
    with pytest.raises(ValueError, match="not parameters of the model"):
        model.solve(**{**ok, "heat_transfer_coefficient": {"x1": 5.0, "x0": 1.0}})
    with pytest.raises(TypeError, match="SI numbers only"):
        model.solve(**{**ok, "thermal_conductivity": {"a": "2 W/(m K)", "b": 3.0}})
    fixed = {int(i): T0 for i in mesh.boundary["x0"]}
    build = dict(parameter_range=SLAB_RANGE, prescribed_temperature=fixed, ambient_temperature={"x1": T_AMBIENT})
    with pytest.raises(ValueError, match="0 < low <= high"):
        build_reduced_steady_heat_3d(mesh, **{**build, "parameter_range": {
            "thermal_conductivity": {"a": (0.0, 1.0), "b": (1.0, 2.0)}, "heat_transfer_coefficient": {"x1": (1, 2)}}})
    with pytest.raises(ValueError, match="0 < low <= high"):
        build_reduced_steady_heat_3d(mesh, **{**build, "parameter_range": {
            "thermal_conductivity": {"a": (1.0, 2.0), "b": (1.0, 2.0)}, "heat_transfer_coefficient": {"x1": (0, 2)}}})
    with pytest.raises(ValueError, match="for every region"):
        build_reduced_steady_heat_3d(mesh, **{**build, "parameter_range": {
            "thermal_conductivity": {"a": (1.0, 2.0)}, "heat_transfer_coefficient": {"x1": (1, 2)}}})
    with pytest.raises(ValueError, match="max_basis 1 reached"):
        build_reduced_steady_heat_3d(mesh, **build, max_basis=1)
    with pytest.raises(ValueError, match="relative_tolerance"):
        build_reduced_steady_heat_3d(mesh, **build, relative_tolerance=0.0)
    with pytest.raises(ValueError, match="ambient_temperature"):
        build_reduced_steady_heat_3d(mesh, **{**build, "ambient_temperature": {}})
    with pytest.raises(ValueError, match="needs a prescribed node or a convection face"):
        _floating_component()
    with pytest.raises(TypeError, match="SI numbers only"):
        build_reduced_steady_heat_3d(mesh, **{**build, "relative_tolerance": "1e-6"})
    with pytest.raises(TypeError, match="P1 galerkin.Mesh3D"):
        build_reduced_steady_heat_3d(object(), **build)
    unnamed = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    with pytest.raises(ValueError, match="for every region"):
        build_reduced_steady_heat_3d(unnamed, parameter_range={"thermal_conductivity": {}},
                                     prescribed_temperature={int(i): T0 for i in unnamed.boundary["x0"]})


def _floating_component():
    """Two disjoint cubes, only one of them held: refused."""
    one = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    nodes = np.vstack([one.nodes, one.nodes + [3.0, 0.0, 0.0]])
    tets = np.vstack([one.tets, one.tets + len(one.nodes)])
    faces = {tag: np.vstack([f, f + len(one.nodes)]) for tag, f in one.tagged_faces.items()}
    mesh = Mesh3D(nodes, tets, regions=np.zeros(len(tets), dtype=int), region_names=["s"], tagged_faces=faces)
    held = {int(i): T0 for i in one.boundary["x0"]}
    build_reduced_steady_heat_3d(mesh, parameter_range={"thermal_conductivity": {"s": (1.0, 2.0)}},
                                 prescribed_temperature=held)
