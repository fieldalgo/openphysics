# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The input checks of galerkin.viscoelastic_flow2d (registration section 5, galerkin._viscoelastic_flow2d_inputs): scalars,
options, the model record, and the inflow conformation, required on every prescribed-velocity tag with inflow and
refused elsewhere, finite, symmetric and positive definite."""
import numpy as np
import pytest

import stokes_cases
from galerkin import _viscoelastic_flow2d_inputs as vi
from galerkin.viscoelastic_flow2d import Giesekus, OldroydB

CLASSES = (OldroydB, Giesekus)
MODEL = OldroydB(polymer_viscosity=0.41, relaxation_time=0.5)


def _channel():
    mesh = stokes_cases.box_mesh(2.0, 1.0, 4, 4)
    inflow = lambda x, y: np.stack([6 * y * (1 - y), 0 * y], axis=-1)            # noqa: E731
    prescribed = {"left": inflow, "bottom": (0.0, 0.0), "top": (0.0, 0.0)}
    return mesh, prescribed


def _prepare(**overrides):
    mesh, prescribed = _channel()
    kwargs = dict(model_record=MODEL, model_classes=CLASSES, solvent_viscosity=0.59, mass_density=0.0,
                  prescribed_velocity=prescribed, traction=None, body_force_density=None,
                  inflow_conformation={"left": np.eye(2)}, element_order=2, coordinate_system="cartesian")
    kwargs.update(overrides)
    return vi.prepare(mesh, **kwargs)


def test_inflow_tag_found_and_conformation_held():
    problem, record, eta_s, rho, inflow = _prepare()
    assert record is MODEL and eta_s == 0.59 and rho == 0.0
    assert list(inflow) == ["left"]
    vertices, values = inflow["left"]
    assert len(vertices) == 5 and values.shape == (5, 2, 2) and np.array_equal(values[0], np.eye(2))


def test_outflow_and_walls_have_no_inflow():
    mesh, prescribed = _channel()
    prescribed = dict(prescribed, right=lambda x, y: np.stack([6 * y * (1 - y), 0 * y], axis=-1))
    problem, *_ = _prepare(prescribed_velocity=prescribed)
    assert vi.inflow_tags(problem, prescribed) == ["left"]


def test_callback_conformation():
    exact = lambda x, y: np.stack([np.stack([1 + y, 0 * y], -1), np.stack([0 * y, 1 + 0 * y], -1)], -2)  # noqa: E731
    problem, *_, inflow = _prepare(inflow_conformation={"left": exact})
    vertices, values = inflow["left"]
    y = problem.coords[vertices, 1]
    assert np.array_equal(values[:, 0, 0], 1 + y) and np.all(values[:, 1, 1] == 1.0)


def test_missing_inflow_conformation_is_refused_by_name():
    with pytest.raises(ValueError, match="'left'.*channel_inflow_conformation"):
        _prepare(inflow_conformation=None)


def test_conformation_on_a_tag_without_inflow_is_refused():
    with pytest.raises(ValueError, match="'bottom' is not a prescribed-velocity tag with inflow"):
        _prepare(inflow_conformation={"left": np.eye(2), "bottom": np.eye(2)})


@pytest.mark.parametrize("bad, message", [
    (np.array([[1.0, 0.5], [0.0, 1.0]]), "symmetric"),
    (np.array([[1.0, 2.0], [2.0, 1.0]]), "positive definite"),
    (np.array([[-1.0, 0.0], [0.0, -1.0]]), "positive definite"),
    (np.array([[np.inf, 0.0], [0.0, 1.0]]), "finite"),
    (np.ones(3), "2x2"),
    (lambda x, y: np.ones((len(x), 3)), "shape"),
    ("I", "SI numbers only"),
], ids=["skew", "indefinite", "negative", "inf", "shape", "callback_shape", "text"])
def test_bad_conformations(bad, message):
    with pytest.raises((ValueError, TypeError), match=message):
        _prepare(inflow_conformation={"left": bad})


@pytest.mark.parametrize("name, value", [("solvent_viscosity", 0.0), ("solvent_viscosity", -1.0),
                                         ("solvent_viscosity", np.nan), ("mass_density", -1.0),
                                         ("mass_density", np.inf)])
def test_scalars(name, value):
    with pytest.raises(ValueError, match=name):
        _prepare(**{name: value})


def test_ucm_is_not_offered():
    with pytest.raises(ValueError, match="solvent_viscosity must be a finite real scalar > 0"):
        _prepare(solvent_viscosity=0.0)


@pytest.mark.parametrize("overrides, message", [
    (dict(element_order=1), "element_order"), (dict(element_order=True), "element_order"),
    (dict(coordinate_system="axisymmetric"), "axisymmetric"), (dict(coordinate_system="polar"), "cartesian"),
    (dict(model_record="OldroydB"), "model"), (dict(model_record=None), "model"),
])
def test_options_and_model(overrides, message):
    with pytest.raises(ValueError, match=message):
        _prepare(**overrides)


def test_boundary_checks_are_the_stokes_ones():
    mesh, prescribed = _channel()
    with pytest.raises(ValueError, match="not a tag"):
        _prepare(prescribed_velocity=dict(prescribed, nowhere=(0.0, 0.0)))
