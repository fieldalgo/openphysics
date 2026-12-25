# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-LOAD-STEPS`` of ``mechanics.finite_strain_plasticity3d``: load steps in which yielding points rotate far.

- the rotation of a step against its closed form in simple shear, and none in a uniform stretch;
- a block pressed between rough plates against 16 times as many load factors: off with a warning, right without one;
- ``load_step_check``: the change with every step halved, taken back where the path is good, kept where halving says nothing;
- ``accept``, the refusal, a stopped path and the engine's own warning.
"""
import warnings
from types import SimpleNamespace

import numpy as np
import pytest

from galerkin import finite_strain_plasticity3d as engine
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from simcase import Document, DocumentError, run
from simcase.mechanics_nonlinear3d import halved_steps

CODE = "W-LOAD-STEPS"


def block(steps, press=0.5, height=0.7, top="fixed", hardening=0.05, **entry):
    supports = {"z0": "fixed"} if top == "fixed" else {"z0": "roller", "left": "roller", "bottom": "roller"}
    moved = {"z1": {"x": "0 mm", "y": "0 mm", "z": f"{-press*height} mm"}} if top == "fixed" else {"z1": {"z": f"{-press*height} mm"}}
    return {
        "openphysics": "0.3", "name": "pressed",
        "geometry": {"version": 1, "components": {"block": {
            "dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": height},
            "background": {"material": None}, "features": [
                {"name": "stack", "type": "layers", "z0": 0, "layers": [{"name": "bar", "thickness": height, "material": "steel"}]}]}}},
        "materials": {"steel": {"youngs_modulus": "100 GPa", "poisson_ratio": 0.3, "yield_stress": "1 GPa",
                                "isotropic_hardening_modulus": f"{100*hardening} GPa"}},
        "physics": {"solid": {"type": "mechanics.finite_strain_plasticity3d", "supports": supports, "prescribed_displacement": moved,
                              "load_factors": {"values": [(k + 1)/steps for k in range(steps)]}, **entry}},
        "mesh": {"element_size": "0.5 mm"}}


def solve(data):
    result = run(Document.from_dict(data), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == CODE], result.summary().get("load_step_error")


def off(a, b):
    """The larger of the changes of the displacements and of the reactions at the end, over their largest on the path b."""
    a, b = a.arrays(), b.arrays()
    return max(np.abs(a["displacement"][-1] - b["displacement"][-1]).max()/np.abs(b["displacement"]).max(),
               np.linalg.norm(a["reaction_force"][-1] - b["reaction_force"][-1])
               / max(np.linalg.norm(r) for r in b["reaction_force"]))


@pytest.fixture(scope="module")
def coarse():
    return solve(block(4))


@pytest.fixture(scope="module")
def checked():
    return solve(block(4, load_step_check=True))


@pytest.fixture(scope="module")
def exact():
    return solve(block(64))


def uniform(gradients, order=1):
    """The engine's path of a cube all of whose surface follows the displacement gradient, in equal steps."""
    linear = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    mesh = QuadraticMesh3D(linear) if order == 2 else linear
    nodes = np.arange(len(mesh.nodes)) if order == 1 else np.flatnonzero(np.any((mesh.nodes == 0) | (mesh.nodes == 1), axis=1))
    held = {(int(n), c): float(v) for n in nodes for c, v in enumerate(np.asarray(gradients) @ mesh.nodes[n])}
    return dict(mesh=mesh, youngs_modulus=1.0, poisson_ratio=0.3, yield_stress=0.01, prescribed_displacement=held)


@pytest.mark.parametrize("order", [1, 2])
def test_the_rotation_of_a_step_in_simple_shear_is_half_the_shear_of_the_step(order):
    """F = I + g e1 e2 has dF F^-1 = dg e1 e2, whose skew part turns by dg/2."""
    shear = np.zeros((3, 3))
    shear[0, 1] = 0.3
    given = uniform(shear, order)
    with pytest.warns(engine.LoadStepWarning, match="turn by 5.2 degrees"):
        found = engine.solve_finite_strain_j2_plasticity_3d(given.pop("mesh"), load_factors=[0.4, 1.0], **given)
    np.testing.assert_allclose(found.step_rotation_history, [0.06, 0.09], rtol=1e-9)


def test_elastic_and_uniform_steps_do_not_count():
    stretch = np.diag([0.5, -0.2, -0.2])
    given = uniform(stretch)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        found = engine.solve_finite_strain_j2_plasticity_3d(given.pop("mesh"), load_factors=[0.5, 1.0], **given)
    assert max(found.step_rotation_history) < 1e-12 and found.equivalent_plastic_strain.max() > 0.2
    turned = np.zeros((3, 3))
    turned[0, 1] = 0.3
    given = {**uniform(turned), "yield_stress": 10.0}
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        found = engine.solve_finite_strain_j2_plasticity_3d(given.pop("mesh"), load_factors=[1.0], **given)
    assert found.step_rotation_history == (0.0,)


def test_a_path_with_too_few_steps_is_told_and_one_with_enough_is_not(coarse, exact):
    result, [found], figures = coarse
    assert off(result, exact[0]) > 0.05
    assert found.path == "physics.solid.load_factors" and "load_step_check" in found.message and not found.acknowledged
    assert not figures["checked"] and figures["largest_step_rotation"] > figures["limit"] == engine.STEP_ROTATION
    assert exact[1] == [] and exact[2] is None


def test_a_path_with_halved_increments_is_told_from_two_degrees_on(coarse):
    """The rotation of one step between the two limits: said only where a converged load factor was not asked for."""
    from dataclasses import replace
    from simcase import mechanics_nonlinear3d
    solid = replace(coarse[0].solid, step_rotation_history=(0.0, 0.0, 0.0, float(np.radians(3))))
    factors = [float(v) for v in solid.load_factor]
    for given, told in ((factors, 0), (factors[1:], 1), ([*factors, 2.0], 0)):
        doc = SimpleNamespace(data=coarse[0].doc.data, diagnostics=[])
        mechanics_nonlinear3d._note_finite_steps(doc, solid, None, "physics.solid", given)
        assert len(doc.diagnostics) == told and all("above 2 degrees on a path whose increments were halved" in d.message for d in doc.diagnostics)
    assert engine.rotation_limit(factors[:2], factors) == engine.STEP_ROTATION > engine.HALVED_STEP_ROTATION


def test_a_stopped_path_is_not_told_to_set_what_it_has(coarse):
    from simcase import mechanics_nonlinear3d
    solid, words = coarse[0].solid, []
    for asked in (False, True):
        doc = SimpleNamespace(data=coarse[0].doc.data, diagnostics=[])
        mechanics_nonlinear3d._note_finite_steps(doc, solid, None, "physics.solid", solid.load_factor, asked=asked)
        words.append(doc.diagnostics[0].message)
    assert "Set load_step_check: true" in words[0] and "does not judge a path that stopped" in words[1] and "Set" not in words[1]


def test_a_uniform_state_is_not_told():
    _, found, figures = solve(block(2, top="rollers"))
    assert found == [] and figures is None


def test_the_check_estimates_the_error_and_leaves_the_result_alone(coarse, checked, exact):
    result, [found], figures = checked
    true = off(result, exact[0])
    estimate = max(figures["displacement"], figures["reaction"])
    assert figures["checked"] and 0.5*true < estimate < 1.5*true
    assert "too few load factors" in found.message and "times as many" in found.message
    ours, plain = result.arrays(), coarse[0].arrays()
    assert ours.keys() == plain.keys()
    for name in ours:
        np.testing.assert_array_equal(ours[name], plain[name])
    assert result.table() == coarse[0].table()


def test_the_check_takes_the_warning_back_where_the_path_is_good(exact):
    """Points turn by more than 5 degrees in a step and the end is still right."""
    data = block(5, press=0.3, height=1.0)
    _, told, _ = solve(data)
    data["physics"]["solid"]["load_step_check"] = True
    result, found, figures = solve(data)
    assert len(told) == 1 and found == [] and figures["checked"]
    assert max(figures["displacement"], figures["reaction"]) <= 0.05


def test_halved_steps_are_the_converged_ones_with_their_middles():
    assert halved_steps([0.5, 1.0, 0.0]) == [0.25, 0.5, 0.75, 1.0, 0.5, 0.0]


def test_accept_and_the_refusal(coarse):
    _, [found], figures = solve(block(4, accept={CODE: "a first look"}))
    assert found.acknowledged and figures["acknowledged"] == "a first look"
    with pytest.raises(DocumentError) as refused:
        Document.from_dict(block(101, load_step_check=True)).validate()
    assert refused.value.path == "physics.solid.load_step_check"


def test_a_check_that_cannot_be_solved_says_so(monkeypatch):
    given, real = [], engine.solve_finite_strain_j2_plasticity_3d

    def second_fails(mesh, **options):
        given.append(options["load_factors"])
        if len(given) == 2:
            raise engine.FiniteStrainPlasticityConvergenceError("no", load_factor=0.0, displacement=None, residual_history=())
        return real(mesh, **options)

    monkeypatch.setattr(engine, "solve_finite_strain_j2_plasticity_3d", second_fails)
    result, [found], figures = solve(block(2, press=0.1, load_step_check=True))
    assert result.complete and "could not be checked" in found.message and not figures["checked"]
    assert given[1] == halved_steps(given[0])


def test_a_turn_that_halving_leaves_in_one_step_keeps_the_warning(coarse):
    """The steps of a load under which the yielding comes at once: twice as many give the same end and the same turn."""
    from simcase import mechanics_nonlinear3d
    solid, doc = coarse[0].solid, SimpleNamespace(data=coarse[0].doc.data, diagnostics=[])
    found = mechanics_nonlinear3d._note_finite_steps(doc, solid, solid, "physics.solid", solid.load_factor)
    assert found["checked"] and found["displacement"] == found["reaction"] == 0
    assert [("could not judge" in d.message, d.code) for d in doc.diagnostics] == [(True, CODE)]
