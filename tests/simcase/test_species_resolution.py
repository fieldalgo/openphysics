# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONCENTRATION-LAYER`` and ``W-CONCENTRATION-RANGE`` of ``species.transport2d``.

The criteria were registered before the code (docs/packages/simcase/species_transport2d.md) and measured on random documents against
separate 1D finite volumes; here are closed forms: a first-order layer cosh(m (L - x))/cosh(m L), the outflow layer of a held value, and
fields that are exact on any mesh.
"""
import copy
import re
from types import SimpleNamespace

import numpy as np
import pytest

from simcase import Document, run
from simcase import species_resolution as resolution

LENGTH = 0.01
D = 1e-8


def strip(size, *, height=None, study=None, **entry):
    """A 10 mm strip, c given at the left; ``entry`` fills the physics block."""
    p = {"type": "species.transport2d", "species": {"A": {"diffusion_coefficient": f"{D} m^2/s"}},
         "prescribed_concentration": {"left": {"A": "2 mol/m^3"}}, **entry}
    return {"openphysics": "0.3", "name": "strip", "materials": {"m": {"source": "none"}}, "physics": {"s": p},
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "2d", "length_unit": "mm", "depth": None, "background": {"material": "m"}, "features": [],
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": height or max(0.2, min(2.0, 2e3 * size))}}}},
            "mesh": {"element_size": f"{size} m"}, "study": study or {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def solve(tree):
    result = run(Document.from_dict(copy.deepcopy(tree)), verbose=False)
    return result, {d.code: d for d in result.doc.diagnostics if d.code in (resolution.LAYER, resolution.RANGE)}


def first_order(size, m):
    """A -> 0 with sqrt(k/D) = m, and the relative error of the total consumption."""
    tree = strip(size, reactions=[{"stoichiometry": {"A": -1}, "forward_rate_constant": f"{D * m * m!r} 1/s"}])
    result, found = solve(tree)
    height = float(np.ptp(np.asarray(result.mesh.nodes)[:, 1]))
    exact = 2.0 * D * m * np.tanh(m * LENGTH) * height
    return found, -result.balance()["A"]["production"] / exact - 1.0


def test_a_layer_thinner_than_the_elements_is_reported_with_a_size_that_holds_it():
    found, error = first_order(1e-3, 2000.0)                                   # a layer of 0.5 mm in elements of 1 mm
    assert error > 0.05 and set(found) == {resolution.LAYER}
    said = found[resolution.LAYER]
    assert said.path == "physics.s.species.A" and said.severity == "warning"
    size = float(re.search(r"elements of about ([0-9.e+-]+) m there", said.message)[1])
    found, error = first_order(size, 2000.0)
    assert not found and abs(error) < 0.01


@pytest.mark.parametrize("m", [0.0, 100.0, 300.0])
def test_a_layer_the_elements_hold_is_not(m):
    if m == 0.0:
        _result, found = solve(strip(1e-3, prescribed_concentration={"left": {"A": "2 mol/m^3"}, "right": {"A": "1 mol/m^3"}}))
        assert not found                                                       # linear: exact on any mesh
        return
    found, error = first_order(1e-3, m)
    assert not found and abs(error) < 0.01


def test_a_reactor_whose_flow_carries_the_reaction_is_not():
    """Plug flow: the consumption is balanced by the flow, not by diffusion, however large h sqrt(k/D) is."""
    tree = strip(5e-4, advection_velocity=["1e-2 m/s", "0 m/s"], stabilization="supg",
                 reactions=[{"stoichiometry": {"A": -1}, "forward_rate_constant": "0.5 1/s"}])
    result, found = solve(tree)
    x = np.asarray(result.mesh.nodes)[:, 0]
    assert 5e-4 * (0.5 / D) ** 0.5 > 3 and not found
    assert np.abs(result.concentration["A"] - 2 * np.exp(-0.5 * x / 1e-2)).max() < 0.02


def test_an_overshoot_beside_an_outflow_layer_is_out_of_range():
    tree = strip(1e-3, advection_velocity=["1e-4 m/s", "0 m/s"], stabilization="supg",
                 prescribed_concentration={"left": {"A": "2 mol/m^3"}, "right": {"A": "1 mol/m^3"}})
    result, found = solve(tree)
    top = float(result.concentration["A"].max())
    assert top > 2.02 and set(found) == {resolution.LAYER, resolution.RANGE}
    said = found[resolution.RANGE]
    assert said.path == "physics.s.species.A" and f"reaches {top:.6g} mol/m^3" in said.message and "above the highest" in said.message
    # a source of the same species could explain it: then nothing is said of the range
    fed = copy.deepcopy(tree)
    fed["physics"]["s"]["inward_species_flux"] = {"top": {"A": "1e-12 mol/(m^2 s)"}}
    assert resolution.RANGE not in solve(fed)[1]


def test_a_short_step_below_the_initial_concentration_is_out_of_range():
    study = {"type": "transient", "time": {"unit": "s", "values": [0, 2, 4]}}
    tree = strip(1e-3, study=study, initial_concentration={"A": "1 mol/m^3"}, time_stepping="fixed")
    result, found = solve(tree)
    low = min(float(s.concentration["A"].min()) for s in result.solved.states)
    assert low < 0.98 and set(found) == {resolution.RANGE}
    assert "below the lowest" in found[resolution.RANGE].message and "at t = " in found[resolution.RANGE].message


@pytest.mark.parametrize("low, told", [(-0.0001, True), (-0.0009, True), (-0.0011, False), (0.0, True), (0.1455, False)])
def test_just_below_zero_the_range_is_told_where_the_negative_warning_is_silent(low, told):
    """Held at 0.1462 and 1: a value of -0.0001 leaves the range by 17 % of its width, and is within the 0.1 % of the largest one that
    ``NegativeConcentrationWarning`` lets pass. Beyond it that warning speaks, alone."""
    import warnings

    from galerkin import _species_core as core
    from galerkin.species_transport import NEGATIVE_CONCENTRATION_TOLERANCE
    c = np.array([0.1462, 1.0, low])
    result = SimpleNamespace(transient=False, solved=SimpleNamespace(concentration={"A": c}), solver_arguments={
        "species": [SimpleNamespace(name="A")], "reactions": [], "surface_reactions": None, "inward_species_flux": None, "mass_transfer": None,
        "prescribed_concentration": {"left": {"A": 0.1462}, "right": {"A": 1.0}}})
    notes = resolution.range_notes(result, "physics.s")
    assert [n.code for n in notes] == [resolution.RANGE] * told and all("below the lowest" in n.message for n in notes)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        core._warn_negative(SimpleNamespace(S=1, N=3, names=("A",), reactions=[]), [c], NEGATIVE_CONCENTRATION_TOLERANCE, 2)
    assert bool(caught) == (low == -0.0011)


def test_rounding_of_a_uniform_concentration_is_not():
    """The first sample's fault: 1 + 2e-16 over a span of 2e-16 was reported."""
    given = {"A": "1.1 mol/m^3"}
    _result, found = solve(strip(1e-3, advection_velocity=["1e-5 m/s", "0 m/s"], stabilization="supg", prescribed_concentration={"left": given}))
    assert not found
    state = SimpleNamespace(concentration={"A": np.array([1.1, 1.1 * (1 + 4e-16)])})
    result = SimpleNamespace(transient=False, solved=state, solver_arguments={
        "species": [SimpleNamespace(name="A")], "prescribed_concentration": {"left": {"A": 1.1}}, "mass_transfer": None,
        "inward_species_flux": None, "reactions": [], "surface_reactions": None})
    assert resolution.range_notes(result, "p") == []


def test_the_bend_of_an_element_by_hand():
    """One right triangle, c = 1 at the origin and 0 at the two others: size 1/sqrt(2) along the gradient."""
    mesh = SimpleNamespace(nodes=np.array([[0.0, 0], [1, 0], [0, 1]]), triangles=np.array([[0, 1, 2]]))
    c = np.array([1.0, 0, 0])
    bend, size = resolution.bends(mesh, c, np.array([2.0]), np.array([[-3.0, 0, 0]]))
    assert size[0] == pytest.approx(0.5 ** 0.5) and bend[0] == pytest.approx(3.0 * 0.5 / 16)
    # u.grad(c) = -10 adds to the balance, and the flow (10 m/s) bounds the bend by h/(2 u)
    bend, _size = resolution.bends(mesh, c, np.array([1e-3]), np.array([[-3.0, 0, 0]]), np.array([[10.0, 0.0]]))
    assert bend[0] == pytest.approx(10.0 * 0.5 ** 0.5 / 20)


def test_the_warnings_leave_the_solution_alone(monkeypatch):
    tree = strip(1e-3, reactions=[{"stoichiometry": {"A": -1}, "forward_rate_constant": "0.04 1/s"}])
    told, found = solve(tree)
    monkeypatch.setattr(resolution, "layer_note", lambda *a: None)
    monkeypatch.setattr(resolution, "range_notes", lambda *a: [])
    quiet, none = solve(tree)
    assert found and not none and told.concentration["A"].tobytes() == quiet.concentration["A"].tobytes()
