"""A heat check that fails after the solve leaves one ``W-CHECK-FAILED`` with its reason and costs nothing of the answer:
``diagnostics.guarded_check`` on ``heat_resolution3d.flag``, ``source_resolution.flag``, ``convection_corner.flag`` and
``thermal_transient3d.flag_last_step``. A refusal is still a refusal."""
import copy
import sys

import numpy as np
import pytest

import galerkin._thermal3d_p2
import simcase
from simcase import convection_corner, heat_resolution3d, source_resolution, thermal3d
from simcase.diagnostics import DocumentError

from test_heat_resolution3d import CHIP

# the chip held below and convected on its side: the corner check reads the edge where the two meet
CORNER = copy.deepcopy(CHIP)
CORNER["physics"]["heat"]["convection"] = {"x1": {"heat_transfer_coefficient": "500 W/(m^2 K)",
                                                  "ambient_temperature": "300 K"}}
from test_transient3d_heat_check import _transient


def _run(data):
    return simcase.run(simcase.Document.from_dict(copy.deepcopy(data)), verbose=False)


def _raises(error):
    def planted(*args, **kwargs):
        raise error("planted")
    return planted


@pytest.fixture(scope="module")
def answers():
    return {name: _run(data) for name, data in (("chip", CHIP), ("corner", CORNER), ("transient", _transient(CHIP)))}


def _failed(result, what):
    found = [d for d in result.doc.diagnostics if d.code == "W-CHECK-FAILED"]
    assert len(found) == 1 and found[0].path == "physics.heat"
    assert found[0].message.startswith(f"{what} was not checked: the check failed after the solve (")
    assert "planted" in found[0].message and "The result stands" in found[0].message
    return found[0]


def _same(result, answer, names=("temperature",)):
    for name in names:
        assert np.array_equal(np.asarray(getattr(result, name)), np.asarray(getattr(answer, name))), name


@pytest.mark.parametrize("error", [IndexError, TypeError, MemoryError])
def test_the_region_part_failing_costs_nothing_of_a_steady_answer(answers, monkeypatch, error):
    monkeypatch.setattr(heat_resolution3d, "regions_beyond", _raises(error))
    result = _run(CHIP)
    assert error.__name__ in _failed(result, "The element size").message
    _same(result, answers["chip"])


def test_a_second_solve_that_raises_a_type_error_costs_nothing(answers, monkeypatch):
    # the check's second solve is the only ten-node one
    monkeypatch.setattr(galerkin._thermal3d_p2, "solve_steady_heat", _raises(TypeError))
    result = _run(CHIP)
    assert "TypeError" in _failed(result, "The element size").message
    _same(result, answers["chip"])


def test_the_held_faces_failing_costs_nothing(answers, monkeypatch):
    original = thermal3d.prescribed_faces

    def in_the_check(*args, **kwargs):                       # the faces the check reads, computed inside the guard
        if sys._getframe(1).f_code.co_name == "<lambda>":
            raise MemoryError("planted")
        return original(*args, **kwargs)
    monkeypatch.setattr(thermal3d, "prescribed_faces", in_the_check)
    result = _run(CHIP)
    _failed(result, "The element size")
    _same(result, answers["chip"])


def test_the_source_check_failing_costs_nothing(answers, monkeypatch):
    monkeypatch.setattr(source_resolution, "bends", _raises(MemoryError))
    result = _run(CHIP)
    _failed(result, "The heat generated in one element")
    _same(result, answers["chip"])


def test_the_corner_check_failing_costs_nothing(answers, monkeypatch):
    monkeypatch.setattr(convection_corner, "corners", _raises(IndexError))
    result = _run(CORNER)
    _failed(result, "The convection at the corners")
    _same(result, answers["corner"])


def test_the_last_step_check_failing_costs_nothing_of_a_transient(answers, monkeypatch):
    monkeypatch.setattr(heat_resolution3d, "regions_beyond", _raises(IndexError))
    result = _run(_transient(CHIP))
    _failed(result, "The element size")
    _same(result, answers["transient"], ("temperature", "stored_heat", "heat_storage_rate"))


def test_a_refusal_is_still_a_refusal(monkeypatch):
    def refused(*args, **kwargs):
        raise DocumentError("physics.heat: planted refusal", path="physics.heat")
    monkeypatch.setattr(heat_resolution3d, "regions_beyond", refused)
    with pytest.raises(DocumentError, match="planted refusal"):
        _run(CHIP)


def test_the_held_faces_failing_costs_nothing_of_a_thermoelastic_answer(monkeypatch):
    from test_thermoelastic3d_heat_checks import _thermoelastic
    answer = _run(_thermoelastic(CHIP))
    original = thermal3d.prescribed_faces

    def in_the_check(*args, **kwargs):                       # mechanics3d's check reads them inside the guard
        if sys._getframe(1).f_code.co_name == "<lambda>":
            raise MemoryError("planted")
        return original(*args, **kwargs)
    monkeypatch.setattr(thermal3d, "prescribed_faces", in_the_check)
    result = _run(_thermoelastic(CHIP))
    _failed(result, "The element size")
    _same(result, answer, ("temperature", "displacement", "stress", "von_mises_stress"))


@pytest.mark.parametrize("planted", ["halved", "_given"])
def test_the_2d_check_failing_costs_nothing(monkeypatch, planted):
    from simcase import heat_resolution
    from test_heat_resolution import layered
    answer = _run(layered())
    monkeypatch.setattr(heat_resolution, planted, _raises(IndexError))
    result = _run(layered())
    found = [d for d in result.doc.diagnostics if d.code == "W-CHECK-FAILED"]
    assert len(found) == 1 and "The element size was not checked: the check failed after the solve (IndexError" in found[0].message
    assert np.array_equal(np.asarray(result.solution.temperature), np.asarray(answer.solution.temperature))
