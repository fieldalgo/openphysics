# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.conjugate2d``: the Reynolds number of a straight fluid duct and ``W-LAMINAR-LIMIT``, the transient kind's
(test_transient_conjugate_heat2d_laminar.py), shared with it. The kind solves laminar flow only; above 2300, the pipe's
number, the result is returned with the warning, once, in the log and the summary."""
import copy

import pytest

import simcase
from simcase import Document, examples
from simcase.flow2d import LAMINAR_LIMIT

from test_transient_conjugate_heat2d_laminar import water_channel


def steady(tree):
    """A transient conjugate document made steady: the study single, no initial temperature."""
    tree = copy.deepcopy(tree)
    entry = tree["physics"]["cooling"]
    entry["type"] = "thermal.conjugate2d"
    entry.pop("initial_temperature")
    tree["study"] = {"type": "single"}
    return tree


def solved(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


def flagged(result):
    return [d for d in result.doc.diagnostics if d.code == "W-LAMINAR-LIMIT"]


@pytest.mark.parametrize("reynolds, warns", [(2250, False), (2350, True)])
def test_a_water_channel_just_below_and_just_above_2300(reynolds, warns):
    """Water alone, 30 x 9 mm (D_h = 2 H = 18 mm): Re = rho v D_h / mu of the solved mean speed, the summary gives the
    duct either way and the warning only above the limit."""
    result = solved(steady(water_channel(f"{reynolds / 18000!r} m/s")))
    duct = result.summary()["duct_flow"]
    assert duct["shape"] == "plane channel" and duct["hydraulic_diameter"]["value"] == pytest.approx(0.018, rel=1e-12)
    assert duct["reynolds_number"]["value"] == pytest.approx(reynolds, rel=1e-3)
    assert duct["laminar_limit"]["value"] == LAMINAR_LIMIT and bool(flagged(result)) == warns


def test_the_warning_is_in_the_log_and_the_summary_once_also_on_a_rerun():
    result = solved(steady(water_channel(f"{2350 / 18000!r} m/s")))
    [note] = flagged(result)
    assert note.path == "physics.cooling" and "above 2300" in note.message
    summary = result.summary()
    assert summary["warnings"].count("W-LAMINAR-LIMIT") == 1
    assert [d["code"] for d in summary["diagnostics"]].count("W-LAMINAR-LIMIT") == 1
    assert "\n".join(result.log).count("W-LAMINAR-LIMIT") == 1
    again = simcase.run(result.doc, verbose=False)
    assert len(flagged(again)) == 1 and again.summary()["warnings"].count("W-LAMINAR-LIMIT") == 1
    assert "\n".join(again.log).count("W-LAMINAR-LIMIT") == 1


def test_a_chip_in_the_channel_makes_it_no_duct():
    """The shipped chip channel at 0.6 m/s (Stokes, which converges at any speed): 3 mm of water would be Re 3600 as a
    duct, but the chip makes the fluid another shape, so there is no duct and no warning (as in the transient kind)."""
    tree = copy.deepcopy(examples.EXAMPLES["conjugate_chip_channel"])
    flow = tree["physics"]["cooling"]["flow"]
    flow["model"] = "flow.stokes2d"
    flow["prescribed_velocity"]["left"] = ["0.6 m/s", "0 m/s"]
    result = solved(tree)
    assert result.duct_flow() is None and result.summary()["duct_flow"] is None and not flagged(result)
