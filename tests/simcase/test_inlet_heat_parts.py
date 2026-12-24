# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-INLET-CONDUCTION`` of an inlet that also holds a solid: the heat through the solid and through the fluid are judged
apart. Slow water, 2 mm high and 10 mm long, heated with 2 W/m by its top wall, over 1 mm of a solid."""
import json
from types import SimpleNamespace

import numpy as np
import pytest
from test_buoyant_inlet_edges import channel

from simcase import Document, run


def slow(kind, speed, conductivity="0.02 W/(m K)"):
    tree = channel(kind)
    entry = tree["physics"]["cooling"]
    entry["flow"]["prescribed_velocity"]["entry"] = [speed, "0 m/s"]
    entry.update(prescribed_temperature={"left": "300 K"}, inward_heat_flux={"top": "200 W/m^2"})
    tree["materials"]["copper"]["thermal_conductivity"] = conductivity
    result = run(Document.from_dict(tree), verbose=False)
    return result, [d.message for d in result.doc.diagnostics if d.code == "W-INLET-CONDUCTION"]


@pytest.mark.parametrize("kind", ["thermal.conjugate2d", "thermal.buoyant2d"])
@pytest.mark.parametrize("speed, share", [("0.05 mm/s", 0.288), ("0.1 mm/s", 0.152), ("0.3 mm/s", 0.0555)])
def test_heat_upstream_through_the_water_is_told_beside_an_insulator(kind, speed, share):
    """The solid takes less than its 1 %. The shares are those of the same water with no solid, within 0.01."""
    result, (text,) = slow(kind, speed)
    (parts,) = result.inlet_conduction(result.boundary_flows()).values()
    assert set(parts) == {"fluid"} and parts["fluid"][1] == pytest.approx(share, abs=0.01)
    assert text.startswith("the prescribed_temperature of the inlet 'left' takes") and "through the entering fluid" in text


def test_faster_water_is_quiet():
    assert slow("thermal.conjugate2d", "2 mm/s")[1] == []


def test_the_solid_and_the_water_are_told_apart():
    result, (text,) = slow("thermal.conjugate2d", "0.1 mm/s", "5 W/(m K)")
    (tag, parts), = result.inlet_conduction(result.boundary_flows()).items()
    assert parts["solid"][0] + parts["fluid"][0] == pytest.approx(result.heat_by_tag()[tag], rel=1e-9)
    assert parts["solid"][0] < parts["fluid"][0] < -0.2
    assert "out of the solid" in text and "It also takes" in text


def test_a_first_attempt_that_diverged_does_not_stop_the_saving(tmp_path):
    """Newton can run to NaN at full gravity and converge when gravity is ramped; the residual of that attempt is null."""
    result = run(Document.from_dict(channel("thermal.buoyant2d")), verbose=False)
    engine = result.engine
    ramped = ((1.0, 10, float("nan"), False), *engine.continuation)
    result.engine = SimpleNamespace(**{k: getattr(engine, k) for k in dir(engine) if not k.startswith("__")} | {"continuation": ramped})
    result.save(tmp_path / "out")
    saved = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))["continuation"]
    assert saved[0]["residual"] is None and saved[0]["converged"] is False and np.isfinite(saved[-1]["residual"])
