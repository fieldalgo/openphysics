# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``species.transport2d``: what W-NEGATIVE-CONCENTRATION says about where a concentration falls below zero and why
(registered N1 to N5 with the reviewer's four changes, before the code was written). The text names the output
time, the node and the cell Peclet number there; above 1 it calls a front the mesh does not resolve the likely cause.
Nothing computed changes."""
import copy
import json
import re
from pathlib import Path

import pytest

import simcase
from simcase import Document

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def negative(tree, species):
    result = simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)
    found = [d.message for d in result.doc.diagnostics
             if d.code == "W-NEGATIVE-CONCENTRATION" and d.path.endswith(f".species.{species}")]
    assert found, [d.code for d in result.doc.diagnostics]
    part = next(p for p in found[0].split("; and ") if f"'{species}' to" in p)
    return found[0], part[part.index(f"'{species}' to"):]


def channel_in_time():
    """The shipped Stokes channel (A + B -> C, second order) at 1 mm in time, from empty, outputs 0, 1, 2 and 4 s."""
    d = json.loads((EXAMPLES / "species_channel_stokes_reactor.json").read_text(encoding="utf-8"))
    d["mesh"]["element_size"] = "1 mm"
    d["physics"]["reactor"].update(initial_concentration={n: "0 mol/m^3" for n in "ABC"}, relative_tolerance=1e-3,
                                   concentration_tolerance="1e-6 mol/m^3")
    d["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1, 2, 4]}}
    return d


def strip(study, reactions=(), initial=None, size="1 mm"):
    """Water at rest, 20 x 2 mm, A held at 1 mol/m^3 on the left; A -> B at 50 1/s if ``reactions``."""
    entry = {"type": "species.transport2d",
             "species": {"A": {"diffusion_coefficient": "1e-9 m^2/s"}, "B": {"diffusion_coefficient": "1e-9 m^2/s"}},
             "reactions": [{"stoichiometry": {"A": -1, "B": 1}, "forward_rate_constant": "50 1/s"}] if reactions else [],
             "prescribed_concentration": {"left": {"A": "1 mol/m^3", "B": "0 mol/m^3"}}}
    if initial is not None:
        entry["initial_concentration"] = initial
    return {"openphysics": "0.3", "name": "a strip of water at rest",
            "geometry": {"version": 1, "components": {"strip": {
                "dimension": "2d", "length_unit": "mm", "depth": "10 mm",
                "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 2}, "background": {"material": "water"}}}},
            "materials": {"water": {"source": "the medium names the region"}},
            "physics": {"reactor": entry}, "mesh": {"element_size": size}, "study": study,
            "results": {"save_fields": False, "plots": False}}


def test_n4_a_front_the_mesh_does_not_resolve():
    """N4: the channel names t = 1 s, a point on a wall within 0.2 mm of x = 1.25 mm (a regression value of this run),
    a cell Peclet number above 10, the front, that smaller steps do not remove it, and (change 4a: the rate is second
    order) the second root."""
    whole, part = negative(channel_in_time(), "A")
    assert whole.startswith("the solved concentration at the output times falls below zero: ")
    x, y = (float(v) for v in re.search(r"at \(([-0-9.e]+), ([-0-9.e]+)\) m", part).groups())
    assert ", t = 1 s," in part and min(abs(y), abs(y - 0.002)) < 1e-12 and abs(x - 0.00125) <= 2e-4
    assert float(re.search(r"cell Peclet number is ([0-9.e+]+)", part).group(1)) > 10
    assert "a front that the mesh does not resolve is the likely cause" in part
    assert "smaller time steps do not remove it" in part and "check the root" in part


def test_n4_a_steady_undershoot_at_a_low_peclet_number_keeps_the_old_advice():
    """N4: a reaction-dominated steady strip at rest (cell Peclet number 0): no front sentence; a first-order rate has
    no second root, so no root sentence (change 1)."""
    _whole, part = negative(strip({"type": "single"}, reactions=True), "A")
    assert "cell Peclet number is 0" in part and "refine the mesh where it changes fast" in part
    assert "front" not in part and "check the root" not in part and "t = " not in part


def test_change_2_prime_a_diffusion_layer_thinner_than_the_mesh():
    """Change 2' (replacing change 2, which named the step): pure diffusion from empty, A held at 1 mol/m^3 on the
    left, 1 mm mesh, outputs at 20 s: sqrt(D t) = 1.4e-4 m against cells of 1.4e-3 m. The layer is named, smaller steps
    do not remove it, and neither the front nor a step is."""
    tree = strip({"type": "transient", "time": {"unit": "s", "values": [0, 20]}},
                 initial={"A": "0 mol/m^3", "B": "0 mol/m^3"})
    tree["physics"]["reactor"].update(relative_tolerance=1e-3, concentration_tolerance="1e-6 mol/m^3")
    _whole, part = negative(tree, "A")
    assert "a change thinner than the mesh is the likely cause" in part and "the diffusion layer sqrt(D t) is" in part
    assert "smaller time steps do not remove it" in part and "front" not in part and "check the root" not in part


@pytest.mark.parametrize("cells, layer", [(1.5, True), (2.5, False)])
def test_change_2_prime_the_limit_of_two_cells(cells, layer):
    """Change 2', correction 1: the layer sentence below two cells (the longest edge at the node), not above. No
    document output between one and two cells dips past the tolerance on these meshes (the strip: -2.2e-5 at one cell
    of the edge, -1.4e-7 at 1.4), so the rule is tested on the engine's own function with set values."""
    import warnings
    import numpy as np
    from galerkin._species_core import NegativeConcentrationWarning, _warn_negative

    class Problem:
        S, N, names, reactions = 1, 3, ["A"], []

        def negative_point(self, c, time, i, node):
            return {"position": (0.0, 0.0), "peclet": 0.0, "diffusivity": 1e-9, "length": 1e-3}

    t = (cells * 1e-3) ** 2 / 1e-9
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        _warn_negative(Problem(), [np.zeros(3), np.array([1.0, -0.01, 0.0])], 1e-3, 2, times=np.array([0.0, t]))
    text = str(next(w.message for w in caught if issubclass(w.category, NegativeConcentrationWarning)))
    assert ("a change thinner than the mesh" in text) == layer
    assert ("refine the mesh where it changes fast" in text) == (not layer)


def test_one_finding_one_warning_where_the_overshoot_warning_comes():
    """Where W-CONCENTRATION-OVERSHOOT tells a species's rise above its given values, W-NEGATIVE-CONCENTRATION says only
    the negative part: the channel in time without its reaction or stabilization (A and B rise to about 1.31 and fall
    to about -0.25 mol/m^3)."""
    tree = channel_in_time()
    tree["physics"]["reactor"].update(reactions=[], stabilization="none")
    result = simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)
    for name in "AB":
        codes = [d.code for d in result.doc.diagnostics if d.path.endswith(f".species.{name}")]
        assert "W-CONCENTRATION-OVERSHOOT" in codes and "W-NEGATIVE-CONCENTRATION" in codes
    message = next(d.message for d in result.doc.diagnostics if d.code == "W-NEGATIVE-CONCENTRATION")
    assert "'A' to -" in message and "'B' to -" in message
    assert "rises to" not in message and "above the largest value given" not in message
