# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.species_transport2d_mesh`` and ``simcase.solve_species_transport2d``: the species transport kind's own
mesh and solve, exported so a caller (Studio's 2D page) can mesh once and solve on that mesh.

The solve on the kind's own mesh equals ``simcase.run`` bitwise (SHA-256 of every result array), with and without a
``flow`` block (whose corner split stays inside the solve) and for a transient study; the summary, diagnostics
included, is the same but for the wall times; another kind is refused at its type."""
from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import Document, DocumentError, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def robertson():
    """Three species and three reactions in a 10 mm x 2 mm strip meshed at 5 mm, transient to 40 s."""
    entry = {"type": "species.transport2d",
             "species": {n: {"diffusion_coefficient": "1e-9 m^2/s", "elements": {"X": 1}} for n in "ABC"},
             "reactions": [
                 {"stoichiometry": {"A": -1, "B": 1}, "forward_rate_constant": "0.04 1/s"},
                 {"stoichiometry": {"B": -1, "C": 1}, "forward_rate_constant": "3e7 m^3/(mol s)",
                  "forward_orders": {"B": 2}},
                 {"stoichiometry": {"B": -1, "A": 1}, "forward_rate_constant": "1e4 m^3/(mol s)",
                  "forward_orders": {"B": 1, "C": 1}}],
             "initial_concentration": {"A": "1 mol/m^3", "B": "0 mol/m^3", "C": "0 mol/m^3"},
             "concentration_tolerance": "1e-12 mol/m^3"}
    return {"openphysics": "0.3", "name": "strip",
            "geometry": {"version": 1, "components": {"strip": {
                "dimension": "2d", "length_unit": "mm", "depth": None,
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 2}, "background": {"material": "medium"}}}},
            "materials": {"medium": {"source": "test medium"}},
            "physics": {"s": entry}, "mesh": {"element_size": "5 mm"},
            "study": {"type": "transient", "time": {"unit": "s", "values": [0, 0.4, 4, 40]}},
            "results": {"save_fields": False, "plots": False}}


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def plain(summary):
    return json.dumps(summary, sort_keys=True, default=str)


def diagnostics(doc):
    return [(d.code, d.path, d.message) for d in doc.diagnostics]


@pytest.mark.parametrize("data", [example("species_tubular_reactor"), example("species_channel_stokes_reactor"),
                                  robertson()],
                         ids=["tubular_reactor", "channel_stokes_reactor_with_flow", "robertson_transient"])
def test_the_solve_on_the_kinds_mesh_is_run(data):
    a = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    meshed = simcase.species_transport2d_mesh(Document.from_dict(copy.deepcopy(data)))
    b = simcase.solve_species_transport2d(copy.deepcopy(data), meshed)
    a_arrays, b_arrays = a.arrays(), b.arrays()
    assert a_arrays and a_arrays.keys() == b_arrays.keys()
    assert {k: sha(v) for k, v in a_arrays.items()} == {k: sha(v) for k, v in b_arrays.items()}
    assert diagnostics(a.doc) == diagnostics(b.doc)
    summary_a, summary_b = a.summary(), b.summary()
    # the wall times differ (and the meshed solve takes no mesh seconds); everything else is the same
    summary_a.pop("timing"), summary_b.pop("timing")
    assert plain(summary_a) == plain(summary_b)


def test_the_flow_block_is_split_inside_the_solve():
    # the mesh is the region mesh; the flow's corner split of it (none on this example's mesh) is the solve's
    data = example("species_channel_stokes_reactor")
    meshed = simcase.species_transport2d_mesh(data)
    result = simcase.solve_species_transport2d(data, meshed)
    assert result.flow is not None and result.mesh is result.flow.mesh
    assert len(result.mesh.triangles) == len(meshed[0].triangles) + 2 * result.flow.split_corner_triangles


def test_another_kind_is_refused_at_its_type():
    doc = example("flow_channel_post")
    with pytest.raises(DocumentError) as caught:
        simcase.species_transport2d_mesh(doc)
    assert (caught.value.path, caught.value.code) == ("physics.flow.type", "E-CONTRACT")
    with pytest.raises(DocumentError) as caught:
        simcase.solve_species_transport2d(doc, simcase.flow2d_mesh(doc))
    assert (caught.value.path, caught.value.code) == ("physics.flow.type", "E-CONTRACT")


def test_progress_reads_only_at_document_level():
    """``solve_species_transport2d(..., progress=...)``: the same arrays and summary as without it; the time reported
    after each accepted step increases to the end time, one call per accepted step; a steady study never calls it."""
    data = example("species_tubular_reactor")           # the tube in time from empty, coarse: about 40 steps
    data["physics"]["reactor"].update(initial_concentration={n: "0 mol/m^3" for n in "ABC"}, relative_tolerance=1e-3,
                                      concentration_tolerance="1e-6 mol/m^3")
    data["mesh"]["element_size"] = "2.5 mm"
    data["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 10, 20]}}
    calls = []
    without = simcase.solve_species_transport2d(copy.deepcopy(data), simcase.species_transport2d_mesh(copy.deepcopy(data)))
    seen = simcase.solve_species_transport2d(copy.deepcopy(data), simcase.species_transport2d_mesh(copy.deepcopy(data)),
                                             progress=lambda t, a, r: calls.append((t, a, r)))
    assert {k: sha(v) for k, v in without.arrays().items()} == {k: sha(v) for k, v in seen.arrays().items()}
    summary_a, summary_b = without.summary(), seen.summary()
    summary_a.pop("timing"), summary_b.pop("timing")
    assert plain(summary_a) == plain(summary_b)
    times = [t for t, _a, _r in calls]
    assert all(b > a for a, b in zip(times, times[1:])) and times[-1] == pytest.approx(20.0, rel=1e-14)
    assert [a for _t, a, _r in calls] == list(range(1, seen.solved.accepted_steps + 1))
    assert calls[-1][2] <= seen.solved.rejected_steps
    steady = example("species_tubular_reactor")
    simcase.solve_species_transport2d(steady, simcase.species_transport2d_mesh(steady),
                                      progress=lambda *a: pytest.fail("a steady study reported progress"))



def test_least_steps_is_the_engines_floor(monkeypatch):
    """``species_transport2d_least_steps``: adaptive, 1 / galerkin's ``MAX_STEP_SHARE`` per output interval, and the
    solve takes at least that many; fixed, one per interval, exactly what the solve takes; steady, 0. The count
    follows the engine's constant (halved share, twice the steps)."""
    from galerkin import species_transport as st
    d = robertson()
    doc = Document.from_dict(d)
    doc.validate()
    least = simcase.species_transport2d_least_steps(doc)
    assert least == 3 * round(1 / st.MAX_STEP_SHARE) == 24
    steps = []
    simcase.solve_species_transport2d(doc, simcase.species_transport2d_mesh(doc),
                                      progress=lambda t, accepted, rejected: steps.append(accepted))
    assert steps[-1] >= least
    d["physics"]["s"]["time_stepping"] = "fixed"
    fixed = Document.from_dict(d)
    fixed.validate()
    assert simcase.species_transport2d_least_steps(fixed) == 3
    steps.clear()
    simcase.solve_species_transport2d(fixed, simcase.species_transport2d_mesh(fixed),
                                      progress=lambda t, accepted, rejected: steps.append(accepted))
    assert steps[-1] == 3
    steady = Document.from_dict(example("species_tubular_reactor"))
    steady.validate()
    assert simcase.species_transport2d_least_steps(steady) == 0
    monkeypatch.setattr(st, "MAX_STEP_SHARE", 1.0 / 16.0)
    assert simcase.species_transport2d_least_steps(doc) == 48
