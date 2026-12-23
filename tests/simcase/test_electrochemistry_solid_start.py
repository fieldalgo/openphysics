# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The steady electrochemistry Newton starts each porous electrode's solid potential at its collector's prescribed
potential, or else at U plus the electrolyte's start potential (registered 2026-12-23, C1-C3, C5 and the approval
additions). The cell is two porous electrodes (0.4 mm) behind a 0.2 mm separator; a closed tertiary cell has no steady
state, so the steady checks use the secondary distribution of the same cell.

C1 and C2 compare the two starts in one process: ``galerkin.electrochemistry._SOLID_START = "zero"`` is the start
before this change. The full comparison (every steady call of the electrochemistry tests, 252 bit-identical, 4 to
3.5e-16) is in the results; these tests keep a representative set."""
from __future__ import annotations

import copy
import json
from pathlib import Path

import numpy as np
import pytest

import galerkin.electrochemistry as ec
from simcase import Document
from simcase import electrochemistry2d as kind
from simcase import em_axisymmetric as common

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "electrochemistry_porous_transient.json"
J = 6.0e4          # A/m^3 into a solid set by a current: about 4.75e-3 A/m over one electrode


def cell(u_left, u_right, v_left, v_right, steady=True):
    doc = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    p = next(iter(doc["physics"].values()))
    doc["geometry"]["components"]["cell"]["features"] = [
        {"type": "rect", "name": "left_electrode", "material": "electrolyte", "x": 0, "y": 0, "w": 0.4, "h": 0.2},
        {"type": "rect", "name": "separator", "material": "electrolyte", "x": 0.4, "y": 0, "w": 0.2, "h": 0.2},
        {"type": "rect", "name": "electrode", "material": "electrolyte", "x": 0.6, "y": 0, "w": 0.4, "h": 0.2}]
    p["porous_electrodes"]["left_electrode"] = copy.deepcopy(p["porous_electrodes"]["electrode"])
    p["porous_electrodes"]["left_electrode"]["reaction"]["equilibrium_potential"] = u_left
    p["porous_electrodes"]["electrode"]["reaction"]["equilibrium_potential"] = u_right
    p["prescribed_electrode_potential"] = {k: v for k, v in (("left", v_left), ("right", v_right)) if v is not None}
    if not p["prescribed_electrode_potential"]:
        del p["prescribed_electrode_potential"]
    p.pop("bulk")
    if steady:
        doc["study"] = {"type": "single"}
        for key in ("transport", "species", "eliminated_species", "porous_media", "initial_concentration"):
            p.pop(key, None)
        p["type"] = "electrochemistry.secondary2d"
        for pe in p["porous_electrodes"].values():
            pe.pop("porosity", None)
            pe.pop("effective_transport_factor", None)
            for key in ("stoichiometry", "cathodic_orders", "anodic_orders", "reference_concentration", "electrons"):
                pe["reaction"].pop(key, None)
        doc["materials"] = {"electrolyte": {"electrical_conductivity": "1 S/m"}}
    else:
        doc["study"]["time"]["values"] = [0, 0.25]
    return doc


def source(left, right):
    """current_source_density['electrode']: a solid set by a current (A/m^3 in each electrode)."""
    def g(points):
        x = np.asarray(points)[..., 0]
        return np.where(x < 0.4e-3, left * J, np.where(x > 0.6e-3, right * J, 0.0))
    return g


def engine(doc, sources=None, reference=None):
    """The kind's engine call for ``doc``, optionally with solid current sources and an electrolyte reference."""
    d = Document.from_dict(doc)
    d.validate()
    mesh, region_materials, _seconds = common.mesh(d)
    function, kwargs = kind.solver_arguments(d, mesh, region_materials)
    if sources is not None:
        kwargs["current_source_density"] = {"electrode": source(*sources)}
    if reference is not None:
        kwargs["prescribed_electric_potential"] = {reference: 0.0}
    return lambda: getattr(ec, function)(mesh, **kwargs)


def fields(r):
    out = {"electric_potential": np.asarray(r.electric_potential), "electrode_potential": np.asarray(r.electrode_potential)}
    out.update({f"I:{k}": np.asarray(float(v)) for k, v in r.inward_current_per_depth.items()})
    out.update({f"F:{k}": np.asarray(float(v)) for k, v in r.faradaic_current_per_depth.items()})
    return out


def solved(call, start, monkeypatch):
    monkeypatch.setattr(ec, "_SOLID_START", start)
    return call()


# both collectors held (the cases the 0 V start reached), one electrode set by a current (approval A), both set by
# currents with the electrolyte held at 0 V on `top` (approval B)
SAME = {
    "U 0.5 V": (cell("0.1 V", "0.5 V", "0 V", "0.2 V"), None, None),
    "U 1 V": (cell("0.1 V", "1 V", "0 V", "0.7 V"), None, None),
    "U 2 V": (cell("0.1 V", "2 V", "0 V", "1.7 V"), None, None),
    "shifted": (cell("0 V", "0 V", "-0.1 V", "-0.3 V"), None, None),
    "A, U 0.1 V": (cell("0.1 V", "0.1 V", "0 V", None), (0.0, 1.0), None),
    "A, U 1 V": (cell("0.1 V", "1 V", "0 V", None), (0.0, 1.0), None),
    "B, U 0.1 V": (cell("0.1 V", "0.1 V", None, None), (-1.0, 1.0), "top"),
}


@pytest.mark.parametrize("case", sorted(SAME))
def test_c1_c2_the_new_start_gives_the_old_answers_in_no_more_iterations(case, monkeypatch):
    doc, sources, reference = SAME[case]
    call = engine(doc, sources, reference)
    old, new = solved(call, "zero", monkeypatch), solved(call, "collector", monkeypatch)
    a, b = fields(old), fields(new)
    for k, x in a.items():
        scale = float(np.nanmax(np.abs(x)))
        assert np.nanmax(np.abs(b[k] - x)) <= 1e-9 * scale, (case, k)
    if case != "shifted":
        assert new.iteration_count <= old.iteration_count, (case, old.iteration_count, new.iteration_count)
    # post hoc: the shifted cell (U = 0 V) took 6 iterations from 0 V, where it sits at zero overpotential, and takes 8
    # from its collectors; C2 is registered over the steady cases of the electrochemistry tests, where none takes more


@pytest.mark.parametrize("u", ["0.5 V", "1 V", "2 V", "3 V", "3.9 V"])
def test_c3_a_far_electrode_converges_unshifted_with_the_shifted_currents(u, monkeypatch):
    """With the 0 V start, 3 V and 3.9 V ended in a singular factorisation, and 0.5 to 2 V took 12 to 41 iterations."""
    volts = float(u.split()[0])
    far = solved(engine(cell("0.1 V", u, "0 V", f"{volts - 0.3:g} V")), "collector", monkeypatch)
    shifted = solved(engine(cell("0 V", "0 V", "-0.1 V", "-0.3 V")), "collector", monkeypatch)
    currents = {k: float(v) for k, v in far.inward_current_per_depth.items()}
    assert abs(sum(currents.values())) <= 1e-9 * max(abs(v) for v in currents.values())
    for tag, value in shifted.inward_current_per_depth.items():
        assert abs(currents[tag] - float(value)) <= 1e-9 * abs(float(value)), (tag, currents[tag], value)


def test_c3_the_registered_cell_at_0_1_and_3_9_volts(monkeypatch):
    with monkeypatch.context() as m:
        m.setattr(ec, "_SOLID_START", "zero")
        with pytest.raises(RuntimeError, match="Factor is exactly singular"):
            engine(cell("0.1 V", "3.9 V", "0 V", "3.6 V"))()
    r = solved(engine(cell("0.1 V", "3.9 V", "0 V", "3.6 V")), "collector", monkeypatch)
    currents = [float(v) for v in r.inward_current_per_depth.values()]
    assert abs(sum(currents)) <= 1e-9 * max(map(abs, currents))


def test_approval_a_solid_set_by_a_current_starts_at_its_equilibrium_potential(monkeypatch):
    """An electrode without a collector potential starts at U plus the electrolyte's start potential: at U = 3.9 V the
    0 V start was singular; now it converges, and its solid sits about U above the electrolyte."""
    call = engine(cell("0.1 V", "3.9 V", "0 V", None), (0.0, 1.0))
    with monkeypatch.context() as m:
        m.setattr(ec, "_SOLID_START", "zero")
        with pytest.raises(RuntimeError, match="Factor is exactly singular"):
            call()
    r = solved(call, "collector", monkeypatch)
    near = solved(engine(cell("0.1 V", "0.1 V", "0 V", None), (0.0, 1.0)), "collector", monkeypatch)
    given = float(near.faradaic_current_per_depth["electrode"])          # a current-set electrode passes it at any U
    assert abs(float(r.faradaic_current_per_depth["electrode"]) - given) <= 1e-9 * abs(given)
    assert 3.9 < float(np.nanmax(r.electrode_potential)) < 4.1


def test_c5_the_transient_path_is_bit_identical(monkeypatch):
    call = engine(json.loads(EXAMPLE.read_text(encoding="utf-8")))
    old, new = solved(call, "zero", monkeypatch), solved(call, "collector", monkeypatch)
    assert len(old.states) == len(new.states)
    for x, y in zip(old.states, new.states):
        for k in ("electric_potential", "electrode_potential"):
            assert np.array_equal(np.asarray(getattr(x, k)), np.asarray(getattr(y, k)), equal_nan=True), k
        for name in x.concentration:
            assert np.array_equal(np.asarray(x.concentration[name]), np.asarray(y.concentration[name])), name


def test_approval_b_with_both_set_by_currents_the_electrolyte_fixes_the_level(monkeypatch):
    """Both electrodes set by currents: neither solid has a prescribed potential, so only the electrolyte fixes the
    potential level, here 0 V on `top` (a reference); without one the engine refuses the call. Each solid starts at
    its U plus the electrolyte's start potential, and the answers are the 0 V start's (C1 above, at U = 0.1 V)."""
    with pytest.raises(ValueError, match="give at least one electrode, prescribed electric potential or prescribed electrode"):
        engine(cell("0.1 V", "0.1 V", None, None), (-1.0, 1.0))()
    r = solved(engine(cell("0.1 V", "0.1 V", None, None), (-1.0, 1.0), "top"), "collector", monkeypatch)
    assert r.relative_residual <= ec.NEWTON_TOLERANCE


# ---- post hoc: the residual floor in B (not registered) ------------------------------------------------------

@pytest.mark.parametrize("u", ["1 V", "3.9 V"])
def test_post_hoc_both_set_by_currents_far_from_0_volts_converge_at_their_rounding_floor(u, monkeypatch):
    """With both electrodes set by currents, the solid near U = 1 or 3.9 V is held only to eps |phi_1|, and its stiff
    conduction turns that into a residual of about eps |K| |phi_1| (2.0e-13 and 7.3e-13 A/m) that no iterate goes below:
    8.4e-10 and 3.0e-9 of the rows' difference scale, above the acceptance. Both starts stopped at 2.0e-10 and 3.7e-10
    ("line search found no decrease"). The solid rows' scale is at least the rounding floor of the same terms at the
    absolute level (_rounding_floor), and the run converges: each electrode passes the current it is given, as at
    U = 0.1 V, and its solid sits U higher."""
    near = solved(engine(cell("0.1 V", "0.1 V", None, None), (-1.0, 1.0), "top"), "collector", monkeypatch)
    far = solved(engine(cell("0.1 V", u, None, None), (-1.0, 1.0), "top"), "collector", monkeypatch)
    assert far.relative_residual <= ec.NEWTON_TOLERANCE
    for region, value in near.faradaic_current_per_depth.items():
        assert abs(float(far.faradaic_current_per_depth[region]) - float(value)) <= 1e-9 * abs(float(value)), region
    shift = float(u.split()[0]) - 0.1
    right = np.asarray(far.electrode_potential) - np.asarray(near.electrode_potential)
    finite = np.isfinite(right) & (right > shift / 2)
    assert finite.any() and np.allclose(right[finite], shift, rtol=1e-6, atol=1e-6)


# ---- the floor's excess, reported, and its warning (WARN_EXCESS) ----------------------------------------------

def test_the_floor_excess_is_reported_and_warns_above_warn_excess(monkeypatch):
    """B at U = 3.9 V: the solid rows' floor is 3055 times their scale (results), reported per row; below
    _rounding_floor.WARN_EXCESS (1e6) there is no warning. The same cell with a 1e6 S/m solid shrinks the solid's
    potential differences 1e4 times: 3.05e7, and the warning names the electrode and the resolution."""
    from galerkin._rounding_floor import WARN_EXCESS
    b = solved(engine(cell("0.1 V", "3.9 V", None, None), (-1.0, 1.0), "top"), "collector", monkeypatch)
    assert set(b.rounding_floor_excess) == {"electric_potential", "electrode_potential",
                                            "electrode_potential:electrode", "electrode_potential:left_electrode"}
    assert 2.9e3 < b.rounding_floor_excess["electrode_potential"] < 3.2e3, dict(b.rounding_floor_excess)
    assert b.rounding_floor_excess["electric_potential"] < 1 and b.warnings == ()
    stiff = cell("0.1 V", "3.9 V", None, None)
    for pe in next(iter(stiff["physics"].values()))["porous_electrodes"].values():
        pe["electrical_conductivity"] = "1e6 S/m"
    s = solved(engine(stiff, (-1.0, 1.0), "top"), "collector", monkeypatch)
    assert s.rounding_floor_excess["electrode_potential"] > WARN_EXCESS
    (text,) = s.warnings
    assert text.startswith("rounding limits the resolution: solid (electrode) potential differences of ")
    assert "in 'electrode' at a level of 3.99" in text and "eps |phi| / dphi = " in text


def test_a_shipped_example_reports_no_binding_floor_and_no_rounding_warning():
    """The shipped secondary cell: the floor does not bind (excess below 1), no warning, no W-ROUNDING-RESOLUTION."""
    from simcase import run
    doc = json.loads((EXAMPLE.parent / "electrochemistry_secondary_cell.json").read_text(encoding="utf-8"))
    result = run(Document.from_dict(doc), verbose=False)
    summary = result.summary()
    excess = summary["rounding_floor_excess"]
    assert excess and all(v["value"] < 1 for v in excess.values()), excess
    assert result.solved.warnings == ()
    assert not [d for d in result.doc.diagnostics if d.code == "W-ROUNDING-RESOLUTION"]
    assert "rounding floor over scale" not in "\n".join(result.log)


def test_the_kind_raises_w_rounding_resolution_from_the_engine_warning(monkeypatch):
    """The kind carries the engine's warning as W-ROUNDING-RESOLUTION at porous_electrodes (the buoyant kinds' code)."""
    from simcase import run
    text = ("rounding limits the resolution: solid (electrode) potential differences of 6.1e-11 V in 'electrode' at a "
            "level of 3.99 V are below the rounding of its current rows")
    original = ec.solve_tertiary_current_distribution

    def solve(*args, **kwargs):
        r = original(*args, **kwargs)
        import dataclasses
        return dataclasses.replace(r, states=tuple(dataclasses.replace(s, warnings=(text,)) for s in r.states))
    monkeypatch.setattr(ec, "solve_tertiary_current_distribution", solve)
    result = run(Document.from_dict(json.loads(EXAMPLE.read_text(encoding="utf-8"))), verbose=False)
    found = [d for d in result.doc.diagnostics if d.code == "W-ROUNDING-RESOLUTION"]
    assert len(found) == 1 and found[0].path.endswith(".porous_electrodes") and str(found[0].message) == text


def test_a_transient_cell_without_current_converges_to_zero_current():
    """Both electrodes 0.1 V below their U (U 0.1 / 1 V, collectors 0 / 0.9 V): the cell carries no current. The
    transient solve stalled at round-off ("line search found no decrease"); with the current rows' rounding floor it
    converges, and its currents are zero to round-off, as the shifted cell's. Its solid rows have no terms at zero
    current (a floor 7.4e306 times their scale), but the document drives no current, so the 1e10 refusal does not
    apply; the rounding warning stays."""
    from simcase import run
    result = run(Document.from_dict(cell("0.1 V", "1 V", "0 V", "0.9 V", steady=False)), verbose=False)
    for state in result.solved.states[1:]:
        assert all(abs(float(v)) <= 1e-12 for v in state.faradaic_current_per_depth.values())
    assert [d for d in result.doc.diagnostics if d.code == "W-ROUNDING-RESOLUTION"]
