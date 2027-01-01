# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a frame document says about its own answer: ``W-FRAME-SUBDIVISION``, ``W-SMALL-STRAIN`` and
``W-NODE-ON-MEMBER``, against closed forms."""
import json
import math
import re

import numpy as np
import pytest

from simcase import Document, run
from simcase.cli import main

SUBDIVISION, LARGE, ON_MEMBER = "W-FRAME-SUBDIVISION", "W-SMALL-STRAIN", "W-NODE-ON-MEMBER"
E, SIDE = 210e9, 0.01
AREA, INERTIA = SIDE ** 2, SIDE ** 4 / 12.0
EI = E * INERTIA


def _bar(kind, held, parts=None, length=1.0, **entry):
    block = {"version": 1, "length_unit": "m", "nodes": {"a": [0, 0, 0], "b": [length, 0, 0]},
             "sections": {"bar": {"shape": "rectangle", "width": "10 mm", "height": "10 mm"}},
             "members": {"m": {"start": "a", "end": "b", "section": "bar", "material": "steel",
                               "orientation": [0, 1, 0]}}}
    if parts is not None:
        block["subdivision_count"] = parts
    return {"openphysics": "0.3", "name": "bar", "geometry": {"frame": block},
            "materials": {"steel": {"youngs_modulus": "210 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"}},
            "physics": {"frame": {"type": f"mechanics.{kind}", "held": held, **entry}}}


def _run(data):
    return run(Document.from_dict(data), verbose=False)


def _found(result, code):
    return [d for d in result.doc.diagnostics if d.code == code]


CANTILEVER = {"a": ["clamped"], "b": ["uz", "ry"]}                     # in the x-y plane
PINNED = {"a": ["pinned"], "b": ["uy", "uz", "rx"]}


# ----------------------------------------------------------------------------- subdivision

def test_frequencies_of_too_few_parts_are_named_with_a_count_that_is_enough():
    data = _bar("frame_modes3d", {"a": ["clamped"]}, parts=2, mode_count=8)
    result = _run(data)
    exact = np.array([b ** 2 / (2 * math.pi) * math.sqrt(EI / (7850.0 * AREA)) for b in
                      (1.875104, 4.694091, 7.854757, 10.995541) for _ in range(2)])           # a square section: twice each
    off = result.solved.frequency / exact - 1.0
    found, = _found(result, SUBDIVISION)
    named = {int(x) for x in re.findall(r"\d+", found.message.split(" too high")[0])}
    assert found.severity == "warning" and found.path == "geometry.frame.subdivision_count"
    assert {i + 1 for i in np.flatnonzero(off > 0.05)} <= named and off.max() > 0.2
    assert not named & {i + 1 for i in np.flatnonzero(off < 0.01)}
    data["geometry"]["frame"]["subdivision_count"] = int(re.search(r"use subdivision_count (\d+)", found.message)[1])
    better = _run(data)
    assert not _found(better, SUBDIVISION) and np.all(np.abs(better.solved.frequency / exact - 1.0) < 0.02)


def test_members_with_their_own_counts_get_a_factor():
    data = _bar("frame_modes3d", CANTILEVER, parts=1, mode_count=2)
    block = data["geometry"]["frame"]
    block["nodes"]["c"] = [2.0, 0, 0]
    block["members"]["n"] = {**block["members"]["m"], "start": "b", "end": "c", "subdivision_count": 3}
    data["physics"]["frame"].update(held={"a": ["clamped"], "c": ["clamped"]}, mode_count=6)
    found, = _found(_run(data), SUBDIVISION)
    assert re.search(r"use \d+ times the subdivision_count of every member", found.message)


def test_a_load_factor_of_too_few_parts():
    data = _bar("frame_buckling3d", PINNED, parts=1, mode_count=1,
                nodal_loads=[{"node": "b", "force": ["-1 N", "0 N", "0 N"]}])
    result = _run(data)
    euler = math.pi ** 2 * EI
    assert result.solved.load_factor[0] / euler - 1.0 == pytest.approx(0.216, abs=0.01)
    found, = _found(result, SUBDIVISION)
    assert found.message.startswith("load factor 1 is too high")
    data["geometry"]["frame"]["subdivision_count"] = int(re.search(r"use subdivision_count (\d+)", found.message)[1])
    better = _run(data)
    assert not _found(better, SUBDIVISION) and better.solved.load_factor[0] == pytest.approx(euler, rel=0.02)


def test_repeated_twist_factors_are_no_sign_of_too_few_parts():
    # a cross-shaped section twists first: one equal factor per free node, so a finer split adds more of them
    data = _bar("frame_buckling3d", {"a": ["clamped"], "b": ["uy", "uz", "ry", "rz"]}, parts=8, mode_count=8,
                nodal_loads=[{"node": "b", "force": ["-1 N", "0 N", "0 N"]}])
    data["geometry"]["frame"]["sections"]["bar"] = {
        "shape": "general", "cross_section_area": "400 mm^2", "second_moment_of_area": ["2e5 mm^4", "2e5 mm^4"],
        "torsion_constant": "100 mm^4", "shear_correction_factor": [0.8, 0.8]}
    result = _run(data)
    assert np.sum(result.solved.torsion_energy_fraction > 0.999) >= 7
    assert not _found(result, SUBDIVISION)


# ----------------------------------------------------------------------------- large displacement

def _tip(load, **entry):
    return _bar("frame3d", {"a": ["clamped"]}, nodal_loads=[{"node": "b", "force": ["0 N", f"{load * EI!r} N", "0 N"]}],
                **entry)


@pytest.mark.parametrize("load, off", [(0.1, 0.1), (0.3, 1.0), (1.0, 10.5), (2.0, 35.1), (10.0, 311.0)])
def test_a_cantilever_against_the_elastica(load, off):
    # off: the linear end deflection over the elastica's (Bisshopp and Drucker 1945), minus one, in per cent
    found = _found(_run(_tip(load)), LARGE)
    assert bool(found) is (off > 5.0)
    if found:
        said = float(re.search(r"about ([\d.e+]+) % too large", found[0].message)[1])
        assert said == pytest.approx(off, rel=0.06)


@pytest.mark.parametrize("ratio, warns", [(0.005, False), (0.2, True), (-0.3, True), (-0.004, False)])
def test_an_axial_force_on_a_bent_beam(ratio, warns):
    # P-delta: the deflection grows by about 1/(1 - ratio) under ratio times Euler's load
    data = _bar("frame3d", PINNED, nodal_loads=[{"node": "b", "force": [f"{-ratio * math.pi ** 2 * EI!r} N", "0 N", "0 N"]}],
                member_loads=[{"member": "m", "line_force_density": ["0 N/m", "0.1 N/m", "0 N/m"]}])
    found = _found(_run(data), LARGE)
    assert bool(found) is warns
    if found:
        assert ("too small" if ratio > 0 else "too large") in found[0].message


@pytest.mark.parametrize("deflection, warns", [(0.1, False), (1.0, True)])
def test_ends_that_cannot_pull_in(deflection, warns):
    # deflection over the radius of gyration: a string force of about a quarter of its square times Euler's load
    q = 384.0 * EI / 5.0 * deflection * SIDE / math.sqrt(12.0)
    held = {"a": ["pinned"], "b": ["ux", "uy", "uz", "rx"]}
    data = _bar("frame3d", held, member_loads=[{"member": "m", "line_force_density": ["0 N/m", f"{q!r} N/m", "0 N/m"]}])
    assert bool(_found(_run(data), LARGE)) is warns


@pytest.mark.parametrize("ratio, warns", [(0.95, False), (1.05, True)])
def test_a_straight_column_above_its_buckling_load(ratio, warns):
    data = _bar("frame3d", {"a": ["clamped"]},
                nodal_loads=[{"node": "b", "force": [f"{-ratio * math.pi ** 2 / 4.0 * EI!r} N", "0 N", "0 N"]}])
    found = _found(_run(data), LARGE)
    assert bool(found) is warns
    if found:
        assert "above its buckling load" in found[0].message


def _said(result):
    return " ".join(d.message for d in _found(result, LARGE))


def _moments(young=E):
    shear = young / 2.6
    return young * 0.1 * 0.005 ** 3 / 12.0, shear * 0.1 * 0.005 ** 3 / 3.0 * (1.0 - 0.63 * 0.05)


@pytest.mark.parametrize("ratio, warns", [(0.01, False), (0.3, True), (1.1, True)])
def test_the_force_that_moves_a_support(ratio, warns):
    # a clamped-guided column moved sideways: V = 12 EI d/L^3 u^3/(3 (tan u - u)), u = sqrt(N/EI) L/2
    force = ratio * math.pi ** 2 * EI
    data = _bar("frame3d", {"a": ["clamped"], "b": ["uz", "rx", "ry", "rz"]}, parts=4, prescribed={"b": {"uy": "20 mm"}},
                nodal_loads=[{"node": "b", "force": [f"{-force!r} N", "0 N", "0 N"]}])
    said = _said(_run(data))
    assert bool(said) is warns
    if warns:
        u = math.sqrt(force / EI) / 2.0
        off = 3.0 * (math.tan(u) - u) / u ** 3 - 1.0
        assert "the force or moment that moves a support" in said
        assert "has the wrong sign" in said if off < -1.0 else \
            float(re.search(r"about ([\d.]+) % too large", said)[1]) == pytest.approx(100.0 * off, rel=0.05)


@pytest.mark.parametrize("parts", [1, 8])
@pytest.mark.parametrize("ratio, warns", [(0.5, False), (1.05, True), (3.0, True)])
def test_a_deep_strip_that_tips_over_sideways(ratio, warns, parts):
    # Prandtl (1899): a cantilever strip under an end force buckles at 4.013 sqrt(EI GJ)/L^2
    bending, twisting = _moments()
    load = 4.013 * math.sqrt(bending * twisting) * ratio
    data = _bar("frame3d", {"a": ["clamped"]}, parts=parts,
                nodal_loads=[{"node": "b", "force": ["0 N", f"{1e-4 * load!r} N", f"{-load!r} N"]}])
    data["geometry"]["frame"]["sections"]["bar"] = {"shape": "rectangle", "width": "5 mm", "height": "100 mm"}
    said = _said(_run(data))
    assert bool(said) is warns and ("buckling load" in said) is warns


@pytest.mark.parametrize("sway", [0.0, 0.02, 0.2])
def test_a_member_is_judged_by_its_own_deflection(sway):
    # a - b is near its buckling load whatever the column c - d, which hangs on it by a thick arm, does
    pin = 2.046 * math.pi ** 2 * EI
    data = _bar("frame3d", {"a": ["clamped"], "c": ["clamped"], "b": ["uy", "uz", "rx"]}, parts=4,
                nodal_loads=[{"node": "b", "force": [f"{-0.8 * pin!r} N", "0 N", "0 N"]},
                             {"node": "d", "force": [f"{sway * 3.0 * EI / 27.0!r} N", "0 N", "0 N"]}],
                member_loads=[{"member": "m", "line_force_density": ["0 N/m", "0 N/m", f"{-0.37 * EI!r} N/m"]}])
    block = data["geometry"]["frame"]
    block["nodes"].update(c=[0, 5, 0], d=[0, 5, 3])
    block["members"]["arm"] = {**block["members"]["m"], "end": "c", "orientation": [0, 0, 1]}
    block["members"]["column"] = {**block["members"]["m"], "start": "c", "end": "d", "orientation": [1, 0, 0]}
    said = _said(_run(data))
    assert "too small" in said
    if sway == 0.2:
        assert "the deflection of member m is about 80 % too small" in said


def _pushed_column(ratio):
    data = _bar("frame3d", {"a": ["ux", "uy", "uz", "rx"], "b": ["uy", "uz", "rx"], "c": ["clamped"]}, parts=4,
                nodal_loads=[{"node": "b", "force": [f"{-ratio * math.pi ** 2 * EI!r} N", "0 N", "0 N"]},
                             {"node": "d", "force": [f"{0.03 * 3.0 * EI / 1.5 ** 3!r} N", "0 N", "0 N"]}],
                member_loads=[{"member": "m", "line_force_density": [
                    "0 N/m", f"{0.0009 * (1.0 - ratio) * 384.0 * EI / 5.0!r} N/m", "0 N/m"]}])
    block = data["geometry"]["frame"]
    block["nodes"].update(c=[0, 5, 0], d=[0, 5, 1.5])
    block["members"]["other"] = {**block["members"]["m"], "start": "c", "end": "d", "orientation": [1, 0, 0]}
    return data


def test_a_member_below_the_pushed_share_with_a_small_bow_is_not_judged():
    """The same column at 0.29 of its Euler load, below the rule's "more than 0.3" (PUSHED), with a bow below 1/1000 of
    its length: it is not judged, so no deflection or bow warning names it (review of the 0.31 case)."""
    said = _said(_run(_pushed_column(0.29)))
    assert "deflection of member m" not in said and "bow of member m" not in said


@pytest.mark.parametrize("ratio", [0.31, 0.7, 0.95])
def test_a_member_near_its_buckling_load_is_judged_however_small_its_bow(ratio):
    # a pinned column pushed by ratio times its Euler load, with a side load that bows it by less than 1/1000 of its
    # length, beside a column whose end moves more. The rule is "more than 0.3" (PUSHED): the first case was 0.3
    # itself, judged on Linux because its share rounded one ulp above and not on macOS, so it is 0.31, inside the rule
    said = _said(_run(_pushed_column(ratio)))
    assert "deflection of member m" in said or "bow of member m" in said
    assert ("more than 0.9 of the frame's linear buckling load" in said) is (ratio > 0.9)


@pytest.mark.parametrize("angle, warns", [(0.2, False), (0.31, True), (0.5, True)])
def test_an_end_that_is_drawn_in(angle, warns):
    # an end moment bends a cantilever into an arc: its end comes in by L (1 - sin a/a), which the linear answer leaves out
    data = _bar("frame3d", {"a": ["clamped"]}, parts=8,
                nodal_loads=[{"node": "b", "moment": ["0 N m", f"{angle * EI!r} N m", "0 N m"]}])
    said = _said(_run(data))
    assert bool(said) is warns
    if warns:
        off = math.hypot(1.0 - math.sin(angle) / angle, angle / 2.0 - (1.0 - math.cos(angle)) / angle) / (angle / 2.0)
        assert float(re.search(r"up to about ([\d.]+) %", said)[1]) == pytest.approx(100.0 * off, rel=0.05)


def test_a_beam_whose_end_slides_in():
    # equal and opposite end moments bend it into an arc of 0.7 rad: one end slides by L (1 - sin(0.35)/0.35)
    data = _bar("frame3d", {"a": ["pinned"], "b": ["uy", "uz", "rx"]}, parts=8,
                nodal_loads=[{"node": n, "moment": ["0 N m", f"{s * 0.7 * EI!r} N m", "0 N m"]} for n, s in (("a", 1), ("b", -1))])
    said = _said(_run(data))
    assert "comes out as zero in a linear answer" in said
    linear, slide = 0.7 / 8.0, 1.0 - math.sin(0.35) / 0.35
    assert float(re.search(r"up to about ([\d.]+) %", said)[1]) == pytest.approx(100.0 * slide / linear, rel=0.03)


@pytest.mark.parametrize("arm", [0.05, 0.3, 1.0])
def test_a_twisted_shaft_that_turns_its_arms(arm):
    twist = 0.31 * E / 2.6 * 0.1406 * SIDE ** 4
    data = _bar("frame3d", {"a": ["clamped"]}, parts=4, nodal_loads=[{"node": "b", "moment": [f"{twist!r} N m", "0 N m", "0 N m"]}])
    assert not _said(_run(data))                                   # a twist alone moves nothing
    block = data["geometry"]["frame"]
    for name, side in (("c", arm), ("d", -arm)):
        block["nodes"][name] = [1.0, side, 0]
        block["members"][f"to_{name}"] = {**block["members"]["m"], "start": "b", "end": name, "orientation": [0, 0, 1]}
    assert "displacements are off by up to about" in _said(_run(data))


def test_a_heated_beam_above_its_buckling_load_is_told_so():
    heat = 1.05 * math.pi ** 2 * EI / (E * AREA) / 1e-5
    data = _bar("frame3d", {"a": ["pinned"], "b": ["ux", "uy", "uz", "rx"]}, parts=4,
                member_loads=[{"member": "m", "line_force_density": ["0 N/m", "0 N/m", "1 N/m"]},
                              {"member": "m", "temperature_change": f"{heat!r} K"}])
    data["materials"]["steel"]["linear_expansion_coefficient"] = "1e-5 1/K"
    assert "above the frame's linear buckling load" in _said(_run(data))


@pytest.mark.parametrize("digits", [3, 4, 6])
def test_a_rounded_node_on_a_slanted_member(digits):
    data = _tip(0.01)
    block, x = data["geometry"]["frame"], round(4.0 / 3.0, digits)
    block["nodes"].update(b=[4.0, 0, 3.0], c=[x, 0, 1.0], d=[x, 1.0, 1.0])
    block["members"]["stem"] = {**block["members"]["m"], "start": "c", "end": "d", "orientation": [0, 0, 1]}
    data["physics"]["frame"]["held"]["d"] = ["clamped"]
    assert [d.path for d in _found(_run(data), ON_MEMBER)] == ["geometry.frame.nodes.c"]


def test_the_time_of_the_checks_is_in_the_summary():
    assert _run(_tip(1.0)).summary()["timing"]["wall_time"]["checks"]["value"] > 0.0


# ----------------------------------------------------------------------------- strict and accept

def _crossing():
    data = _tip(0.01)
    block = data["geometry"]["frame"]
    block["nodes"].update(c=[0.5, 0, 0], d=[0.5, 0, 1])
    block["members"]["stem"] = {**block["members"]["m"], "start": "c", "end": "d"}
    data["physics"]["frame"]["held"]["d"] = ["clamped"]
    return data


CASES = {SUBDIVISION: _bar("frame_modes3d", CANTILEVER, parts=1, mode_count=2), LARGE: _tip(2.0), ON_MEMBER: _crossing()}


@pytest.mark.parametrize("code", CASES)
def test_strict_stops_and_accept_lets_through(code, tmp_path, capsys):
    data = json.loads(json.dumps(CASES[code]))
    source = tmp_path / "frame.json"
    source.write_text(json.dumps(data))
    assert main(["run", str(source), "--out", str(tmp_path / "plain")]) == 0
    assert code in capsys.readouterr().out
    assert main(["run", str(source), "--strict", "--out", str(tmp_path / "strict")]) != 0
    said = capsys.readouterr()
    assert code in said.out + said.err and "refused under --strict" in said.err
    data["physics"]["frame"]["accept"] = {code: "looked at"}
    source.write_text(json.dumps(data))
    assert main(["run", str(source), "--strict", "--out", str(tmp_path / "accepted")]) == 0
    found, = _found(_run(data), code)
    assert found.acknowledged == "looked at"
    summary = json.loads((tmp_path / "accepted" / "summary.json").read_text())
    assert any(d["code"] == code for d in summary["diagnostics"])


# ----------------------------------------------------------------------------- moments

def _column_beside_a_cantilever(moment, ratio=0.25):
    """The pinned column under an axial force and end moments, and a cantilever that bends a hundred times as far."""
    data = _bar("frame3d", {**PINNED, "c": ["clamped"]}, nodal_loads=[
        {"node": "a", "moment": ["0 N m", "0 N m", f"{-moment} N m"]},
        {"node": "b", "force": [f"{-ratio * math.pi ** 2 * EI} N", "0 N", "0 N"], "moment": ["0 N m", "0 N m", f"{moment} N m"]},
        {"node": "d", "force": ["0 N", f"{3 * EI * 0.02} N", "0 N"]}])
    block = data["geometry"]["frame"]
    block["nodes"].update(c=[0, 5, 0], d=[1, 5, 0])
    block["members"]["far"] = {**block["members"]["m"], "start": "c", "end": "d"}
    return data


def test_a_columns_moment_is_told_where_its_deflection_is_too_small_to_be():
    moment = 0.6e-3 * 8 * EI                               # it bows by 0.0006 of its length, which is not judged
    found, = _found(_run(_column_beside_a_cantilever(moment)), LARGE)
    short = 1.0 - math.cos(math.pi / 2.0 * math.sqrt(0.25))
    said = re.search(r"largest bending moment of member m is about ([\d.]+) % too small", found.message)
    assert float(said[1]) == pytest.approx(100.0 * short, abs=1.0) and found.path == "physics.frame"
    data = _column_beside_a_cantilever(moment)
    data["physics"]["frame"]["accept"] = {LARGE: "checked by hand"}
    assert [d.acknowledged for d in _found(_run(data), LARGE)] == ["checked by hand"]


def test_a_moment_that_is_little_of_a_columns_stress_is_not_told():
    assert not _found(_run(_column_beside_a_cantilever(0.02e-3 * 8 * EI)), LARGE)
    assert not _found(_run(_column_beside_a_cantilever(0.6e-3 * 8 * EI, ratio=0.05)), LARGE)
