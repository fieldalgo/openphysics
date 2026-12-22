# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The frame documents with loads inside members and nodal springs (the document gates of the galerkin frame
loads/springs registration): document = API (SHA-256 of every array), units, a split member against one member,
equilibrium, and refusals with their codes and paths."""

import copy
import hashlib

import numpy as np
import pytest

from galerkin.frame3d import Member, member_axes, rectangle_section, solve_frame_3d, solve_frame_modes_3d
from simcase import Document, DocumentError, run

E, NU = 210e9, 0.3
G = E / (2.0 * (1.0 + NU))


def _sha(arrays):
    h = hashlib.sha256()
    for key in sorted(arrays):
        a = np.ascontiguousarray(np.asarray(arrays[key]))
        h.update(key.encode() + str(a.dtype).encode() + str(a.shape).encode() + a.tobytes())
    return h.hexdigest()


FIELDS = ("displacement", "rotation", "frame", "position", "normal_force", "shear_force", "torsional_moment",
          "bending_moment", "reaction_force", "reaction_moment", "applied_force", "applied_moment", "strain_energy",
          "station_displacement", "station_rotation", "spring_force", "spring_moment")


def _solved(s):
    return {k: getattr(s, k) for k in FIELDS if hasattr(s, k)}


def document(unit="m", parts=None, **entry):
    """A two-member frame in the x-z plane: a beam a-b (4 m) and a column b-c (3 m) down to a spring base."""
    k = 1000.0 if unit == "mm" else 1.0
    block = {"version": 1, "length_unit": unit,
             "nodes": {"a": [0, 0, 0], "b": [4 * k, 0, 0], "c": [4 * k, 0, -3 * k]},
             "sections": {"bar": {"shape": "rectangle", "width": "100 mm" if unit == "mm" else "0.1 m",
                                  "height": "300 mm" if unit == "mm" else "0.3 m"}},
             "members": {"beam": {"start": "a", "end": "b", "section": "bar", "material": "steel",
                                  "orientation": [0, 1, 0]},
                         "column": {"start": "b", "end": "c", "section": "bar", "material": "steel",
                                    "orientation": [0, 1, 0]}}}
    if parts:
        block["subdivision_count"] = parts
    physics = {"type": "mechanics.frame3d", "held": {"a": ["clamped"], "c": ["ux", "uy", "rx", "rz"]}, **entry}
    return {"openphysics": "0.3", "name": "frame_loads", "geometry": {"frame": block},
            "materials": {"steel": {"youngs_modulus": "210 GPa", "poisson_ratio": 0.3}},
            "physics": {"frame": physics}}


def loads(unit="m"):
    si = unit == "m"
    kn = (lambda v: f"{v * 1000:g} N") if si else (lambda v: f"{v:g} kN")
    knm = (lambda v: f"{v * 1000:g} N m") if si else (lambda v: f"{v:g} kN m")
    knpm = (lambda v: f"{v * 1000:g} N/m") if si else (lambda v: f"{v:g} kN/m")
    dist = (lambda v: f"{v:g} m") if si else (lambda v: f"{v * 1000:g} mm")
    return dict(
        member_loads=[
            {"member": "beam", "distance": dist(1.3), "force": [kn(0), kn(2), kn(-15)]},
            {"member": "beam", "distance": dist(2.6), "moment": [knm(0), knm(3), knm(0)], "axes": "local"},
            {"member": "beam", "from": dist(0.5), "to": dist(3.5), "line_force_density": [knpm(0), knpm(0), knpm(-2)],
             "line_force_density_end": [knpm(0), knpm(0), knpm(-6)]},
            {"member": "column", "line_force_density": [knpm(1), knpm(0), knpm(0)],
             "line_force_density_end": [knpm(0), knpm(0), knpm(0)], "axes": "local"}],
        springs={"c": {"uz": "5000 kN/m" if not si else "5000000 N/m", "ry": "2000 kN m" if not si else "2000000 N m"}})


def direct():
    """The engine call for document(**loads()), built here: local loads turned to global with member_axes."""
    sec = rectangle_section(width=0.1, height=0.3, poisson_ratio=0.3)
    nodes = np.array([[0.0, 0, 0], [4, 0, 0], [4, 0, -3]])
    members = [Member(0, 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(0.0, 1.0, 0.0)),
               Member(1, 2, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(0.0, 1.0, 0.0))]
    axes = member_axes(nodes, members)
    return solve_frame_3d(
        nodes, members, held={0: "clamped", 2: ("ux", "uy", "rx", "rz")},
        springs={2: {"uz": 5e6, "ry": 2e6}},
        point_forces={0: [(1.3, np.array([0.0, 2000.0, -15000.0]))]},
        point_moments={0: [(2.6, axes[0].T @ np.array([0.0, 3000.0, 0.0]))]},
        line_loads={0: [(0.5, 3.5, np.array([0.0, 0.0, -2000.0]), np.array([0.0, 0.0, -6000.0]))],
                    1: [(0.0, 3.0, axes[1].T @ np.array([1000.0, 0.0, 0.0]), axes[1].T @ np.zeros(3))]},
        member_load_axes="global", stations=11)


def test_the_document_equals_the_direct_engine_call():
    r = run(Document.from_dict(document(**loads())), verbose=False)
    assert _sha(_solved(r.solved)) == _sha(_solved(direct()))


def test_the_same_frame_in_mm_and_kn():
    a = run(Document.from_dict(document("mm", **loads("mm"))), verbose=False).solved
    b = run(Document.from_dict(document(**loads())), verbose=False).solved
    families = [("displacement", "station_displacement"), ("rotation", "station_rotation"),
                ("normal_force", "shear_force", "reaction_force", "spring_force"),
                ("torsional_moment", "bending_moment", "reaction_moment", "spring_moment")]
    for fam in families:
        scale = max(float(np.max(np.abs(getattr(b, k)))) for k in fam)
        for k in fam:
            assert float(np.max(np.abs(getattr(a, k) - getattr(b, k)))) <= 1e-12 * scale, k


def test_a_split_member_gives_the_one_part_values_with_a_load_on_an_interior_node():
    data = document(parts=4, **loads())
    data["physics"]["frame"]["member_loads"][0]["distance"] = "1 m"      # on the beam's first interior node
    one = document(**loads())
    one["physics"]["frame"]["member_loads"][0]["distance"] = "1 m"
    split, single = (run(Document.from_dict(d), verbose=False) for d in (data, one))
    assert any(np.any(split.solved.applied_force[i]) for i in range(3, len(split.model.node_names)))
    big = np.max(np.abs(single.solved.displacement))
    for name in ("a", "b", "c"):
        i, j = split.model.node_index[name], single.model.node_index[name]
        assert np.max(np.abs(split.solved.displacement[i] - single.solved.displacement[j])) <= 1e-10 * big
    assert np.max(np.abs(split.solved.spring_force - 0)) > 0
    assert abs(split.solved.spring_force[split.model.node_index["c"], 2]
               - single.solved.spring_force[single.model.node_index["c"], 2]) <= 1e-10 * np.max(
        np.abs(single.solved.spring_force))


def test_equilibrium_and_the_springs_in_the_summary():
    s = run(Document.from_dict(document(**loads())), verbose=False).summary()
    assert s["equilibrium_residual"]["force"] <= 1e-10 and s["equilibrium_residual"]["moment"] <= 1e-10
    assert set(s["springs"]) == {"c"} and s["springs"]["c"]["force"]["unit"] == "N"
    assert s["springs"]["c"]["force"]["values"][2] != 0.0


def test_modes_take_springs_and_equal_the_engine():
    data = document(parts=8)
    data["physics"]["frame"] = {"type": "mechanics.frame_modes3d", "held": {"a": ["clamped"]},
                                "springs": {"c": {"ux": "1e6 N/m", "uz": "1e6 N/m"}}, "mode_count": 3}
    data["materials"]["steel"]["mass_density"] = "7850 kg/m^3"
    r = run(Document.from_dict(data), verbose=False)
    springs = {r.model.node_index["c"]: {"ux": 1e6, "uz": 1e6}}
    ref = solve_frame_modes_3d(r.model.nodes, r.model.members, held={0: "clamped"}, springs=springs, mode_count=3)
    for key in ("frequency", "mode_displacement", "mode_rotation", "modal_mass"):
        assert np.array_equal(getattr(r.solved, key), getattr(ref, key)), key


def _refusal(data):
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return errors[0]


def _with(change):
    data = document(**loads())
    p = data["physics"]["frame"]
    change(p)
    return data


REFUSALS = [
    ("a point load at the start", lambda p: p["member_loads"][0].update(distance="0 m"), "E-DOMAIN",
     "physics.frame.member_loads[0].distance", "on the node"),
    ("a point load at the end", lambda p: p["member_loads"][0].update(distance="4 m"), "E-DOMAIN",
     "physics.frame.member_loads[0].distance", "strictly inside"),
    ("a point load with a line force", lambda p: p["member_loads"][0].update(line_force_density=["0 N/m"] * 3),
     "E-KEY-UNKNOWN", "physics.frame.member_loads[0].line_force_density", "point load"),
    ("a force without a distance", lambda p: p["member_loads"][0].pop("distance"), "E-KEY-MISSING",
     "physics.frame.member_loads[0].distance", "distance"),
    ("from without to", lambda p: p["member_loads"][2].pop("to"), "E-KEY-MISSING",
     "physics.frame.member_loads[2].to", "both from and to"),
    ("a segment past the end", lambda p: p["member_loads"][2].update(to="4.5 m"), "E-DOMAIN",
     "physics.frame.member_loads[2].to", "from < to"),
    ("a segment with a temperature", lambda p: p["member_loads"][2].update(temperature_change="10 K"),
     "E-KEY-UNKNOWN", "physics.frame.member_loads[2].temperature_change", "own entry"),
    ("a spring on a held component", lambda p: p["springs"]["c"].update(ux="1 N/m"), "E-CONTRACT",
     "physics.frame.springs.c.ux", "held and has a spring"),
    ("a spring on a clamped node", lambda p: p["springs"].update(a={"uz": "1 N/m"}), "E-CONTRACT",
     "physics.frame.springs.a.uz", "held and has a spring"),
    ("a spring on a prescribed component",
     lambda p: p.update(prescribed={"b": {"uz": "1 mm"}}, springs={"b": {"uz": "1 N/m"}}), "E-CONTRACT",
     "physics.frame.springs.b.uz", "prescribed and has a spring"),
    ("a spring on an unknown node", lambda p: p["springs"].update(d={"uz": "1 N/m"}), "E-SELECTION-UNKNOWN",
     "physics.frame.springs.d", "node"),
    ("a negative spring", lambda p: p["springs"]["c"].update(uz="-1 N/m"), "E-DOMAIN",
     "physics.frame.springs.c.uz", ""),
]


@pytest.mark.parametrize("case", REFUSALS, ids=[c[0] for c in REFUSALS])
def test_refusals(case):
    _, change, code, path, words = case
    d = _refusal(_with(change))
    assert (d.code, d.path) == (code, path), (d.code, d.path, d.message)
    assert words in d.message, d.message


def _split_sweep_cases():
    out = []
    for direction in ((1.0, 0.0, 0.0), (0.0, 0.6, 0.8), (0.3, -0.5, 0.7)):
        for parts in (3, 7, 10):
            for j in range(1, parts):
                out.append((direction, parts, j))
    return out


def _sweep_document(direction, parts, entry_load):
    d = np.asarray(direction) / np.linalg.norm(direction)
    orient = [0, 0, 1] if abs(d[2]) < 0.9 else [1, 0, 0]
    data = {"openphysics": "0.3", "name": "sweep",
            "geometry": {"frame": {"version": 1, "length_unit": "m",
                                   "nodes": {"a": [0, 0, 0], "b": [float(v) for v in d]},
                                   "sections": {"bar": {"shape": "rectangle", "width": "0.02 m",
                                                        "height": "0.03 m"}},
                                   "members": {"m": {"start": "a", "end": "b", "section": "bar", "material": "steel",
                                                     "orientation": orient}}}},
            "materials": {"steel": {"youngs_modulus": "210 GPa", "poisson_ratio": 0.3}},
            "physics": {"frame": {"type": "mechanics.frame3d", "held": {"a": ["clamped"]},
                                  "member_loads": [entry_load]}}}
    if parts > 1:
        data["geometry"]["frame"]["subdivision_count"] = parts
    return data


@pytest.mark.parametrize("direction, parts, j", _split_sweep_cases())
@pytest.mark.parametrize("kind", ("segment", "point"))
def test_loads_on_split_points_run_and_equal_one_part(direction, parts, j, kind):
    """Post hoc (review): a load position on a split point j L/parts, in exact arithmetic, is snapped to it rather
    than refused through rounding; the split frame gives the one-part nodal values."""
    length = 1.0
    at = j * length / parts
    if kind == "segment":
        load = {"member": "m", "from": "0 m", "to": f"{at!r} m", "line_force_density": ["0 N/m", "0 N/m", "-100 N/m"]}
    else:
        load = {"member": "m", "distance": f"{at!r} m", "force": ["0 N", "0 N", "-100 N"]}
    split = run(Document.from_dict(_sweep_document(direction, parts, load)), verbose=False)
    one = run(Document.from_dict(_sweep_document(direction, 1, load)), verbose=False)
    tip_split = split.solved.displacement[split.model.node_index["b"]]
    tip_one = one.solved.displacement[one.model.node_index["b"]]
    assert np.max(np.abs(tip_split - tip_one)) <= 1e-10 * np.max(np.abs(tip_one))
