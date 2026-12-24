# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""simcase's frame documents (mechanics.frame3d, .frame_modes3d, .frame_buckling3d), the gates registered before
the implementation (with amendment 1):

- I1: each example's arrays equal a direct galerkin.frame3d call built here (SHA-256 of every array);
- I1b: a local line load equals the engine's own local-axes call, 1e-12;
- I2: the same frame in mm, kN and GPa equals the SI document, 1e-12;
- I3: physmat:structural_steel equals a local record of physmat's numbers, bitwise;
- E1-E6: closed forms (cantilever, portal, self weight, equilibrium, Engesser column, beam frequencies);
- D1, D4: the summary's largest displacement (nodes and stations) and largest normal stress (exact);
- R, R2: refusals with their codes and paths, and the node-on-member information item.
"""

import copy
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest

from galerkin.frame3d import (Member, i_section, member_axes, rectangle_section, solve_frame_3d,
                              solve_frame_buckling_3d, solve_frame_modes_3d)
from refsol.beams import frequencies
from simcase import Document, DocumentError, run

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "simcase"
NAMES = ("frame_cantilever_tip_load", "frame_portal_lateral_load", "frame_column_buckling", "frame_beam_modes")
STEEL = dict(youngs_modulus=210e9, poisson_ratio=0.3, mass_density=7850.0, linear_expansion_coefficient=1.216e-05)
G_STEEL = 210e9 / (2.0 * (1.0 + 0.3))


def _load(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def _run(data):
    return run(Document.from_dict(data), verbose=False)


@pytest.fixture(scope="module")
def results():
    return {name: _run(_load(name)) for name in NAMES}


def _sha(arrays):
    h = hashlib.sha256()
    for key in sorted(arrays):
        a = np.ascontiguousarray(np.asarray(arrays[key]))
        h.update(key.encode())
        h.update(str(a.dtype).encode())
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


STATIC_FIELDS = ("displacement", "rotation", "frame", "position", "normal_force", "shear_force", "torsional_moment",
                 "bending_moment", "reaction_force", "reaction_moment", "applied_force", "applied_moment",
                 "strain_energy", "station_displacement", "station_rotation")


def _solved(s):
    """Every array of a galerkin frame result, by field name (a buckling result's prestress too)."""
    out = {k: getattr(s, k) for k in (*STATIC_FIELDS, "frequency", "mode_displacement", "mode_rotation", "modal_mass",
                                      "torsion_energy_fraction", "load_factor", "buckling_displacement",
                                      "buckling_rotation") if hasattr(s, k)}
    if getattr(s, "prestress", None) is not None:
        out.update({f"prestress.{k}": getattr(s.prestress, k) for k in STATIC_FIELDS})
    return out


#: each static array is compared on the scale of its family (post hoc reading of "relative", recorded in the
#: results): an array whose exact value is zero, such as the torsion of a member loaded without torque, holds only
#: rounding noise, and its own maximum is no scale
FAMILIES = {"displacement": ("displacement", "station_displacement"), "rotation": ("rotation", "station_rotation"),
            "force": ("normal_force", "shear_force", "reaction_force", "applied_force"),
            "moment": ("torsional_moment", "bending_moment", "reaction_moment", "applied_moment"),
            "frame": ("frame",), "position": ("position",), "strain_energy": ("strain_energy",)}


def _relative_difference(a, b):
    """max |a - b| of each static array over the largest |b| of its family."""
    out = {}
    for members in FAMILIES.values():
        scale = max(float(np.max(np.abs(np.asarray(getattr(b, k))))) for k in members) or 1e-300
        for k in members:
            out[k] = float(np.max(np.abs(np.asarray(getattr(a, k)) - np.asarray(getattr(b, k))))) / scale
    return out


def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return err.value


def chain(start, end, n):
    """Interior points of a member split into n parts, as the documents number them (after the document nodes)."""
    return [start + (end - start) * (k / n) for k in range(1, n)]


def direct(name):
    """The engine call for an example, with arguments built here."""
    if name == "frame_cantilever_tip_load":
        sec = rectangle_section(width=0.1, height=0.3, poisson_ratio=0.3)
        m = Member(0, 1, section=sec, youngs_modulus=210e9, shear_modulus=G_STEEL, mass_density=7850.0,
                   orientation=(0.0, 1.0, 0.0))
        return solve_frame_3d(np.array([[0.0, 0, 0], [1.5, 0, 0]]), [m], held={0: "clamped"},
                              force={1: (0.0, 0.0, -20000.0)}, stations=11)
    if name == "frame_portal_lateral_load":
        col = i_section(height=0.3, flange_width=0.15, flange_thickness=0.0107, web_thickness=0.0071, poisson_ratio=0.3)
        bm = rectangle_section(width=0.2, height=0.4, poisson_ratio=0.3)
        kw = dict(youngs_modulus=210e9, shear_modulus=G_STEEL, mass_density=7850.0,
                  linear_expansion_coefficient=1.216e-05, orientation=(0.0, 1.0, 0.0))
        nodes = np.array([[0.0, 0, 0], [0, 0, 4], [6, 0, 4], [6, 0, 0]])
        members = [Member(0, 1, section=col, **kw), Member(1, 2, section=bm, **kw), Member(3, 2, section=col, **kw)]
        hinge = ("ux", "uy", "uz", "rx", "rz")
        return solve_frame_3d(nodes, members, held={0: hinge, 3: hinge},
                              force={1: (10000.0, 0.0, 0.0), 2: (10000.0, 0.0, 0.0)}, stations=11)
    n = 32
    sec = rectangle_section(width=0.05, height=0.05, poisson_ratio=0.3)
    if name == "frame_column_buckling":
        ends = [np.array([0.0, 0, 0]), np.array([0.0, 0, 10])]
        nodes = np.array(ends + chain(ends[0], ends[1], n))
        order = [0, *range(2, n + 1), 1]
        members = [Member(order[k], order[k + 1], section=sec, youngs_modulus=210e9, shear_modulus=G_STEEL,
                          orientation=(1.0, 0.0, 0.0)) for k in range(n)]
        return solve_frame_buckling_3d(nodes, members, held={0: ("ux", "uy", "uz", "rz"), 1: ("ux", "uy")},
                                       force={1: (0.0, 0.0, -1000.0)}, mode_count=2, torsional_buckling=True)
    ends = [np.array([0.0, 0, 0]), np.array([10.0, 0, 0])]
    nodes = np.array(ends + chain(ends[0], ends[1], n))
    order = [0, *range(2, n + 1), 1]
    members = [Member(order[k], order[k + 1], section=sec, youngs_modulus=210e9, shear_modulus=G_STEEL,
                      mass_density=7850.0, linear_expansion_coefficient=1.216e-05, orientation=(0.0, 1.0, 0.0))
               for k in range(n)]
    return solve_frame_modes_3d(nodes, members, held={0: ("ux", "uy", "uz", "rx"), 1: ("uy", "uz")}, mode_count=4)


# ----------------------------------------------------------------------------- I1-I3

@pytest.mark.parametrize("name", NAMES)
def test_i1_each_example_equals_the_direct_engine_call(results, name):
    assert _sha(_solved(results[name].solved)) == _sha(_solved(direct(name)))


@pytest.mark.parametrize("name", NAMES)
def test_i1_saved_fields_are_the_engine_arrays(results, name, tmp_path):
    r = results[name]
    out = r.save(tmp_path / name)
    with np.load(Path(out) / "fields.npz") as saved:
        for key, value in r.arrays().items():
            assert np.array_equal(saved[key], value), key
    summary = json.loads((Path(out) / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == r.result_format and summary["field_layout"] == "frame3d-member-v1"


def _frame(nodes, members, length_unit="m", subdivision=None, sections=None, materials=None, **entry):
    block = {"version": 1, "length_unit": length_unit, "nodes": nodes,
             "sections": sections or {"bar": {"shape": "rectangle", "width": "100 mm", "height": "300 mm"}},
             "members": members}
    if subdivision is not None:
        block["subdivision_count"] = subdivision
    return {"openphysics": "0.3", "name": "frame_gate", "geometry": {"frame": block},
            "materials": materials if materials is not None else {
                "steel": {"youngs_modulus": "210 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3",
                          "linear_expansion_coefficient": "1.216e-5 1/K"}},
            "physics": {"frame": {"type": "mechanics.frame3d", **entry}}}


def _member(start, end, orientation=(0, 1, 0), **kw):
    return {"start": start, "end": end, "section": kw.pop("section", "bar"), "material": kw.pop("material", "steel"),
            "orientation": list(orientation), **kw}


def test_i1b_a_local_line_load_equals_the_engines_local_call():
    data = _frame({"a": [0, 0, 0], "b": [3, 1, 2]}, {"m": _member("a", "b", (0, 0, 1))},
                  held={"a": ["clamped"]},
                  member_loads=[{"member": "m", "line_force_density": ["1 kN/m", "-4 kN/m", "2.5 kN/m"],
                                 "axes": "local"}])
    r = _run(data)
    sec = rectangle_section(width=0.1, height=0.3, poisson_ratio=0.3)
    m = Member(0, 1, section=sec, youngs_modulus=210e9, shear_modulus=G_STEEL, mass_density=7850.0,
               linear_expansion_coefficient=1.216e-05, orientation=(0.0, 0.0, 1.0))
    ref = solve_frame_3d(np.array([[0.0, 0, 0], [3, 1, 2]]), [m], held={0: "clamped"},
                         line_force_density={0: (1000.0, -4000.0, 2500.0)}, line_force_axes="local")
    for key, value in _relative_difference(r.solved, ref).items():
        assert value <= 1e-12, (key, value)
    assert np.array_equal(member_axes(r.model.nodes, r.model.members), r.solved.frame)


def _portal_in(unit):
    """The portal example in mm, kN and GPa with a local material of physmat's numbers and a beam line load."""
    data = _load("frame_portal_lateral_load")
    block = data["geometry"]["frame"]
    if unit == "mm":
        block["length_unit"] = "mm"
        block["nodes"] = {k: [v * 1000 for v in xyz] for k, xyz in block["nodes"].items()}
        block["sections"]["column"] = {"shape": "i", "height": "0.3 m", "flange_width": "0.15 m",
                                       "flange_thickness": "0.0107 m", "web_thickness": "0.0071 m"}
        block["sections"]["beam"] = {"shape": "rectangle", "width": "0.2 m", "height": "0.4 m"}
    data["materials"] = {"steel": {"youngs_modulus": "210 GPa" if unit == "mm" else "210000000000 Pa",
                                   "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"}}
    for rec in block["members"].values():
        rec["material"] = "steel"
    p = data["physics"]["frame"]
    p["nodal_loads"] = [{"node": n, "force": ["10 kN", "0 kN", "0 kN"] if unit == "mm" else ["10000 N", "0 N", "0 N"]}
                        for n in ("B", "C")]
    p["nodal_loads"][0]["moment"] = ["0 kN m", "2 kN m", "0 kN m"] if unit == "mm" else ["0 N m", "2000 N m", "0 N m"]
    p["member_loads"] = [{"member": "top",
                          "line_force_density": ["0 kN/m", "0 kN/m", "-5 kN/m"] if unit == "mm"
                          else ["0 N/m", "0 N/m", "-5000 N/m"]}]
    return data


def test_i2_the_same_frame_in_mm_kn_and_gpa():
    a, b = _run(_portal_in("mm")), _run(_portal_in("m"))
    for key, value in _relative_difference(a.solved, b.solved).items():
        assert value <= 1e-12, (key, value)


def test_i3_the_library_steel_equals_a_local_record_of_its_numbers(results):
    data = _load("frame_portal_lateral_load")
    data["materials"] = {"steel": {"youngs_modulus": "210 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3",
                                   "linear_expansion_coefficient": "1.216e-5 1/K"}}
    for rec in data["geometry"]["frame"]["members"].values():
        rec["material"] = "steel"
    assert _sha(_solved(_run(data).solved)) == _sha(_solved(results["frame_portal_lateral_load"].solved))


# ----------------------------------------------------------------------------- E1-E6

def _cantilever(plane, parts):
    load = ["0 kN", "-20 kN", "0 kN"] if plane == "y" else ["0 kN", "0 kN", "-20 kN"]
    return _frame({"root": [0, 0, 0], "tip": [1.5, 0, 0]}, {"m": _member("root", "tip", subdivision_count=parts)},
                  held={"root": ["clamped"]}, nodal_loads=[{"node": "tip", "force": load}])


@pytest.mark.parametrize("parts", (1, 4))
@pytest.mark.parametrize("plane", ("y", "z"))
def test_e1_cantilever_tip_load(plane, parts):
    r = _run(_cantilever(plane, parts))
    sec = rectangle_section(width=0.1, height=0.3, poisson_ratio=0.3)
    comp = 1 if plane == "y" else 2
    i_ = sec.second_moment_of_area[1] if plane == "y" else sec.second_moment_of_area[0]
    k = sec.shear_correction_factor[0] if plane == "y" else sec.shear_correction_factor[1]
    p, length, e = 20000.0, 1.5, 210e9
    tip = r.model.node_index["tip"]
    delta = p * length ** 3 / (3 * e * i_) + p * length / (k * G_STEEL * sec.cross_section_area)
    assert abs(-r.solved.displacement[tip, comp] / delta - 1) <= 1e-10
    rot = r.solved.rotation[tip, 2 if plane == "y" else 1]
    assert abs(abs(rot) / (p * length ** 2 / (2 * e * i_)) - 1) <= 1e-10
    s = r.summary()
    start = s["end_forces"]["m"]["start"]
    moment = start["bending_moment_z" if plane == "y" else "bending_moment_y"]["value"]
    assert abs(abs(moment) / (p * length) - 1) <= 1e-10
    reaction = s["reactions"]["root"]["force"]["values"][comp]
    assert abs(reaction / p - 1) <= 1e-10


def test_e2_the_portal_against_statics_and_the_sway_integral(results):
    r = results["frame_portal_lateral_load"]
    s, m = r.solved, r.model
    h_load, h, span = 20000.0, 4.0, 6.0
    a, d, b, c = (m.node_index[n] for n in "ADBC")
    tol = 1e-10
    assert abs(s.reaction_force[a, 0] / (-h_load / 2) - 1) <= tol and abs(s.reaction_force[d, 0] / (-h_load / 2) - 1) <= tol
    assert abs(s.reaction_force[a, 2] / (-h_load * h / span) - 1) <= tol
    assert abs(s.reaction_force[d, 2] / (h_load * h / span) - 1) <= tol
    corner = h_load * h / 2
    for i, station in ((0, -1), (1, 0), (1, -1), (2, -1)):
        assert abs(abs(s.bending_moment[i, station, 0]) / corner - 1) <= tol
    for i in (0, 2):
        assert abs(s.bending_moment[i, 0, 0]) <= tol * corner
    assert np.max(np.abs(s.normal_force[1])) <= tol * h_load
    col = i_section(height=0.3, flange_width=0.15, flange_thickness=0.0107, web_thickness=0.0071, poisson_ratio=0.3)
    bm = rectangle_section(width=0.2, height=0.4, poisson_ratio=0.3)
    e = 210e9

    def terms(sec, length, m_sq, n_sq, v_sq):
        return (m_sq / (e * sec.second_moment_of_area[0]) + n_sq * length / (e * sec.cross_section_area)
                + v_sq * length / (sec.shear_correction_factor[1] * G_STEEL * sec.cross_section_area))

    work = 2 * terms(col, h, (h_load / 2) ** 2 * h ** 3 / 3, (h_load * h / span) ** 2, (h_load / 2) ** 2) \
        + terms(bm, span, (h_load * h / 2) ** 2 * span / 3, 0.0, (h_load * h / span) ** 2)
    sway = work / h_load
    assert abs(s.displacement[b, 0] / sway - 1) <= tol and abs(s.displacement[c, 0] / sway - 1) <= tol


def test_e3_self_weight_of_a_cantilever():
    data = _frame({"root": [0, 0, 0], "tip": [1.0, 0, 0]}, {"m": _member("root", "tip")},
                  sections={"bar": {"shape": "rectangle", "width": "200 mm", "height": "200 mm"}},
                  held={"root": ["clamped"]}, gravitational_acceleration=["0 m/s^2", "0 m/s^2", "-9.81 m/s^2"])
    r = _run(data)
    sec = rectangle_section(width=0.2, height=0.2, poisson_ratio=0.3)
    w = 7850.0 * sec.cross_section_area * 9.81
    delta = w / (8 * 210e9 * sec.second_moment_of_area[0]) + w / (2 * sec.shear_correction_factor[1] * G_STEEL
                                                                  * sec.cross_section_area)
    assert abs(-r.solved.displacement[1, 2] / delta - 1) <= 1e-10


def _mixed():
    """Nodal forces and moments, a local and a global line load and gravity on an inclined beam, and a truss bar
    under gravity (its weight lumped at its ends)."""
    return _frame({"a": [0, 0, 0], "b": [0, 0, 3], "c": [4, 1, 3], "d": [4, 1, 0]},
                  {"col": _member("a", "b", (1, 0, 0)), "beam": _member("b", "c", (0, 0, 1)),
                   "brace": {"start": "a", "end": "c", "section": "bar", "material": "steel", "kind": "truss"},
                   "leg": _member("d", "c", (1, 0, 0))},
                  held={"a": ["clamped"], "d": ["pinned"]},
                  nodal_loads=[{"node": "b", "force": ["3 kN", "-1 kN", "0 kN"], "moment": ["0 kN m", "2 kN m", "0 kN m"]}],
                  member_loads=[{"member": "beam", "line_force_density": ["0 kN/m", "1 kN/m", "-2 kN/m"], "axes": "local"},
                                {"member": "beam", "line_force_density": ["0.5 kN/m", "0 kN/m", "0 kN/m"]}],
                  gravitational_acceleration=["0 m/s^2", "0 m/s^2", "-9.81 m/s^2"])


@pytest.mark.parametrize("name", ("frame_cantilever_tip_load", "frame_portal_lateral_load", "mixed"))
def test_e4_equilibrium_residual(results, name):
    r = _run(_mixed()) if name == "mixed" else results[name]
    s = r.summary()
    assert s["equilibrium_residual"]["force"] <= 1e-10 and s["equilibrium_residual"]["moment"] <= 1e-10
    if name == "mixed":                    # the truss bar's weight is lumped at its ends: half at c (no nodal load)
        brace = r.model.members[r.model.elements_of["brace"][0]]
        assert brace.kind == "truss"
        length = float(np.linalg.norm(r.model.nodes[brace.end] - r.model.nodes[brace.start]))
        half = 7850.0 * brace.section.cross_section_area * -9.81 * length / 2.0
        c = r.model.node_index["c"]
        assert r.solved.applied_force[c, 2] == half and r.solved.applied_force[c, 0] == 0.0


def test_e5_engesser_column(results):
    r = results["frame_column_buckling"]
    sec = rectangle_section(width=0.05, height=0.05, poisson_ratio=0.3)
    i_, length, e = sec.second_moment_of_area[0], 10.0, 210e9
    p_e = math.pi ** 2 * e * i_ / length ** 2
    engesser = p_e / (1 + p_e / (sec.shear_correction_factor[0] * G_STEEL * sec.cross_section_area))
    lam = r.solved.load_factor
    assert abs(lam[0] * 1000.0 / engesser - 1) <= 1e-5
    assert abs(lam[1] / lam[0] - 1) <= 1e-10


def test_e6_beam_frequencies_with_library_steel(results):
    r = results["frame_beam_modes"]
    sec = rectangle_section(width=0.05, height=0.05, poisson_ratio=0.3)
    ref = frequencies(youngs_modulus=210e9, shear_modulus=G_STEEL, second_moment_of_area=sec.second_moment_of_area[0],
                      cross_section_area=sec.cross_section_area, shear_correction_factor=sec.shear_correction_factor[0],
                      mass_density=7850.0, length=10.0, kind="pinned-pinned", mode_count=2)
    f = r.solved.frequency
    assert abs(f[0] / ref[0] - 1) <= 1e-5 and abs(f[2] / ref[1] - 1) <= 1e-5


# ----------------------------------------------------------------------------- D1, D4 through documents

def _simply_supported(**entry):
    return _frame({"a": [0, 0, 0], "b": [2, 0, 0]}, {"m": _member("a", "b")},
                  held={"a": ["ux", "uy", "uz", "rx"], "b": ["uy", "uz"]},
                  member_loads=[{"member": "m", "line_force_density": ["0 kN/m", "0 kN/m", "-30 kN/m"]}], **entry)


def test_d1_the_largest_displacement_is_inside_the_member():
    s = _run(_simply_supported()).summary()
    sec = rectangle_section(width=0.1, height=0.3, poisson_ratio=0.3)
    w, length = 30000.0, 2.0
    exact = 5 * w * length ** 4 / (384 * 210e9 * sec.second_moment_of_area[0]) \
        + w * length ** 2 / (8 * sec.shear_correction_factor[1] * G_STEEL * sec.cross_section_area)
    peak = s["maximum_displacement"]
    assert abs(peak["value"] / exact - 1) <= 1e-10
    assert peak["at"]["member"] == "m" and abs(peak["at"]["position"] - 1.0) <= 1e-12


def test_d4_the_summarys_largest_stress_is_exact_between_stations():
    s = _run(_simply_supported(station_count=4)).summary()
    sec = rectangle_section(width=0.1, height=0.3, poisson_ratio=0.3)
    exact = (30000.0 * 2.0 ** 2 / 8) * 0.15 / sec.second_moment_of_area[0]
    got = s["maximum_normal_stress"]["m"]
    assert abs(abs(got["value"]["value"]) / exact - 1) <= 1e-12 and abs(got["position"]["value"] - 1.0) <= 1e-12


# ----------------------------------------------------------------------------- R: refusals

def _cant(**change):
    data = _cantilever("z", 1)
    for path, value in change.items():
        target = data
        keys = path.split("/")
        for k in keys[:-1]:
            target = target[int(k)] if isinstance(target, list) else target[k]
        if value is None:
            del target[keys[-1]]
        else:
            target[keys[-1]] = value
    return data


REFUSALS = [
    ("an unknown node in a member", {"geometry/frame/members/m/end": "tips"}, "E-SELECTION-UNKNOWN",
     "geometry.frame.members.m.end", "did you mean tip"),
    ("an unknown section", {"geometry/frame/members/m/section": "beam"}, "E-SELECTION-UNKNOWN",
     "geometry.frame.members.m.section", "section"),
    ("an unknown held node", {"physics/frame/held": {"rot": ["clamped"]}}, "E-SELECTION-UNKNOWN",
     "physics.frame.held.rot", "did you mean root"),
    ("an unknown loaded node", {"physics/frame/nodal_loads": [{"node": "top", "force": ["1 N", "0 N", "0 N"]}]},
     "E-SELECTION-UNKNOWN", "physics.frame.nodal_loads[0].node", "node"),
    ("an unknown loaded member",
     {"physics/frame/member_loads": [{"member": "n", "line_force_density": ["0 N/m", "0 N/m", "-1 N/m"]}]},
     "E-SELECTION-UNKNOWN", "physics.frame.member_loads[0].member", "member"),
    ("an unknown material", {"geometry/frame/members/m/material": "iron"}, "E-MATERIAL-UNKNOWN",
     "geometry.frame.members.m.material", "iron"),
    ("a key of another section shape",
     {"geometry/frame/sections/bar": {"shape": "rectangle", "width": "1 cm", "height": "2 cm", "radius": "1 cm"}},
     "E-KEY-UNKNOWN", "geometry.frame.sections.bar.radius", "circle"),
    ("a missing section key", {"geometry/frame/sections/bar": {"shape": "circle"}}, "E-KEY-MISSING",
     "geometry.frame.sections.bar.radius", "needs radius"),
    ("two nodes at one position", {"geometry/frame/nodes/tip": [0, 0, 0]}, "E-DOMAIN", "geometry.frame.nodes.tip",
     "same position"),
    ("a node no member uses", {"geometry/frame/nodes/extra": [0, 5, 0]}, "E-CONTRACT", "geometry.frame.nodes.extra",
     "belongs to no member"),
    ("orientation on a truss bar", {"geometry/frame/members/m/kind": "truss"}, "E-CONTRACT",
     "geometry.frame.members.m.orientation", "truss"),
    ("a mesh block", {"mesh": {"subdivision_count": [4, 4]}}, "E-CONTRACT", "mesh", "subdivision_count"),
    ("no E", {"materials/steel": {"poisson_ratio": 0.3}}, "E-PROPERTY-MISSING", "geometry.frame.members.m.material",
     "youngs_modulus"),
    ("gravity without density", {"materials/steel": {"youngs_modulus": "210 GPa", "poisson_ratio": 0.3},
                                 "physics/frame/gravitational_acceleration": ["0 m/s^2", "0 m/s^2", "-9.81 m/s^2"]},
     "E-PROPERTY-MISSING", "geometry.frame.members.m.material", "mass_density"),
    ("two loads on one node",
     {"physics/frame/nodal_loads": [{"node": "tip", "force": ["1 N", "0 N", "0 N"]},
                                    {"node": "tip", "force": ["1 N", "0 N", "0 N"]}]},
     "E-CONTRACT", "physics.frame.nodal_loads[1].node", "sum"),
    ("mode_count on a static document", {"physics/frame/mode_count": 3}, "E-CONTRACT", "physics.frame.mode_count",
     "static"),
]


@pytest.mark.parametrize("case", REFUSALS, ids=[c[0] for c in REFUSALS])
def test_r_refusals_name_the_path(case):
    _, change, code, path, words = case
    err = _refusal(lambda: _run(_cant(**change)))
    d = [x for x in err.diagnostics if x.severity == "error"][0]
    assert (d.code, d.path) == (code, path), (d.code, d.path, d.message)
    assert words in d.message, d.message


def test_r_a_frame_block_under_another_type_is_refused():
    data = _cantilever("z", 1)
    data["physics"]["frame"] = {"type": "mechanics.elasticity2d"}
    err = _refusal(lambda: Document.from_dict(data))
    d = [x for x in err.diagnostics if x.severity == "error"][0]
    assert d.code == "E-CONTRACT" and d.path == "geometry.frame" and "mechanics.frame3d" in d.message


def test_r_modes_take_no_loads_and_buckling_needs_one():
    data = _cantilever("z", 1)
    data["geometry"]["frame"]["subdivision_count"] = 4
    data["physics"]["frame"]["type"] = "mechanics.frame_modes3d"
    data["physics"]["frame"]["mode_count"] = 2
    err = _refusal(lambda: _run(data))
    assert [x for x in err.diagnostics if x.severity == "error"][0].path == "physics.frame.nodal_loads"
    data["physics"]["frame"]["type"] = "mechanics.frame_buckling3d"
    del data["physics"]["frame"]["nodal_loads"]
    err = _refusal(lambda: _run(data))
    d = [x for x in err.diagnostics if x.severity == "error"][0]
    assert (d.code, d.path) == ("E-KEY-MISSING", "physics.frame")
    del data["geometry"]["frame"]["subdivision_count"]
    data["physics"]["frame"]["nodal_loads"] = [{"node": "tip", "force": ["-1 kN", "0 kN", "0 kN"]}]
    err = _refusal(lambda: _run(data))
    d = [x for x in err.diagnostics if x.severity == "error"][0]
    assert (d.code, d.path) == ("E-KEY-MISSING", "geometry.frame.subdivision_count")


def test_a_released_member_split_into_parts_gives_the_one_part_result():
    """A propped cantilever with a hinge (ry released) at the end of its first member: four parts per member give
    the one-part nodal values (the element is nodally exact) and a zero moment at the hinge."""
    def doc(parts):
        return _frame({"a": [0, 0, 0], "b": [2, 0, 0], "c": [3.5, 0, 0]},
                      {"m1": _member("a", "b", released={"end": ["ry"]}), "m2": _member("b", "c")},
                      subdivision=parts, held={"a": ["clamped"], "c": ["ux", "uy", "uz", "rx"]},
                      nodal_loads=[{"node": "b", "force": ["0 kN", "0 kN", "-10 kN"]}],
                      member_loads=[{"member": "m2", "line_force_density": ["0 kN/m", "0 kN/m", "-4 kN/m"]}])
    one, four = _run(doc(1)), _run(doc(4))
    for name in ("a", "b", "c"):
        i, j = one.model.node_index[name], four.model.node_index[name]
        assert np.max(np.abs(one.solved.displacement[i] - four.solved.displacement[j])) <= 1e-10 * np.max(
            np.abs(one.solved.displacement))
    hinge = four.summary()["end_forces"]["m1"]["end"]["bending_moment_y"]["value"]
    assert abs(hinge) <= 1e-9 * 1e4
    first = four.model.members[four.model.elements_of["m1"][0]]
    last = four.model.members[four.model.elements_of["m1"][-1]]
    assert first.released == () and last.released == (("ry", "end"),)


ENGINE_REFUSALS = [
    ("an orientation parallel to the member", {"geometry/frame/members/m/orientation": [2, 0, 0]},
     "geometry.frame.members.m", "member 0 (m)", "parallel"),
    ("a mechanism", {"physics/frame/held": {"root": ["pinned"]}}, "physics.frame", "node 1 (tip)", "mechanism"),
    ("rx released at both ends", {"geometry/frame/members/m/released": {"start": ["rx"], "end": ["rx"]}},
     "geometry.frame.members.m", "member 0 (m)", "twist"),
    ("a beam without orientation", {"geometry/frame/members/m/orientation": None}, "geometry.frame.members.m",
     "member 0 (m)", "orientation"),
]


@pytest.mark.parametrize("case", ENGINE_REFUSALS, ids=[c[0] for c in ENGINE_REFUSALS])
def test_r_engine_refusals_keep_the_reason_and_name_the_document_path(case):
    _, change, path, names, words = case
    err = _refusal(lambda: _run(_cant(**change)))
    d = [x for x in err.diagnostics if x.severity == "error"][0]
    assert (d.code, d.path) == ("E-CONTRACT", path), (d.path, d.message)
    assert names in d.message and words in d.message and "refused the document" in d.message, d.message


def test_r_an_engine_refusal_names_the_right_member_of_several():
    data = _load("frame_portal_lateral_load")
    data["geometry"]["frame"]["members"]["top"]["orientation"] = [1, 0, 0]
    err = _refusal(lambda: _run(data))
    d = [x for x in err.diagnostics if x.severity == "error"][0]
    assert d.path == "geometry.frame.members.top" and "member 1 (top)" in d.message, d.message


def test_r_engine_refusals_of_a_truss_and_of_buckling():
    data = _cant(**{"geometry/frame/members/m/kind": "truss", "geometry/frame/members/m/orientation": None,
                    "physics/frame/held": {"root": ["pinned"], "tip": ["uy", "uz"]},
                    "physics/frame/nodal_loads": [{"node": "tip", "moment": ["0 N m", "1 N m", "0 N m"]}]})
    err = _refusal(lambda: _run(data))
    d = [x for x in err.diagnostics if x.severity == "error"][0]
    assert d.path == "geometry.frame.nodes.tip" and "node 1 (tip)" in d.message and "truss" in d.message
    data = _cant(**{"geometry/frame/members/m/kind": "truss", "geometry/frame/members/m/orientation": None,
                    "physics/frame/held": {"root": ["pinned"], "tip": ["uy", "uz"]},
                    "physics/frame/nodal_loads": None,
                    "physics/frame/member_loads": [{"member": "m",
                                                    "line_force_density": ["0 N/m", "0 N/m", "-1 N/m"]}]})
    err = _refusal(lambda: _run(data))
    d = [x for x in err.diagnostics if x.severity == "error"][0]
    assert d.path == "geometry.frame.members.m" and "transverse" in d.message
    data = _cant(**{"physics/frame/type": "mechanics.frame_buckling3d", "physics/frame/mode_count": 1,
                    "physics/frame/nodal_loads": [{"node": "tip", "force": ["1 kN", "0 kN", "0 kN"]}]})
    data["geometry"]["frame"]["subdivision_count"] = 4
    err = _refusal(lambda: _run(data))
    d = [x for x in err.diagnostics if x.severity == "error"][0]
    assert d.path == "physics.frame" and "nothing to buckle" in d.message


# ----------------------------------------------------------------------------- R2: a node on a member

def _t_joint(joined, offset=0.0):
    nodes = {"a": [0, 0, 0], "b": [2, 0, 0], "c": [1, offset, 0], "d": [1, 1, 0]}
    members = {"m": _member("a", "b", (0, 0, 1)), "stem": _member("c", "d", (0, 0, 1))}
    if joined:
        members = {"m1": _member("a", "c", (0, 0, 1)), "m2": _member("c", "b", (0, 0, 1)),
                   "stem": _member("c", "d", (0, 0, 1))}
    return _frame(nodes, members, held={"a": ["clamped"], "b": ["clamped"], "d": ["clamped"]},
                  nodal_loads=[{"node": "c", "force": ["0 kN", "-1 kN", "0 kN"]}])


def _warnings(data):
    return [d for d in Document.from_dict(data).diagnostics if d.code == "W-NODE-ON-MEMBER"]


def test_r2_a_node_drawn_on_a_member_it_does_not_join():
    found = _warnings(_t_joint(False))
    assert len(found) == 1 and found[0].path == "geometry.frame.nodes.c"
    assert "node c lies on member m" in found[0].message
    assert _run(_t_joint(False)).solved is not None                # reported, not refused
    assert _warnings(_t_joint(True)) == []
    assert len(_warnings(_t_joint(False, offset=2e-6))) == 1          # a rounded coordinate: far within the section
    assert _warnings(_t_joint(False, offset=2e-2)) == []              # a fifth of the section's width off it
