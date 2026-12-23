# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.charged_particles3d``: charged particles followed through a 3d component from a document.

The physics of the trace is galerkin's (``tests/galerkin/test_particle_tracing*.py``); these are checks of the
document route. Registered before the implementation, never loosened:

- D1: every array of a document's result equals, bit for bit, a direct engine call whose arguments this file
  writes itself.
- D2: the solved field equals, bit for bit, the result of the field's own document (``em.electrostatics3d``).
- D3: closed forms: flight time between plates (1e-6), cyclotron radius (1e-10).
- D5: a document written in mm, um or m gives the same result: 1e-12 in uniform fields, 1e-9 in a solved one.
- D6: the arrival table equals a recount from the saved arrays, and the counts add up to the particles.
- D7, D15: each refusal by code and path; the size limits before any mesh is built.
- D8: save, read back, the command line.
- D9: each warning of the engine is one diagnostic, in the summary and the log.
- D10: a flipped potential or a renamed wall changes the result.
- D14: particles that arrive nowhere are counted by status, and a boundary nobody reached has null statistics.
"""

import copy
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from galerkin.electrostatics3d import solve_electrostatics_3d
from galerkin.particle_tracing import trace_charged_particles_3d
from simcase import Document, DocumentError, run
from simcase import thermal3d, tracing3d

try:
    from meshloom import kernel_available
except ImportError:
    def kernel_available():
        return False
needs_meshloom = pytest.mark.skipif(not kernel_available(), reason="meshloom's compiled kernel is not built here")

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
E_CHARGE, E_MASS, P_MASS = 1.602176634e-19, 9.1093837139e-31, 1.67262192595e-27
XYZ = ("0 m/s", "0 m/s", "0 m/s")


def shipped(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def solve(tree):
    return run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


def entry(tree):
    return next(iter(tree["physics"].values()))


def grid(origin, first, second, n, m):
    o, a, b = (np.array(v, dtype=float) for v in (origin, first, second))
    return np.array([o + a * i / (n - 1) + b * j / (m - 1) for i in range(n) for j in range(m)])


def same_paths(result, direct):
    """D1 for a particle result: every traced array has the bits of the direct call's."""
    a = result.arrays()
    for name, expected in (("time", direct.time), ("position", direct.position),
                           ("velocity", direct.velocity), ("end_time", direct.end_time),
                           ("reflection_count", direct.reflection_count),
                           ("final_tetrahedron", direct.final_tetrahedron)):
        assert np.array_equal(a[name], expected), name
    assert [result.statuses[i] for i in a["final_status"]] == direct.status.tolist()
    walls = [result.boundary_names[i] if i >= 0 else "" for i in a["arrival_boundary"]]
    assert [result.tag_of.get(w, w) for w in walls] == direct.wall_tag.tolist()


def recount(result):
    """D6: the arrival table, counted again from the arrays alone."""
    a, s = result.arrays(), result.summary()
    status = np.array(s["statuses"])[a["final_status"]]
    speed = np.linalg.norm(a["velocity"][-1], axis=1)
    assert sum(s["count_by_status"].values()) == s["particles"] == len(status)
    assert s["count_by_status"] == {k: int(np.sum(status == k)) for k in s["statuses"]}
    assert s["count_not_arrived"] == int(np.sum(~np.isin(status, ("stopped", "escaped"))))
    total = 0
    for i, name in enumerate(s["boundary_names"]):
        here, row = a["arrival_boundary"] == i, s["arrivals"][name]
        total += int(here.sum())
        assert [row["stopped"], row["escaped"]] == [int(np.sum(here & (status == k))) for k in ("stopped", "escaped")]
        for key, values in (("arrival_time", a["end_time"][here]), ("arrival_speed", speed[here])):
            if not here.any():
                assert row[key] is None
            else:
                assert [row[key][k]["value"] for k in ("minimum", "mean", "maximum")] \
                    == [values.min(), values.mean(), values.max()]
    assert total + s["count_not_arrived"] == s["particles"]
    return s


# ---------------------------------------------------------------------------------- charged particles

def box(unit="mm", scale=1, layers=("vacuum",)):
    """A 10 x 10 x 10 mm component of equal slab layers, its numbers written in ``unit`` (``scale`` per mm)."""
    side, h = 10 * scale, 10 * scale / len(layers)
    return {"version": 1, "components": {"gap": {
        "dimension": "3d", "length_unit": unit,
        "domain": {"xmin": 0, "xmax": side, "ymin": 0, "ymax": side, "zmin": 0, "zmax": side},
        "background": {"material": None},
        "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
            {"name": n, "thickness": h, "material": "physmat:vacuum"} for n in layers]}]}}}


def charged(times=(0.0, 1.0, 2.0, 4.0), **physics):
    """Two releases (electrons at two points, slower protons from one) in the 10 mm box."""
    return {"openphysics": "0.3", "name": "case", "geometry": box(), "physics": {"beam": {
        "type": "em.charged_particles3d",
        "releases": {"electrons": {"position": [["2 mm", "5 mm", "1 mm"], ["7 mm", "5 mm", "2 mm"]],
                                   "initial_velocity": ["1e6 m/s", "0 m/s", "2e6 m/s"],
                                   "particle_charge": "-1.602176634e-19 C", "particle_mass": "9.1093837139e-31 kg"},
                     "protons": {"position": [["5 mm", "5 mm", "5 mm"]],
                                 "initial_velocity": ["0 m/s", "3e5 m/s", "0 m/s"],
                                 "particle_charge": "1.602176634e-19 C", "particle_mass": "1.67262192595e-27 kg"}},
        "steps_per_interval": 40, **physics}},
        "mesh": {"element_size": "2.5 mm"},
        "study": {"type": "transient", "time": {"unit": "ns", "values": list(times)}}}


RELEASED = {"position": np.array([[2e-3, 5e-3, 1e-3], [7e-3, 5e-3, 2e-3], [5e-3, 5e-3, 5e-3]]),
            "initial_velocity": np.array([[1e6, 0, 2e6], [1e6, 0, 2e6], [0, 3e5, 0]]),
            "particle_charge": np.array([-E_CHARGE, -E_CHARGE, E_CHARGE]),
            "particle_mass": np.array([E_MASS, E_MASS, P_MASS]),
            "time": np.array([0, 1e-9, 2e-9, 4e-9]), "steps_per_interval": 40}


def potential_field(mesh, volts):
    """The element field of the plates, from a direct solve on ``mesh``."""
    return solve_electrostatics_3d(mesh, relative_permittivity=1.0, conductors={
        tag: (np.unique(mesh.tagged_faces[tag]), v) for tag, v in volts.items()})


def test_electron_gap_bits_field_and_flight_time():
    """D1, D2, D3 (flight time from rest: s = a t^2 / 2), D6."""
    tree = shipped("tracing_electron_gap")
    result = solve(tree)
    field = potential_field(result.mesh, {"z0": 0.0, "z1": 100.0})
    direct = trace_charged_particles_3d(
        result.mesh, position=grid([2e-3, 2e-3, 1e-6], [6e-3, 0, 0], [0, 6e-3, 0], 4, 4), initial_velocity=(0, 0, 0),
        particle_charge=-E_CHARGE, particle_mass=E_MASS, time=[0, 1e-9, 2e-9, 3e-9, 4e-9, 5e-9], steps_per_interval=400,
        electric_field=field.electric_field, wall_actions={"z1": "stop"})
    same_paths(result, direct)

    own = copy.deepcopy(tree)
    own["physics"] = {"field": {"type": "em.electrostatics3d",
                                "prescribed_electric_potential": entry(tree)["prescribed_electric_potential"]}}
    own["study"] = {"type": "single"}
    own = solve(own).arrays()
    for name in ("node_coordinates", "tetrahedra", "electric_potential", "electric_field"):
        assert np.array_equal(result.arrays()[name], own[name]), name
    assert np.array_equal(own["electric_field"], field.electric_field)

    flight = np.sqrt(2 * (10e-3 - 1e-6) / (E_CHARGE * 1e4 / E_MASS))
    s = recount(result)
    assert s["arrivals"]["z1"]["stopped"] == 16
    assert np.abs(result.arrays()["end_time"] / flight - 1).max() < 1e-6


def test_proton_cyclotron_bits_and_radius():
    """D1 and D3 (r = m v / (q B))."""
    result = solve(shipped("tracing_proton_cyclotron"))
    direct = trace_charged_particles_3d(
        result.mesh, position=[[20e-3, 30e-3, 5e-3]], initial_velocity=(1e5, 0, 0), particle_charge=E_CHARGE,
        particle_mass=P_MASS, time=[float(f"{50 * k}e-9") for k in range(41)], steps_per_interval=20,
        magnetic_flux_density=(0, 0, 0.1))
    same_paths(result, direct)
    radius = P_MASS * 1e5 / (E_CHARGE * 0.1)
    centre = np.array([20e-3, 30e-3 - radius])
    distance = np.linalg.norm(result.arrays()["position"][:, 0, :2] - centre, axis=1)
    assert np.abs(distance / radius - 1).max() < 1e-10
    s = recount(result)
    assert s["count_by_status"]["completed"] == 1 and s["solved_field"] is None


@pytest.mark.parametrize("physics, engine", [
    ({}, {}),
    ({"electric_field": ["0 V/m", "1 kV/cm", "2e4 V/m"]}, {"electric_field": (0, 1e5, 2e4)}),
    ({"electric_field": ["0 V/m", "0 V/m", "2e4 V/m"], "magnetic_flux_density": ["2 mT", "0 T", "0 T"],
      "wall_actions": {"z0": "reflect", "left": "stop"}},
     {"electric_field": (0, 0, 2e4), "magnetic_flux_density": (2e-3, 0, 0),
      "wall_actions": {"z0": "reflect", "left": "stop"}}),
], ids=["straight", "electric", "crossed-and-walls"])
def test_uniform_fields_bits(physics, engine):
    """D1 and D6 for two releases without a solve."""
    result = solve(charged(**physics))
    same_paths(result, trace_charged_particles_3d(result.mesh, **RELEASED, **engine))
    s = recount(result)
    assert s["releases"] == {"electrons": 2, "protons": 1}
    assert result.arrays()["release_index"].tolist() == [0, 0, 1]


def test_solved_and_magnetic_field_bits():
    """D1 with a solved electric and a uniform magnetic field, potentials on the sides, across two regions."""
    tree = charged(prescribed_electric_potential={"left": "0 V", "right": "300 V"},
                   magnetic_flux_density=["0 T", "1 mT", "0 T"])
    tree["geometry"] = box(layers=("lower", "upper"))
    result = solve(tree)
    field = potential_field(result.mesh, {"left": 0.0, "right": 300.0}).electric_field
    same_paths(result, trace_charged_particles_3d(result.mesh, **RELEASED, electric_field=field,
                                                  magnetic_flux_density=(0, 1e-3, 0)))
    recount(result)


def sphere_tree():
    tree = charged(prescribed_electric_potential={"ball": "200 V", "room": "0 V"},
                   wall_actions={"ball": "stop"})
    tree["geometry"] = {"version": 1, "components": {"cell": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": -10, "xmax": 10, "ymin": -10, "ymax": 10, "zmin": -10, "zmax": 10},
        "background": {"material": None},
        "features": [{"name": "room", "type": "sphere", "cx": 0, "cy": 0, "cz": 0, "r": 8,
                      "material": "physmat:vacuum"},
                     {"name": "ball", "type": "sphere", "cx": 0, "cy": 0, "cz": 0, "r": 3, "material": None}]}}}
    entry(tree)["releases"] = {"ring": {"position": [["6 mm", "0 mm", "0 mm"], ["0 mm", "6 mm", "0 mm"]],
                                        "initial_velocity": list(XYZ), "particle_charge": "-1.602176634e-19 C",
                                        "particle_mass": "9.1093837139e-31 kg"}}
    tree["mesh"]["element_size"] = "2 mm"
    return tree


@needs_meshloom
def test_meshed_electrode_named_by_its_feature():
    """D1 and D2 on the meshloom route: electrons drawn to a ball, named by its feature id."""
    tree = sphere_tree()
    result = solve(tree)
    s = recount(result)
    assert s["arrivals"]["ball"]["stopped"] == 2 and s["mesh_route"] != "extrude"
    own = copy.deepcopy(tree)
    own["physics"] = {"field": {"type": "em.electrostatics3d", "prescribed_electric_potential":
                                entry(tree)["prescribed_electric_potential"]}}
    own["study"] = {"type": "single"}
    field = solve(own).arrays()["electric_field"]
    assert np.array_equal(result.arrays()["electric_field"], field)
    same_paths(result, trace_charged_particles_3d(
        result.mesh, position=[[6e-3, 0, 0], [0, 6e-3, 0]], initial_velocity=(0, 0, 0), particle_charge=-E_CHARGE,
        particle_mass=E_MASS, time=RELEASED["time"], steps_per_interval=40, electric_field=field,
        wall_actions={result.tag_of["ball"]: "stop"}))


@pytest.mark.parametrize("physics, limit", [
    ({"electric_field": ["0 V/m", "0 V/m", "2e4 V/m"], "magnetic_flux_density": ["2 mT", "0 T", "0 T"]}, 1e-12),
    ({"prescribed_electric_potential": {"z0": "0 V", "z1": "200 V"}}, 1e-9)], ids=["uniform", "solved"])
def test_length_units_do_not_matter(physics, limit):
    """D5: the box and the points written in mm, um and m."""
    results = []
    for unit, scale, exponent in (("mm", 1, ""), ("um", 1000, "e3"), ("m", 0.001, "e-3")):
        tree = charged(**physics)
        tree["geometry"] = box(unit, scale)
        tree["mesh"]["element_size"] = f"2.5{exponent} {unit}"
        for release in entry(tree)["releases"].values():
            release["position"] = [[f"{v.split()[0]}{exponent} {unit}" for v in x] for x in release["position"]]
        results.append(solve(tree))
    first = results[0]
    for other in results[1:]:
        assert np.array_equal(first.traced.status, other.traced.status)
        for name in ("position", "velocity", "end_time"):
            a, b = first.arrays()[name], other.arrays()[name]
            assert np.abs(a - b).max() <= limit * np.abs(a).max(), name


def test_a_changed_document_changes_the_result():
    """D10: a flipped potential sends the electrons back, a renamed wall moves them in the table."""
    tree = shipped("tracing_electron_gap")
    entry(tree)["prescribed_electric_potential"] = {"z0": "100 V", "z1": "0 V"}
    s = recount(solve(tree))
    assert s["arrivals"]["z0"]["escaped"] == 16 and s["arrivals"]["z1"]["stopped"] == 0
    tree = shipped("tracing_electron_gap")
    entry(tree)["wall_actions"] = {"z0": "stop"}
    s = recount(solve(tree))
    assert s["arrivals"]["z1"]["stopped"] == 0 and s["arrivals"]["z1"]["escaped"] == 16


def test_particles_that_never_arrive_are_counted_and_engine_warnings_kept(tmp_path):
    """D9 and D14: one particle too fast, one reflected too often in a step, one that just ends in the volume."""
    tree = charged(times=(0.0, 1000.0), electric_field=["0 V/m", "0 V/m", "3e7 V/m"], steps_per_interval=5,
                   wall_actions={"z0": "reflect", "z1": "reflect"})
    entry(tree)["releases"] = {
        "fast": {"position": [["5 mm", "5 mm", "9.999 mm"]], "initial_velocity": list(XYZ),
                 "particle_charge": "-1.602176634e-19 C", "particle_mass": "9.1093837139e-31 kg"},
        "trapped": {"position": [["5 mm", "5 mm", "5 mm"]], "initial_velocity": ["0 m/s", "0 m/s", "2e7 m/s"],
                    "particle_charge": "0 C", "particle_mass": "1 kg"},
        "slow": {"position": [["5 mm", "5 mm", "5 mm"]], "initial_velocity": ["1 m/s", "0 m/s", "0 m/s"],
                 "particle_charge": "0 C", "particle_mass": "1 kg"}}
    result = solve(tree)
    s = recount(result)
    assert s["count_by_status"] == {"completed": 1, "stopped": 0, "escaped": 0, "reflection_limit": 1,
                                    "speed_limit": 1, "lost": 0}
    assert s["count_not_arrived"] == 3
    assert all(row["arrival_time"] is None and row["arrival_speed"] is None for row in s["arrivals"].values())
    found = [d for d in result.doc.diagnostics if d.code == "W-TRACE-LIMITED"]
    assert len(found) == 2 and all(d.path == "physics.beam" for d in found)
    assert "'reflection_limit'" in found[0].message and "'speed_limit'" in found[1].message
    out = result.save(tmp_path / "out")
    kept = [d for d in json.loads((out / "summary.json").read_text(encoding="utf-8"))["diagnostics"]
            if d["code"] == "W-TRACE-LIMITED"]
    assert len(kept) == 2
    assert (out / "log.txt").read_text(encoding="utf-8").count("W-TRACE-LIMITED") == 2


def test_command_line_and_read_back(tmp_path):
    """D8: ``simcase run`` writes the four files; the arrays read back are the run's."""
    out = tmp_path / "out"
    path = EXAMPLES / "tracing_electron_gap.json"
    done = subprocess.run([sys.executable, "-m", "simcase", "run", str(path), "-o", str(out)], capture_output=True,
                          text=True, encoding="utf-8")
    assert done.returncode == 0, done.stderr
    assert "16 stopped" in done.stdout
    assert {p.name for p in out.iterdir()} == {"summary.json", "fields.npz", "model.json", "log.txt"}
    expected = solve(shipped("tracing_electron_gap")).arrays()
    with np.load(out / "fields.npz", allow_pickle=False) as saved:
        assert set(expected) <= set(saved.files)
        assert all(np.array_equal(saved[k], v) for k, v in expected.items())
        assert str(saved["result_format"]) == "em.charged_particles3d-result-v1"
    s = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert s["field_units"]["velocity"] == "m/s" and s["field_time_axes"]["position"] == "time"


def change(path, value):
    """A document edit: ``value`` at a dotted ``path`` of the physics entry (or, from ``/``, of the document); None
    removes the key."""
    def apply(tree):
        *parents, last = path.lstrip("/").split(".")
        node = tree if path.startswith("/") else entry(tree)
        for key in parents:
            node = node.setdefault(key, {})
        if value is None:
            del node[last]
        else:
            node[last] = value
    return apply


E1 = "physics.beam."
CHARGED_REFUSALS = [
    (change("electric_field", ["1 V/m", "0 V/m", "0 V/m"]), "E-CONTRACT", E1 + "electric_field"),
    (change("prescribed_electric_potential", {}), "E-KEY-MISSING", E1 + "prescribed_electric_potential"),
    (change("prescribed_electric_potential.nowhere", "1 V"), "E-SELECTION-UNKNOWN",
     E1 + "prescribed_electric_potential.nowhere"),
    (change("magnetic_flux_density", ["1 T", "0 T"]), "E-VALUE-FORM", E1 + "magnetic_flux_density"),
    (change("magnetic_flux_density", "1 T"), "E-VALUE-FORM", E1 + "magnetic_flux_density"),
    *((change(key, value), "E-CONTRACT", E1 + key) for key, value in (
        ("advection_velocity", ["1 m/s", "0 m/s", "0 m/s"]), ("prescribed_velocity", {}), ("flow_model", "stokes"),
        ("traction", {}), ("drag_law", "stokes"), ("gravitational_acceleration", ["0 m/s^2"] * 3),
        ("capacitance_matrix", {"ground": ["z0"]}), ("relative_permittivity", 2))),
    (change("releases", {}), "E-KEY-MISSING", E1 + "releases"),
    (change("releases", None), "E-KEY-MISSING", E1 + "releases"),
    (change("releases.electrons.grid", {"origin": ["1 mm"] * 3, "first_edge": ["1 mm"] * 3,
                                        "second_edge": ["1 mm"] * 3, "counts": [2, 2]}),
     "E-CONTRACT", E1 + "releases.electrons"),
    (change("releases.electrons.position", None), "E-KEY-MISSING", E1 + "releases.electrons"),
    (change("releases.electrons.position", []), "E-DOMAIN", E1 + "releases.electrons.position"),
    (change("releases.electrons.position", [["1 mm", "1 mm"]]), "E-VALUE-FORM", E1 + "releases.electrons.position[0]"),
    (change("releases.electrons.initial_velocity", None), "E-KEY-MISSING", E1 + "releases.electrons.initial_velocity"),
    (change("releases.electrons.initial_velocity", ["4e7 m/s", "0 m/s", "0 m/s"]), "E-DOMAIN",
     E1 + "releases.electrons.initial_velocity"),
    (change("releases.electrons.particle_mass", "0 kg"), "E-DOMAIN", E1 + "releases.electrons.particle_mass"),
    (change("releases.electrons.particle_diameter", "1 um"), "E-KEY-UNKNOWN",
     E1 + "releases.electrons.particle_diameter"),
    (change("wall_actions", {"nowhere": "stop"}), "E-SELECTION-UNKNOWN", E1 + "wall_actions.nowhere"),
    (change("wall_actions", {"z0": "bounce"}), "E-VALUE-FORM", E1 + "wall_actions.z0"),
    (change("steps_per_interval", 0), "E-DOMAIN", E1 + "steps_per_interval"),
    (change("/study", {"type": "single"}), "E-CONTRACT", "study.type"),
    (change("/study", None), "E-CONTRACT", "study.type"),
    (change("/study.time.values", [0.0]), "E-CONTRACT", None),
    (change("/study.time.values", [0.0, 2.0, 1.0]), "E-CONTRACT", "study.time.values[2]"),
    (change("/results", {"plots": True}), "E-CONTRACT", "results.plots"),
    (change("/mesh.element_size", None), "E-KEY-MISSING", "mesh.element_size"),
    (change("/geometry.components.gap.dimension", "2d"), None, None),
]


def refusal(tree):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(tree).validate()
    return caught.value


@pytest.mark.parametrize("edit, code, path", CHARGED_REFUSALS)
def test_charged_refusals(edit, code, path):
    """D7."""
    tree = charged(prescribed_electric_potential={"z0": "0 V", "z1": "100 V"})
    edit(tree)
    exc = refusal(tree)
    found = [(d.code, d.path) for d in exc.diagnostics if d.code.startswith("E-")]
    if path is not None:
        assert (code, path) in found, found
    elif code is not None:
        assert found[0][0] == code


def counts(n, m):
    return {"origin": ["1 mm"] * 3, "first_edge": ["1 mm", "0 mm", "0 mm"], "second_edge": ["0 mm", "1 mm", "0 mm"],
            "counts": [n, m]}


@pytest.mark.parametrize("n, m, times, steps, code, path", [
    (0, 3, 2, 1, "E-DOMAIN", "releases.many.grid.counts"),
    (101, 100, 2, 1, "E-DOMAIN", "releases"),
    (10**9, 10**9, 2, 1, "E-DOMAIN", "releases"),
    (100, 100, 201, 1, "E-DOMAIN", "study.time"),
    (1, 1, 11, 10001, "E-DOMAIN", "steps_per_interval")], ids=["zero", "particles", "huge", "stored", "steps"])
def test_sizes_are_refused_before_meshing(monkeypatch, n, m, times, steps, code, path):
    """D15: ``run`` refuses them and never builds a mesh; the largest allowed document is accepted."""
    def built(doc):
        raise AssertionError("a mesh was built")
    monkeypatch.setattr(thermal3d, "build", built)

    def tree(n, m, times, steps):
        out = charged(times=[float(k) for k in range(times)], steps_per_interval=steps)
        spec = entry(out)["releases"]["protons"]
        del spec["position"]
        entry(out)["releases"] = {"many": {**spec, "grid": counts(n, m)}}
        return out

    with pytest.raises(DocumentError) as caught:
        solve(tree(n, m, times, steps))
    assert (caught.value.code, caught.value.path) == (code, path if path.startswith("study") else E1 + path)
    Document.from_dict(tree(100, 100, 200, 1)).validate()
    Document.from_dict(tree(1, 1, 11, 10000)).validate()


def test_mesh_time_refusals_name_the_document():
    """D7: a start outside the mesh by release and number, and two walls that share faces."""
    tree = charged()
    entry(tree)["releases"]["protons"]["position"].append(["5 mm", "5 mm", "10.5 mm"])
    with pytest.raises(DocumentError) as caught:
        solve(tree)
    assert (caught.value.code, caught.value.path) == ("E-DOMAIN", E1 + "releases.protons.position[1]")
    assert "point 1 of release 'protons'" in str(caught.value)


@needs_meshloom
def test_walls_that_share_faces_are_refused():
    """D7: the ball's faces also carry the mesher's tag ``void``."""
    tree = sphere_tree()
    entry(tree)["wall_actions"] = {"ball": "stop", "void": "reflect"}
    with pytest.raises(DocumentError) as caught:
        solve(tree)
    assert (caught.value.code, caught.value.path) == ("E-CONTRACT", E1 + "wall_actions.void")
    assert "shares mesh faces with 'ball'" in str(caught.value)


def test_unnamed_walls_and_the_result_type_are_reported():
    result = solve(charged(wall_actions={"z0": "stop"}))
    free = {d.path for d in result.doc.diagnostics if d.code == "I-DEFAULT-BOUNDARY"}
    assert free == {E1 + f"wall_actions.{t}" for t in ("z1", "left", "right", "bottom", "top")}
    assert type(result) is tracing3d.ParticleTracing3DRunResult
