# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.charged_particles3d``, ``flow.particles3d`` and ``em.rays3d``: particles and rays followed through a 3d
component from a document.

The physics of the trace is galerkin's (``tests/galerkin/test_particle_tracing*.py``, ``test_ray_tracing*.py``);
these are checks of the document route. Registered before the implementation, never loosened:

- D1: every array of a document's result equals, bit for bit, a direct engine call whose arguments this file
  writes itself.
- D2: the solved field equals, bit for bit, the result of the field's own document (``em.electrostatics3d``,
  ``flow.stokes3d``, ``flow.navier_stokes3d``).
- D3: closed forms: flight time between plates (1e-6), cyclotron radius (1e-10), Stokes settling
  speed (1e-10), Snell's law at two faces (1e-12).
- D4: a glass ball meshed by meshloom, reported in the documentation (no order is promised of its mesh).
- D5: a document written in mm, um or m gives the same result: 1e-12 in uniform fields, 1e-9 in a solved one.
- D6: the arrival table equals a recount from the saved arrays, and the counts add up to the particles.
- D7, D15: each refusal by code and path; the size limits before any mesh is built.
- D8: save, read back, the command line.
- D9: each warning of the engine is one diagnostic, in the summary and the log.
- D10: a flipped potential, a renamed wall, reversed gravity or swapped indices change the result.
- D14: particles that arrive nowhere are counted by status, and a boundary nobody reached has null statistics.
"""

import copy
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from galerkin import QuadraticMesh3D
from galerkin.electrostatics3d import solve_electrostatics_3d
from galerkin.particle_tracing import ParticleField, trace_charged_particles_3d, trace_drag_particles_3d
from galerkin.ray_tracing import trace_rays_3d
from simcase import Document, DocumentError, run
from simcase import thermal3d, tracing3d

try:
    from meshloom import kernel_available
except ImportError:
    def kernel_available():
        return False
needs_meshloom = pytest.mark.skipif(not kernel_available(), reason="meshloom's compiled kernel is not built here")

#: the beads in water are below the engine's density ratio of 10 and leave the Stokes law's range; direct calls say so
pytestmark = [pytest.mark.filterwarnings("ignore:particle_density is only:RuntimeWarning"),
              pytest.mark.filterwarnings("ignore:the particle Reynolds number:RuntimeWarning")]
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
    if "step_rotation" in a:
        assert np.array_equal(a["step_rotation"], direct.step_resolution)
        assert np.array_equal(a["step_velocity_change"], direct.step_velocity_change)
        s = result.summary()
        assert s["step_rotation"]["value"] == direct.step_resolution.max()
        assert s["step_velocity_change"]["value"] == direct.step_velocity_change.max()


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
        "releases": {"swift": {"position": [["2 mm", "5 mm", "1 mm"], ["7 mm", "5 mm", "2 mm"]],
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
    assert s["releases"] == {"swift": 2, "protons": 1}
    assert s["release_names"] == ["swift", "protons"]              # as written, not in alphabetical order
    for key in ("electric_field", "magnetic_flux_density"):
        assert s.get(f"uniform_{key}", {}).get("values") == (list(engine[key]) if key in engine else None)
    actions = engine.get("wall_actions", {})
    assert {b: row["wall_action"] for b, row in s["arrivals"].items()} \
        == {b: actions.get(b, "escape") for b in ("z0", "z1", "left", "right", "bottom", "top")}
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


def two_dielectrics(steps, **physics):
    """Electrons from rest across 5 mm of relative permittivity 1 and 5 mm of 4, 100 V in all."""
    tree = charged(times=(0.0, 8.0), prescribed_electric_potential={"z0": "0 V", "z1": "100 V"},
                   wall_actions={"z1": "stop"}, **physics)
    tree["geometry"] = box(layers=("lower", "upper"))
    for layer, value in zip(tree["geometry"]["components"]["gap"]["features"][0]["layers"], (1, 4)):
        layer["material"] = layer["name"]
        tree.setdefault("materials", {})[layer["name"]] = {"relative_permittivity": value}
    entry(tree)["releases"] = {"cathode": {"position": [["5 mm", "5 mm", "1 um"]], "initial_velocity": list(XYZ),
                                           "particle_charge": "-1.602176634e-19 C",
                                           "particle_mass": "9.1093837139e-31 kg"}}
    entry(tree)["steps_per_interval"] = steps
    return tree


def test_two_dielectrics_shape_the_field():
    """The permittivities of the materials reach the field: E1 = 4 E2 = V / (d1 + d2/4), and the flight follows."""
    result = solve(two_dielectrics(3000))
    lower = 100 / (5e-3 + 5e-3 / 4)
    a = result.arrays()
    expected = np.where(a["node_coordinates"][a["tetrahedra"], 2].mean(axis=1) < 5e-3, -lower, -lower / 4)
    assert np.abs(a["electric_field"][:, 2] / expected - 1).max() < 1e-10
    first, second = (E_CHARGE * e / E_MASS for e in (lower, lower / 4))
    middle = np.sqrt(2 * first * (5e-3 - 1e-6))
    last = np.sqrt(middle ** 2 + 2 * second * 5e-3)
    assert abs(a["end_time"][0] / (middle / first + (last - middle) / second) - 1) < 1e-3
    assert not coarse(result)


def coarse(result):
    return [d.message for d in result.doc.diagnostics
            if d.code == "W-TRACE-LIMITED" and d.path == E1 + "steps_per_interval"]


def test_coarse_steps_are_reported_with_the_steps_needed():
    """The default of one step per interval: a turn of 3.5 rad, or most of the acceleration in one step, is reported
    with a number of steps that is accepted; a uniform electric field is exact at any step and is not reported."""
    tree = charged(times=(0.0, 1.0, 2.0), magnetic_flux_density=["0 T", "0 T", "20 mT"])
    del entry(tree)["steps_per_interval"]
    found = coarse(solve(tree))
    assert len(found) == 1 and "3.52 rad" in found[0] and "at least 36 " in found[0]
    entry(tree)["steps_per_interval"] = 36
    assert not coarse(solve(tree))

    found = coarse(solve(two_dielectrics(30)))
    assert len(found) == 1 and "of its largest speed" in found[0] and "rad about" not in found[0]
    needed = int(found[0].split("at least ")[1].split(" ")[0])
    assert 60 < needed < 100 and not coarse(solve(two_dielectrics(needed)))
    assert not coarse(solve(charged(times=(0.0, 1.0), electric_field=["0 V/m", "0 V/m", "2e4 V/m"],
                                    steps_per_interval=1)))


def thin_layer(permittivity, steps, **physics):
    """An electron of 1e7 m/s along z through 4.8, 0.4 and 4.8 mm of relative permittivity e, 1 and e, 100 V in all."""
    tree = charged(times=(0.0, 1.1), prescribed_electric_potential={"z0": "0 V", "z1": "100 V"},
                   wall_actions={"z1": "stop"}, **physics)
    tree["geometry"] = box(layers=("lower", "gap", "upper"))
    for layer, value, thickness in zip(tree["geometry"]["components"]["gap"]["features"][0]["layers"],
                                       (permittivity, 1, permittivity), (4.8, 0.4, 4.8)):
        layer.update(material=layer["name"], thickness=thickness)
        tree.setdefault("materials", {})[layer["name"]] = {"relative_permittivity": value}
    entry(tree)["releases"] = {"cathode": {"position": [["5 mm", "5 mm", "1 um"]],
                                           "initial_velocity": ["0 m/s", "0 m/s", "1e7 m/s"],
                                           "particle_charge": "-1.602176634e-19 C",
                                           "particle_mass": "9.1093837139e-31 kg"}}
    entry(tree)["steps_per_interval"] = steps
    return tree


def arrival_speed_error(result, permittivity):
    """Against the closed form: the electron gains the voltage between 1 um and the far plate."""
    lower = 100 / (2 * 4.8e-3 + 0.4e-3 * permittivity)                     # V/m in the first layer
    exact = np.sqrt(1e14 + 2 * E_CHARGE / E_MASS * (100 - lower * 1e-6))
    return np.linalg.norm(result.traced.velocity[-1, 0]) / exact - 1


@pytest.mark.parametrize("permittivity, steps, reported", [
    (1000, 1, True), (1000, 3, True), (1000, 5, True), (1000, 20, True), (1000, 400, False),      # the review's cases
    (10, 3, True), (10, 5, True), (10, 12, True), (10, 40, False),
    (3, 4, False), (4, 4, False), (5, 4, True), (6, 4, True)])          # near the limit, run after it was chosen
def test_a_step_that_jumps_over_a_thin_layer_is_reported(permittivity, steps, reported):
    """No step has its middle in the thin layer, so the path misses its voltage and the steps look fine by themselves;
    the energy along the path does not. An arrival speed wrong by more than 1.6 % is reported."""
    result = solve(thin_layer(permittivity, steps))
    found, error = coarse(result), abs(arrival_speed_error(result, permittivity))
    assert len(found) == reported and (error > 0.016) == reported
    if reported:
        assert "jump over a thin layer" in found[0]
        needed = int(found[0].split("at least ")[1].split(" ")[0])
        assert needed >= 2 * steps and needed < 100


def test_the_energy_of_a_path_is_constant_in_a_magnetic_field_too():
    """The magnetic field does no work: with fine steps the energy varies little although the path bends, and a charge
    at rest in no field has no variation."""
    result = solve(thin_layer(10, 400, magnetic_flux_density=["0 T", "2 mT", "0 T"]))
    ratio = np.array([-E_CHARGE / E_MASS])
    variation = tracing3d.energy_variation(result.solved.mesh, result.solved.arrays["electric_potential"],
                                          result.traced, ratio)
    assert abs(result.traced.position[-1, 0, 0] - 5e-3) > 1e-4 and 0 < variation[0] < 0.01 and not coarse(result)
    flat = tracing3d.energy_variation(result.solved.mesh, 0 * result.solved.arrays["electric_potential"],
                                     result.traced, ratio)
    assert flat[0] > 0.05                                       # without the potential the gain is unexplained


def test_a_mesh_with_as_many_nodes_as_tetrahedra():
    """The field goes to the engine as an element field: 12 nodes and 12 tetrahedra once made it ambiguous."""
    tree = charged(prescribed_electric_potential={"z0": "0 V", "z1": "100 V"})
    component = tree["geometry"]["components"]["gap"]
    component["domain"].update(xmax=20)
    tree["mesh"]["element_size"] = "12 mm"
    result = solve(tree)
    assert result.mesh.num_nodes == result.mesh.num_tets
    field = potential_field(result.mesh, {"z0": 0.0, "z1": 100.0}).electric_field
    same_paths(result, trace_charged_particles_3d(result.mesh, **RELEASED,
                                                  electric_field=ParticleField(field, "element")))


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
    assert "point 0 of release 'trapped'" in found[0].message and "point 0 of release 'fast'" in found[1].message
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


def counts(n, m):
    return {"origin": ["1 mm"] * 3, "first_edge": ["1 mm", "0 mm", "0 mm"], "second_edge": ["0 mm", "1 mm", "0 mm"],
            "counts": [n, m]}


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
    (change("releases.swift.grid", {"origin": ["1 mm"] * 3, "first_edge": ["1 mm"] * 3,
                                        "second_edge": ["1 mm"] * 3, "counts": [2, 2]}),
     "E-CONTRACT", E1 + "releases.swift"),
    (change("releases.swift.position", None), "E-KEY-MISSING", E1 + "releases.swift"),
    (change("releases.swift.position", []), "E-DOMAIN", E1 + "releases.swift.position"),
    (change("releases.swift.grid", counts(-1, 2)), "E-VALUE-FORM", E1 + "releases.swift.grid.counts[0]"),
    (change("releases.swift.position", [["1 mm", "1 mm"]]), "E-VALUE-FORM", E1 + "releases.swift.position[0]"),
    (change("releases.swift.initial_velocity", None), "E-KEY-MISSING", E1 + "releases.swift.initial_velocity"),
    (change("releases.swift.initial_velocity", ["4e7 m/s", "0 m/s", "0 m/s"]), "E-DOMAIN",
     E1 + "releases.swift.initial_velocity"),
    (change("releases.swift.particle_mass", "0 kg"), "E-DOMAIN", E1 + "releases.swift.particle_mass"),
    (change("releases.swift.particle_diameter", "1 um"), "E-KEY-UNKNOWN",
     E1 + "releases.swift.particle_diameter"),
    (change("wall_actions", {"nowhere": "stop"}), "E-SELECTION-UNKNOWN", E1 + "wall_actions.nowhere"),
    (change("wall_actions", {"z0": "bounce"}), "E-VALUE-FORM", E1 + "wall_actions.z0"),
    (change("steps_per_interval", 0), "E-DOMAIN", E1 + "steps_per_interval"),
    (change("/study", {"type": "single"}), "E-CONTRACT", "study.type"),
    (change("/study", None), "E-CONTRACT", "study.type"),
    (change("/study.time.values", [0.0]), "E-CONTRACT", "study.time"),
    (change("/study.time.values", [0.0, 2.0, 1.0]), "E-CONTRACT", "study.time.values[2]"),
    (change("/results", {"plots": True}), "E-CONTRACT", "results.plots"),
    (change("/mesh.element_size", None), "E-KEY-MISSING", "mesh.element_size"),
    (change("/geometry.components.gap.dimension", "2d"), "E-CONTRACT", "geometry.components.gap.dimension"),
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
    found = [(d.code, d.path) for d in refusal(tree).diagnostics if d.code.startswith("E-")]
    assert (code, path) in found, found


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


# ---------------------------------------------------------------------------------- small spheres with drag

WATER = {"dynamic_viscosity": 1e-3, "mass_density": 1000.0}
STILL = ["0 m/s", "0 m/s", "0 m/s"]


def drag(times=(0.0, 0.01, 0.05), layers=("water",), unit="mm", scale=1, **physics):
    """Two releases of beads in a 1 x 1 x 4 mm water duct."""
    h = 4 * scale / len(layers)
    return {"openphysics": "0.3", "name": "case", "geometry": {"version": 1, "components": {"duct": {
        "dimension": "3d", "length_unit": unit,
        "domain": {"xmin": 0, "xmax": scale, "ymin": 0, "ymax": scale, "zmin": 0, "zmax": 4 * scale},
        "background": {"material": None},
        "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
            {"name": n, "thickness": h, "material": n} for n in layers]}]}}},
        "materials": {n: {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1 g/cm^3"} for n in layers},
        "physics": {"beads": {"type": "flow.particles3d", "releases": {
            "steel": {"position": [["0.3 mm", "0.6 mm", "1 mm"], ["0.5 mm", "0.5 mm", "2 mm"]],
                      "initial_velocity": ["0 m/s", "10 mm/s", "0 m/s"], "particle_diameter": "50 um",
                      "particle_density": "7800 kg/m^3"},
            "glass": {"position": [["0.6 mm", "0.4 mm", "0.5 mm"]], "initial_velocity": STILL,
                      "particle_diameter": "20 um", "particle_density": "2500 kg/m^3"}},
            "steps_per_interval": 50, **physics}},
        "mesh": {"element_size": "0.4 mm"},
        "study": {"type": "transient", "time": {"unit": "s", "values": list(times)}}}


BEADS = {"position": np.array([[0.3e-3, 0.6e-3, 1e-3], [0.5e-3, 0.5e-3, 2e-3], [0.6e-3, 0.4e-3, 0.5e-3]]),
         "initial_velocity": np.array([[0, 0.01, 0], [0, 0.01, 0], [0, 0, 0]]),
         "particle_diameter": np.array([50e-6, 50e-6, 20e-6]), "particle_density": np.array([7800.0, 7800.0, 2500.0]),
         "time": np.array([0, 0.01, 0.05]), "steps_per_interval": 50, **WATER}
WALLS = {"left": STILL, "right": STILL, "bottom": STILL, "top": STILL}


def flow_document(tree):
    """The flow document with the boundary data of a tracing document."""
    own, p = copy.deepcopy(tree), entry(tree)
    own["physics"] = {"flow": {"type": f"flow.{p['flow_model']}3d",
                               **{k: p[k] for k in ("prescribed_velocity", "traction") if k in p}}}
    own["study"] = {"type": "single"}
    if p["flow_model"] == "stokes":
        for material in own["materials"].values():
            material.pop("mass_density")
    return solve(own)


def same_drag(result, direct):
    same_paths(result, direct)
    a = result.arrays()
    assert np.array_equal(a["steps_per_relaxation_time"], direct.step_resolution)
    assert np.array_equal(a["particle_reynolds_number"], direct.maximum_reynolds_number)
    s = result.summary()
    assert s["steps_per_relaxation_time"]["value"] == direct.step_resolution.min()
    assert s["particle_reynolds_number"]["value"] == direct.maximum_reynolds_number.max()
    assert [s["dynamic_viscosity"], s["mass_density"]] == [{"value": 1e-3, "unit": "Pa s"},
                                                           {"value": 1000.0, "unit": "kg/m^3"}]


def same_flow(result, flow):
    """D2 for a flow."""
    a, b = result.arrays(), flow.arrays()
    for name in ("node_coordinates", "tetrahedra", "tetrahedron_regions", "edges", "pressure"):
        assert np.array_equal(a[name], b[name]), name
    assert np.array_equal(a["advection_velocity"], b["velocity"])


def test_settling_beads_bits_and_flow():
    """D1, D2 and D6 for the shipped duct: beads carried by a Stokes flow while they settle."""
    tree = shipped("tracing_settling_duct")
    result, flow = solve(tree), flow_document(tree)
    same_flow(result, flow)
    rate = result.summary()["solved_field"]["volumetric_flow_rate"]
    assert rate["z0"]["value"] == pytest.approx(-2e-9, rel=1e-9)                 # outward: 2 mm/s in through 1 mm^2
    direct = trace_drag_particles_3d(
        flow.solved.mesh, position=grid([.2e-3, .3e-3, .2e-3], [.6e-3, 0, 0], [0, .5e-3, 0], 5, 4),
        initial_velocity=(0, 0, 0), particle_diameter=20e-6, particle_density=2500.0,
        advection_velocity=flow.velocity, gravitational_acceleration=(0, -9.81, 0), time=[0, .5, 1, 2, 4],
        steps_per_interval=100, wall_actions={"bottom": "stop"}, **WATER)
    same_drag(result, direct)
    s = recount(result)
    assert s["arrivals"]["bottom"]["stopped"] == 7 and s["arrivals"]["z1"]["escaped"] == 13
    assert not [d for d in s["defaults_applied"] if "permittivity" in d["path"]]


def test_navier_stokes_flow_on_a_split_mesh_bits():
    """D1 and D2 with inertia, a traction at the outlet, two regions and corner tetrahedra the flow solve splits."""
    tree = drag(layers=("lower", "upper"), flow_model="navier_stokes",
                prescribed_velocity={**WALLS, "z0": ["0 mm/s", "0 mm/s", "2 mm/s"]},
                traction={"z1": ["0 Pa", "0.1 Pa", "-0.5 Pa"]}, wall_actions={"bottom": "stop", "z1": "stop"},
                gravitational_acceleration=["0 m/s^2", "-9.81 m/s^2", "0 m/s^2"])
    result, flow = solve(tree), flow_document(tree)
    assert result.summary()["solved_field"]["split_corner_tetrahedra"] == flow.split_corner_tetrahedra > 0
    same_flow(result, flow)
    same_drag(result, trace_drag_particles_3d(
        QuadraticMesh3D(result.mesh), **BEADS, advection_velocity=flow.velocity,
        gravitational_acceleration=(0, -9.81, 0), wall_actions={"bottom": "stop", "z1": "stop"}))
    recount(result)


def test_uniform_flow_with_an_electric_force_bits():
    """D1 without a solve: a uniform flow, a charge per release, the Stokes law and a mirror."""
    tree = drag(advection_velocity=["1 mm/s", "0 mm/s", "5 mm/s"], electric_field=["0 V/m", "0 V/m", "1 V/mm"],
                drag_law="stokes", wall_actions={"right": "reflect"})
    entry(tree)["releases"]["steel"]["particle_charge"] = "1e-13 C"
    entry(tree)["releases"]["glass"]["particle_charge"] = "0 C"
    result = solve(tree)
    same_drag(result, trace_drag_particles_3d(
        result.mesh, **BEADS, advection_velocity=(1e-3, 0, 5e-3), electric_field=(0, 0, 1000.0),
        particle_charge=[1e-13, 1e-13, 0], drag_law="stokes", wall_actions={"right": "reflect"}))
    recount(result)


def test_stokes_settling_speed():
    """D3: (rho_p - rho_f) g d^2 / (18 mu) after many relaxation times in a fluid at rest."""
    tree = drag(advection_velocity=STILL, drag_law="stokes",
                gravitational_acceleration=["0 m/s^2", "0 m/s^2", "-9.81 m/s^2"])
    entry(tree)["releases"] = {"glass": entry(tree)["releases"]["glass"]}
    speed = np.linalg.norm(solve(tree).arrays()["velocity"][-1, 0])
    assert abs(speed / (1500 * 9.81 * (20e-6) ** 2 / (18 * 1e-3)) - 1) < 1e-10


@pytest.mark.parametrize("physics, limit", [
    ({"advection_velocity": ["1 mm/s", "0 mm/s", "5 mm/s"]}, 1e-12),
    ({"flow_model": "stokes", "prescribed_velocity": {**WALLS, "z0": ["0 mm/s", "0 mm/s", "2 mm/s"]}}, 1e-9)],
    ids=["uniform", "solved"])
def test_flow_and_particles_in_different_length_units(physics, limit):
    """D5: the duct in mm, um or m, its speeds in mm/s or m/s, the particles always as written."""
    results = [solve(drag(unit=unit, scale=scale, **physics)) for unit, scale in (("mm", 1), ("um", 1000), ("m", 1e-3))]
    metres = copy.deepcopy(physics)
    if "flow_model" in metres:
        metres["prescribed_velocity"]["z0"] = ["0 m/s", "0 m/s", "0.002 m/s"]
    else:
        metres["advection_velocity"] = ["0.001 m/s", "0 m/s", "0.005 m/s"]
    tree = drag(unit="um", scale=1000, **metres)
    entry(tree)["releases"]["glass"].update(position=[["600 um", "4e-4 m", "0.5 mm"]], particle_diameter="0.02 mm",
                                            particle_density="2.5 g/cm^3")
    results.append(solve(tree))
    first = results[0]
    for other in results[1:]:
        assert np.array_equal(first.traced.status, other.traced.status)
        for name in ("position", "velocity", "end_time"):
            a, b = first.arrays()[name], other.arrays()[name]
            assert np.abs(a - b).max() <= limit * np.abs(a).max(), name


def test_reversed_gravity_and_engine_warnings_with_drag():
    """D9 and D10: beads rise when gravity is reversed; the density ratio and the drag law's range are reported."""
    tree = shipped("tracing_settling_duct")
    entry(tree)["gravitational_acceleration"][1] = "9.81 m/s^2"
    assert recount(solve(tree))["arrivals"]["bottom"]["stopped"] == 0
    tree = drag(advection_velocity=STILL, drag_law="stokes")
    result = solve(tree)
    found = [d.message for d in result.doc.diagnostics if d.code == "W-TRACE-LIMITED"]
    assert len(found) == 2 and "added mass" in found[0] and "Reynolds number" in found[1]


E2 = "physics.beads."
DRAG_REFUSALS = [
    (change("advection_velocity", ["1 m/s", "0 m/s", "0 m/s"]), "E-CONTRACT", E2 + "advection_velocity"),
    (change("flow_model", None), "E-KEY-MISSING", E2 + "flow_model"),
    (change("flow_model", "euler"), "E-VALUE-FORM", E2 + "flow_model"),
    (change("prescribed_velocity", None), "E-KEY-MISSING", E2 + "prescribed_velocity"),
    (change("prescribed_velocity.nowhere", STILL), "E-SELECTION-UNKNOWN", E2 + "prescribed_velocity.nowhere"),
    (change("traction", {"z0": ["0 Pa"] * 3}), "E-CONTRACT", E2 + "traction.z0"),
    (change("magnetic_flux_density", ["1 T", "0 T", "0 T"]), "E-CONTRACT", E2 + "magnetic_flux_density"),
    (change("prescribed_electric_potential", {"z0": "1 V"}), "E-CONTRACT", E2 + "prescribed_electric_potential"),
    (change("body_force_density", ["0 N/m^3"] * 3), "E-CONTRACT", E2 + "body_force_density"),
    (change("dynamic_viscosity", "1e-3 Pa s"), "E-CONTRACT", E2 + "dynamic_viscosity"),
    (change("mass_density", "1 g/cm^3"), "E-CONTRACT", E2 + "mass_density"),
    (change("drag_law", "newton"), "E-VALUE-FORM", E2 + "drag_law"),
    (change("gravitational_acceleration", "9.81 m/s^2"), "E-VALUE-FORM", E2 + "gravitational_acceleration"),
    (change("releases.glass.particle_density", "900 kg/m^3"), "E-DOMAIN", E2 + "releases.glass.particle_density"),
    (change("releases.glass.particle_diameter", "0 um"), "E-DOMAIN", E2 + "releases.glass.particle_diameter"),
    (change("releases.glass.particle_diameter", None), "E-KEY-MISSING", E2 + "releases.glass.particle_diameter"),
    (change("releases.glass.particle_mass", "1 kg"), "E-KEY-UNKNOWN", E2 + "releases.glass.particle_mass"),
    (change("releases.glass.particle_charge", "1e-15 C"), "E-CONTRACT", E2 + "releases.glass.particle_charge"),
    (change("electric_field", ["1 V/m", "0 V/m", "0 V/m"]), "E-KEY-MISSING", E2 + "releases.steel.particle_charge"),
    (change("/materials.upper.mass_density", "1.1 g/cm^3"), "E-CONTRACT", "materials.upper.mass_density"),
    (change("/materials.upper.dynamic_viscosity", None), "E-PROPERTY-MISSING", "materials.upper.dynamic_viscosity"),
    (change("/materials.upper", None), "E-MATERIAL-UNKNOWN", "geometry.components.duct.features[0].layers[1].material"),
    (change("/study", {"type": "single"}), "E-CONTRACT", "study.type"),
]


@pytest.mark.parametrize("edit, code, path", DRAG_REFUSALS)
def test_drag_refusals(edit, code, path):
    """D7."""
    tree = drag(layers=("lower", "upper"), flow_model="stokes", prescribed_velocity={**WALLS, "z0": STILL})
    edit(tree)
    found = [(d.code, d.path) for d in refusal(tree).diagnostics if d.code.startswith("E-")]
    assert (code, path) in found, found


# ---------------------------------------------------------------------------------- rays

def plate(size="2 mm", glass=1.5, **physics):
    """Three rays from one point under a glass plate: straight up, oblique and at 45 degrees."""
    return {"openphysics": "0.3", "name": "case", "geometry": {"version": 1, "components": {"plate": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 20, "zmin": 0, "zmax": 15},
        "background": {"material": None},
        "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
            {"name": "below", "thickness": 5, "material": "physmat:vacuum"},
            {"name": "glass", "thickness": 4, "material": "glass"},
            {"name": "above", "thickness": 6, "material": "air"}]}]}}},
        "materials": {"glass": {"refractive_index": glass}, "air": {"refractive_index": 1}},
        "physics": {"rays": {"type": "em.rays3d", "releases": {
            name: {"position": [["5 mm", "10 mm", "1 mm"]], "ray_direction": direction}
            for name, direction in (("straight", [0, 0, 1]), ("oblique", [0.5, 0, 1]), ("steep", [1, 0, 1]))},
            **physics}},
        "mesh": {"element_size": size}}


INDICES = {"physmat:vacuum": 1.0, "glass": 1.5, "air": 1.0}
DIRECTIONS = np.array([[0, 0, 1], [0.5, 0, 1], [1, 0, 1.0]])


def same_rays(result, direct):
    """D1 for rays."""
    a = result.arrays()
    for name, expected in (
            ("position", direct.position), ("ray_direction", direct.ray_direction), ("path_length", direct.path_length),
            ("optical_path_length", direct.optical_path_length), ("refraction_count", direct.refraction_count),
            ("reflection_count", direct.reflection_count), ("facet_normal_count", direct.facet_normal_count),
            ("final_tetrahedron", direct.final_tetrahedron), ("path_position", direct.path_points),
            ("path_offsets", direct.path_offsets)):
        assert np.array_equal(a[name], expected), name
    assert [result.statuses[i] for i in a["final_status"]] == direct.status.tolist()
    walls = [result.boundary_names[i] if i >= 0 else "" for i in a["arrival_boundary"]]
    assert [result.tag_of.get(w, w) for w in walls] == direct.wall_tag.tolist()


def recount_rays(result):
    """D6 for rays."""
    a, s = result.arrays(), result.summary()
    status = np.array(s["statuses"])[a["final_status"]]
    assert sum(s["count_by_status"].values()) == s["rays"] == len(status)
    assert s["count_by_status"] == {k: int(np.sum(status == k)) for k in s["statuses"]}
    for i, name in enumerate(s["boundary_names"]):
        here, row = a["arrival_boundary"] == i, s["arrivals"][name]
        assert [row["stopped"], row["escaped"]] == [int(np.sum(here & (status == k))) for k in ("stopped", "escaped")]
        values = a["optical_path_length"][here]
        assert (row["optical_path_length"] is None) if not here.any() else (
            [row["optical_path_length"][k]["value"] for k in ("minimum", "mean", "maximum")]
            == [values.min(), values.mean(), values.max()])
    assert sum(r["stopped"] + r["escaped"] for r in s["arrivals"].values()) + s["count_not_arrived"] == s["rays"]
    return s


def test_plate_bits_snell_and_optical_path():
    """D1, D3 (Snell's law at two faces and the optical path, 1e-12) and D6; swapped indices change it (D10)."""
    result = solve(plate())
    same_rays(result, trace_rays_3d(result.mesh, position=[[5e-3, 10e-3, 1e-3]] * 3, ray_direction=DIRECTIONS,
                                    refractive_index=INDICES))
    outside = np.arctan2(DIRECTIONS[:, 0], DIRECTIONS[:, 2])
    inside = np.arcsin(np.sin(outside) / 1.5)
    x = 5e-3 + 10e-3 * np.tan(outside) + 4e-3 * np.tan(inside)
    a = result.arrays()
    assert np.abs(a["position"][:, 0] - x).max() < 1e-12 * 20e-3
    assert np.abs(a["ray_direction"][:, 0] - np.sin(outside)).max() < 1e-12
    optical = 10e-3 / np.cos(outside) + 1.5 * 4e-3 / np.cos(inside)
    assert np.abs(a["optical_path_length"] / optical - 1).max() < 1e-12
    s = recount_rays(result)
    assert s["arrivals"]["z1"]["escaped"] == 3 and s["refraction_count"] == 6
    assert {k: v["value"] for k, v in s["refractive_index_by_region"].items()} == INDICES
    assert s["arrivals"]["z1"]["optical_path_length"]["maximum"]["unit"] == "m"
    assert s["field_units"]["optical_path_length"] == "m"
    specs = result._specs()
    assert (specs["path_length"][0], specs["optical_path_length"][0]) == ("path_length", "optical_path_length")
    assert result._arrival_values()["optical_path_length"][1] == "optical_path_length"
    swapped = plate(glass=1)
    swapped["materials"]["air"]["refractive_index"] = 1.5
    moved = solve(swapped).arrays()["position"][:, 0]
    assert np.abs(moved - (5e-3 + 8e-3 * np.tan(outside) + 6e-3 * np.tan(inside))).max() < 1e-12 * 20e-3
    assert np.all(np.abs(moved - x)[1:] > 1e-4)


def test_rays_that_never_arrive_and_total_reflection():
    """D1, D9 and D14: a guided ray reflected totally until the length limit, one kept between two mirrors."""
    tree = plate(maximum_path_length="40 mm", wall_actions={"left": "reflect", "right": "reflect"})
    entry(tree)["releases"] = {"guided": {"position": [["10 mm", "10 mm", "7 mm"]], "ray_direction": [1, 0, 0.5]}}
    result = solve(tree)
    s = recount_rays(result)
    assert s["count_by_status"]["path_limit"] == 1 == s["count_not_arrived"] and s["reflection_count"] > 2
    assert all(row["optical_path_length"] is None for row in s["arrivals"].values())
    assert not [d for d in result.doc.diagnostics if d.code == "W-TRACE-LIMITED"]
    same_rays(result, trace_rays_3d(
        result.mesh, position=[[10e-3, 10e-3, 7e-3]], ray_direction=(1, 0, 0.5), maximum_path_length=40e-3,
        refractive_index=INDICES, wall_actions={"left": "reflect", "right": "reflect"}))
    entry(tree)["maximum_path_length"] = "1 km"
    result = solve(tree)
    assert recount_rays(result)["count_by_status"]["interaction_limit"] == 1
    found = [d.message for d in result.doc.diagnostics if d.code == "W-TRACE-LIMITED"]
    assert len(found) == 1 and "'interaction_limit'" in found[0]


def through_ball(x, radius=5e-3, index=1.5, plane=10e-3):
    """Where rays along +z at the transverse points x (P, 2) meet the plane behind a ball centred at the origin."""
    h = np.linalg.norm(x, axis=1)
    first, second = np.arcsin(h / radius), np.arcsin(h / radius / index)
    turn, chord = first - second, 2 * radius * np.cos(second)
    r, z = h - chord * np.sin(turn), chord * np.cos(turn) - radius * np.cos(first)
    return x * ((r - (plane - z) * np.tan(2 * turn)) / h)[:, None]


@needs_meshloom
def test_glass_ball_bits_and_image():
    """D1 on the meshloom route with smooth normals, and the image error of the shipped mesh. The mesher's sphere
    promises no order, so D4 is reported and has no limit. The 100 um here was set after the measurement (57 um; 373 um
    with facet normals) and only catches a wrong normal or index."""
    result = solve(shipped("tracing_glass_ball_rays"))
    start = grid([-2e-3, -2e-3, -9e-3], [4e-3, 0, 0], [0, 4e-3, 0], 4, 4)
    index = {r: (1.5 if r == "ball" else 1.0) for r in result.mesh.region_names}
    assert sorted(index.values()) == [1.0, 1.5]
    same_rays(result, trace_rays_3d(result.mesh, position=start, ray_direction=(0, 0, 1), refractive_index=index,
                                    surface_normals="smooth", wall_actions={result.tag_of["z1"]: "stop"}))
    s = recount_rays(result)
    assert s["arrivals"]["z1"]["stopped"] == 16
    error = result.arrays()["position"][:, :2] - through_ball(start[:, :2])
    assert np.sqrt((error ** 2).sum(axis=1).mean()) < 100e-6


def test_ray_units():
    """D5: the plate written in mm, um and m, 1e-12."""
    results = []
    for unit, scale in (("mm", 1), ("um", 1000), ("m", 1e-3)):
        tree = plate()
        component = tree["geometry"]["components"]["plate"]
        component["length_unit"] = unit
        component["domain"] = {k: v * scale for k, v in component["domain"].items()}
        for layer in component["features"][0]["layers"]:
            layer["thickness"] = layer["thickness"] * scale
        results.append(solve(tree).arrays())
    for other in results[1:]:
        for name in ("position", "ray_direction", "optical_path_length", "path_position"):
            assert np.abs(results[0][name] - other[name]).max() <= 1e-12 * np.abs(results[0][name]).max(), name


def test_ray_command_line_and_read_back(tmp_path):
    """D8 for rays."""
    path = tmp_path / "plate.json"
    path.write_text(json.dumps(plate()), encoding="utf-8")
    done = subprocess.run([sys.executable, "-m", "simcase", "run", str(path), "-o", str(tmp_path / "out")],
                          capture_output=True, text=True, encoding="utf-8")
    assert done.returncode == 0, done.stderr
    assert "3 rays: 3 escaped" in done.stdout
    expected = solve(plate()).arrays()
    with np.load(tmp_path / "out" / "fields.npz", allow_pickle=False) as saved:
        assert all(np.array_equal(saved[k], v) for k, v in expected.items())
    s = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))
    assert s["field_units"]["path_position"] == "m" and s["study"] == {"type": "single"}


E3 = "physics.rays."
RAY_REFUSALS = [
    (change("step_length", "1 mm"), "E-CONTRACT", E3 + "step_length"),
    (change("steps_per_interval", 2), "E-CONTRACT", E3 + "steps_per_interval"),
    (change("refractive_index", 1.5), "E-CONTRACT", E3 + "refractive_index"),
    (change("electric_field", ["1 V/m"] * 3), "E-CONTRACT", E3 + "electric_field"),
    (change("prescribed_velocity", {}), "E-CONTRACT", E3 + "prescribed_velocity"),
    (change("surface_normals", "exact"), "E-VALUE-FORM", E3 + "surface_normals"),
    (change("maximum_path_length", "0 mm"), "E-DOMAIN", E3 + "maximum_path_length"),
    (change("releases", {}), "E-KEY-MISSING", E3 + "releases"),
    (change("releases.steep.ray_direction", [0, 0, 0]), "E-DOMAIN", E3 + "releases.steep.ray_direction"),
    (change("releases.steep.ray_direction", [0, 1e160, 0]), "E-DOMAIN", E3 + "releases.steep.ray_direction"),
    (change("releases.steep.ray_direction", [0, 1e-200, 0]), "E-DOMAIN", E3 + "releases.steep.ray_direction"),
    (change("releases.steep.ray_direction", [1, 0]), "E-VALUE-FORM", E3 + "releases.steep.ray_direction"),
    (change("releases.steep.ray_direction", None), "E-KEY-MISSING", E3 + "releases.steep.ray_direction"),
    (change("releases.steep.initial_velocity", STILL), "E-KEY-UNKNOWN", E3 + "releases.steep.initial_velocity"),
    (change("releases.steep.grid", counts(101, 100)), "E-CONTRACT", E3 + "releases.steep"),
    (change("releases.many", {"grid": counts(100, 100), "ray_direction": [0, 0, 1]}), "E-DOMAIN", E3 + "releases"),
    (change("wall_actions", {"nowhere": "stop"}), "E-SELECTION-UNKNOWN", E3 + "wall_actions.nowhere"),
    (change("/materials.glass.refractive_index", None), "E-PROPERTY-MISSING", "materials.glass.refractive_index"),
    (change("/materials.glass.refractive_index", 0.9), "E-DOMAIN", "materials.glass.refractive_index"),
    (change("/materials.glass.refractive_index", {"n": 1.5, "k": 0.1}), "E-VALUE-FORM",
     "materials.glass.refractive_index"),
    (change("/materials.glass.refractive_index", {"model": "sellmeier", "reference_medium": "vacuum", "terms": [
        {"strength": 1.0, "resonance_wavelength": "100 nm"}]}), "E-VALUE-FORM", "materials.glass.refractive_index"),
    (change("/study", {"type": "transient", "time": {"unit": "s", "values": [0, 1]}}), "E-CONTRACT", "study.type"),
    (change("/results", {"plots": True}), "E-CONTRACT", "results.plots"),
]


@pytest.mark.parametrize("edit, code, path", RAY_REFUSALS)
def test_ray_refusals(edit, code, path):
    """D7 and, for the number of rays, D15."""
    tree = plate()
    edit(tree)
    found = [(d.code, d.path) for d in refusal(tree).diagnostics if d.code.startswith("E-")]
    assert (code, path) in found, found


def test_a_ray_outside_the_mesh_is_named():
    tree = plate()
    entry(tree)["releases"]["steep"]["position"] = [["5 mm", "10 mm", "15.5 mm"]]
    with pytest.raises(DocumentError) as caught:
        solve(tree)
    assert (caught.value.code, caught.value.path) == ("E-DOMAIN", E3 + "releases.steep.position[0]")


def test_a_material_no_region_uses_may_have_any_index():
    """Only the used materials are read and shown: a dispersion model elsewhere once ended the run in a TypeError."""
    tree = plate()
    tree["materials"]["spare"] = {"refractive_index": {"model": "sellmeier", "reference_medium": "vacuum", "terms": [
        {"strength": 1.0, "resonance_wavelength": "100 nm"}]}}
    result = solve(tree)
    assert np.array_equal(result.arrays()["position"], solve(plate()).arrays()["position"])
    assert "spare" not in result.doc.summary() and "glass 1.5" in result.doc.summary()


# ----------------------------------------------------------------------------- check_steps

def test_the_step_check_of_a_document(tmp_path):
    from simcase.cli import main
    tree = shipped("tracing_proton_cyclotron")
    plain = solve(tree)
    summary = plain.summary()
    assert summary["step_check"] == "not checked" and summary["largest_half_step_change"] is None
    assert "half_step_change" not in plain.arrays() and any("not checked" in line for line in plain.log)
    entry(tree)["check_steps"] = True
    checked = solve(tree)
    summary = checked.summary()
    assert summary["step_check"].startswith("checked") and summary["largest_half_step_change"]["unit"] == "m"
    assert summary["largest_half_step_change"]["value"] == checked.arrays()["half_step_change"].max() > 0
    assert all(np.array_equal(a, checked.arrays()[k]) for k, a in plain.arrays().items())
    assert not [d for d in checked.doc.diagnostics if d.code == "W-TRACE-LIMITED"]
    entry(tree)["steps_per_interval"] = max(1, entry(tree)["steps_per_interval"] // 40)
    texts = [d.message for d in solve(tree).doc.diagnostics if d.code == "W-TRACE-LIMITED"]
    assert any("steps half as long" in text for text in texts)
    source = tmp_path / "coarse.json"
    source.write_text(json.dumps(tree))
    assert main(["run", str(source), "--strict", "--out", str(tmp_path / "out")]) == 3
    rays = shipped("tracing_glass_ball_rays")
    entry(rays)["check_steps"] = True
    assert refusal(rays) is not None
