# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.phase_field_fracture2d``: phase-field brittle fracture of a 2d component along load factors.

The type connects a document to ``galerkin.phase_field_fracture2d.solve_phase_field_fracture_2d``, whose physics
its own tests check. Checks registered before the implementation (2026-12-22):

- S1: the shipped example through ``simcase.run`` against the engine called by this test on the same mesh with
  arguments it builds itself (held nodes, prescribed displacements, constants): SHA-256 of every array equal; also
  a solve on the mesh read back from the saved ``fields.npz``.
- S2: the same body in mm and in m: displacement, damage and reactions within 1e-10 relative (damage absolute).
- S3: the homogeneous bar (AT1 and AT2, plane stress, nu = 0) as a document: the stress of every step against the
  closed form, 1e-8 relative.
- S4: the edge-cracked plate (a = 0.3 of the width, l/a = 0.2, one initial crack, a mesh graded along the crack
  line) loaded in one step to 0.8 and 1.3 of the Griffith displacement of a sharp notch (galerkin.fracture's
  J-integral): the tip, the largest x of a node with damage >= 0.9 outside the held band, has not advanced 2 l at
  0.8 and has at 1.3, both models.
- S5: refusals by code and path (before the solve where the registration says so), W-RESOLUTION, the engine's
  coarse-mesh refusal and a stopped path; also the crossed triangles held at d = 1 and a compressed (oedometric)
  body that the spectral split leaves undamaged.
- S6: the saved files, the result format, the unit of every saved field; the per-boundary reactions sum to the
  engine's.
"""
import hashlib
import json
import warnings
from pathlib import Path

import numpy as np
import pytest

from galerkin.elasticity import solve_elasticity
from galerkin.fracture import crack_tip_integrals
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.phase_field_fracture2d import solve_phase_field_fracture_2d
from physmat import units
from simcase import Document, DocumentError, examples, run
from simcase import mechanics_fracture2d as kind

# the registered S4 and coarse-step documents have a far field coarser than l/2 (W-RESOLUTION in the document)
pytestmark = pytest.mark.filterwarnings("ignore::galerkin.phase_field_fracture2d.PhaseFieldResolutionWarning")

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "phase_field_edge_crack.json"
MM = 1e-3
E, NU, GC = 210e9, 0.3, 2.7e3
ARRAYS = ("load_factor", "displacement_history", "damage_history", "reaction_force_per_depth_history",
          "strain_energy_per_depth", "fracture_energy_per_depth", "external_work_per_depth", "staggered_iterations",
          "staggered_damage_change", "resolution", "displacement", "damage", "stress")


def example():
    return json.loads(EXAMPLE.read_text(encoding="utf-8"))


def full_plate():
    """The example on the 1 x 2 mm plate it had before 2026-12-24 (top pulled 5 um at factor 1): the registered
    documents and the refusals placed in its upper half keep this body."""
    data = example()
    data["geometry"]["components"]["plate"]["domain"] = {"xmin": 0, "xmax": 1, "ymin": -1, "ymax": 1}
    entry(data)["prescribed_displacement"]["top"]["y"] = "5 um"
    return data


def gate_document():
    """The registered S4 document (l/a = 0.2): the example's crack in a 1 x 2 mm plate pulled 5 um at factor 1
    (``full_plate``), at l = 0.06 mm with the mesh graded to 0.012 mm (l/5) along the crack line and 0.1 mm
    elsewhere, loaded at 0.4, 0.8 and 1.6 (about 10 s; its far field warns W-RESOLUTION). The shipped example is a
    1 x 1 mm plate with l = 0.1 mm on a mesh below l/2 everywhere and ten load factors past the peak, without a
    warning, in about 35 s; the tests that need a run and not the shipped document use this one."""
    data = full_plate()
    entry(data)["length_scale"] = "0.06 mm"
    entry(data)["load_factors"] = {"values": [0.4, 0.8, 1.6]}
    data["mesh"] = {"element_size": "0.1 mm",
                    "controls": [{"select": {"provenance": "path.line"}, "near": "0.012 mm", "far": "0.1 mm",
                                  "refinement_distance": "0.3 mm"}]}
    return data


def entry(data):
    (p,) = data["physics"].values()
    return p


def digest(a):
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a)).tobytes()).hexdigest()


def refused(data, run_it=False):
    with pytest.raises(DocumentError) as err:
        doc = Document.from_dict(data)
        doc.validate()
        if run_it:
            run(doc, verbose=False)
    return err.value


def codes(exc):
    """The error codes and paths of a refusal (the info and warning diagnostics beside them left out)."""
    found = [(d.code, d.path) for d in exc.diagnostics if d.code.startswith("E-")] if exc.diagnostics else []
    return found or [(exc.code, exc.path)]


def independent_hold(mesh, a, b, inner_b=True):
    """The nodes the registration holds for the segment a-b, found another way: the triangles that contain one of
    4001 points along the segment (barycentric coordinates >= -1e-9), their longest edge r, every node within r of
    the segment with its end b moved in by r when b lies inside the body (so the held crack is as long as written).
    The crossed triangles returned are those of the shortened segment."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    tri = np.asarray(mesh.triangles)
    points = a + np.linspace(0.0, 1.0, 4001)[:, None] * (b - a)
    p0, p1, p2 = (nodes[tri[:, k]] for k in range(3))
    crossed = set()
    det = (p1[:, 0] - p0[:, 0]) * (p2[:, 1] - p0[:, 1]) - (p2[:, 0] - p0[:, 0]) * (p1[:, 1] - p0[:, 1])
    for q in points:
        l1 = ((q[0] - p0[:, 0]) * (p2[:, 1] - p0[:, 1]) - (p2[:, 0] - p0[:, 0]) * (q[1] - p0[:, 1])) / det
        l2 = ((p1[:, 0] - p0[:, 0]) * (q[1] - p0[:, 1]) - (q[0] - p0[:, 0]) * (p1[:, 1] - p0[:, 1])) / det
        inside = (l1 >= -1e-9) & (l2 >= -1e-9) & (1 - l1 - l2 >= -1e-9)
        crossed.update(np.flatnonzero(inside).tolist())
    crossed = np.array(sorted(crossed))
    corners = nodes[tri[crossed]]
    r = np.linalg.norm(corners - np.roll(corners, -1, axis=1), axis=2).max()
    if inner_b:
        b = b - r * (b - a) / np.linalg.norm(b - a)
        short = a + np.linspace(0.0, 1.0, 4001)[:, None] * (b - a)
        crossed = set()
        for q in short:
            l1 = ((q[0] - p0[:, 0]) * (p2[:, 1] - p0[:, 1]) - (p2[:, 0] - p0[:, 0]) * (q[1] - p0[:, 1])) / det
            l2 = ((p1[:, 0] - p0[:, 0]) * (q[1] - p0[:, 1]) - (q[0] - p0[:, 0]) * (p1[:, 1] - p0[:, 1])) / det
            crossed.update(np.flatnonzero((l1 >= -1e-9) & (l2 >= -1e-9) & (1 - l1 - l2 >= -1e-9)).tolist())
        crossed = np.array(sorted(crossed))
    d = b - a
    t = np.clip(((nodes - a) @ d) / (d @ d), 0.0, 1.0)
    distance = np.linalg.norm(nodes - (a + t[:, None] * d), axis=1)
    return np.flatnonzero(distance <= r * (1 + 1e-12)), crossed


#: the shipped example's load factors: past the peak (at 2.0) to a broken ligament
FACTORS = [0.4, 0.8, 1.2, 1.6, 1.8, 2.0, 2.1, 2.2, 2.3, 2.4]


def engine_on(mesh, held, *, top=2.5e-6, factors=tuple(FACTORS), model="AT2", split="volumetric-deviatoric",
              **extra):
    bottom = np.asarray(mesh.boundary["bottom"])
    prescribed = {(int(n), c): 0.0 for n in bottom for c in (0, 1)}
    prescribed.update({(int(n), 1): top for n in np.asarray(mesh.boundary["top"])})
    return solve_phase_field_fracture_2d(
        mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", critical_energy_release_rate=GC,
        length_scale=0.1 * MM, prescribed_displacement=prescribed, load_factors=list(factors), model=model,
        split=split, prescribed_damage={int(n): 1.0 for n in held}, **extra)


# ------------------------------------------------------------------------------------------------ S1

@pytest.fixture(scope="module")
def shipped_run():
    data = example()
    assert data == examples.EXAMPLES["phase_field_edge_crack"]
    doc = Document.from_dict(data)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = run(doc, verbose=False)
    return doc, result, caught


@pytest.fixture(scope="module")
def shipped(shipped_run):
    return shipped_run[1]


@pytest.fixture(scope="module")
def gate_run():
    return run(Document.from_dict(gate_document()), verbose=False)


@pytest.mark.slow
def test_s1_the_shipped_example_runs_without_a_warning(shipped_run):
    doc, result, caught = shipped_run
    assert not [(d.code, d.path) for d in doc.diagnostics if d.code.startswith("W-")]
    assert not caught, [str(w.message) for w in caught]
    longest = np.linalg.norm(np.diff(np.asarray(result.mesh.nodes)[np.asarray(result.mesh.triangles)][:, [0, 1, 2, 0]],
                                     axis=1), axis=2).max()
    assert longest <= 0.5 * 0.1 * MM


@pytest.mark.slow
def test_s1_the_example_equals_the_engine_called_on_the_saved_mesh_with_the_tests_own_arguments(shipped, tmp_path):
    """One engine solve is compared with the run and with its saved arrays: the saved mesh is the run's bit for bit."""
    shipped.save(tmp_path / "out")
    with np.load(tmp_path / "out" / "fields.npz", allow_pickle=False) as f:
        nodes, triangles = f["node_coordinates"], f["triangles"]
        broken = np.flatnonzero(f["initial_damage"] == 1.0)
        saved = {k: f[k] for k in ("displacement", "damage", "reaction_force_per_depth")}
    boundary = {"bottom": np.flatnonzero(nodes[:, 1] == -0.5 * MM), "top": np.flatnonzero(nodes[:, 1] == 0.5 * MM)}
    for tag, found in boundary.items():
        assert np.array_equal(found, np.sort(shipped.mesh.boundary[tag])), tag
    assert digest(nodes) == digest(shipped.mesh.nodes) and digest(triangles) == digest(shipped.mesh.triangles)
    held, crossed = independent_hold(shipped.mesh, np.array([0.0, 0.0]), np.array([0.3 * MM, 0.0]))
    assert len(crossed) > 20 and len(held) > 20
    assert np.array_equal(shipped.held_nodes(), held) and np.array_equal(broken, held)
    args = shipped.solver_arguments
    assert args["split"] == "volumetric-deviatoric" and args["model"] == "AT2" and args["plane"] == "strain"
    assert args["length_scale"] == 0.1 * MM and args["critical_energy_release_rate"] == GC
    assert args["load_factors"] == FACTORS
    mine = engine_on(Mesh(nodes, triangles, boundary), broken)
    for key in ARRAYS:
        assert digest(getattr(mine, key)) == digest(getattr(shipped.solid, key)), key
    for key, theirs in (("displacement_history", "displacement"), ("damage_history", "damage"),
                        ("reaction_force_per_depth_history", "reaction_force_per_depth")):
        assert digest(getattr(mine, key)) == digest(saved[theirs]), key
    # the example runs its crack across the plate: the last step leaves a broken ligament
    assert shipped.solid.damage_history[0].max() == 1.0
    assert abs(shipped.reaction_by_boundary()["top"][-1, 1]) < 0.05 * abs(shipped.reaction_by_boundary()["top"][1, 1])


def test_s1_every_triangle_the_held_crack_crosses_is_broken_at_every_step(gate_run):
    _held, crossed = independent_hold(gate_run.mesh, np.array([0.0, 0.0]), np.array([0.3 * MM, 0.0]))
    nodes = np.unique(np.asarray(gate_run.mesh.triangles)[crossed])
    assert len(nodes) > 50 and np.all(gate_run.solid.damage_history[:, nodes] == 1.0)


# ------------------------------------------------------------------------------------------------ S2

def small_plate(unit="mm"):
    """The example at one load factor below cracking, with its numbers in mm or in m."""
    data = example()
    entry(data)["load_factors"] = {"values": [0.8]}
    if unit == "m":
        comp = data["geometry"]["components"]["plate"]
        comp["length_unit"] = "m"
        comp["domain"] = {k: v * MM for k, v in comp["domain"].items()}
        comp["features"][0]["points"] = [[x * MM for x in p] for p in comp["features"][0]["points"]]
        p = entry(data)
        p["length_scale"] = "0.0001 m"
        p["initial_cracks"] = [{"from": ["0 m", "0 m"], "to": ["0.0003 m", "0 m"]}]
        p["prescribed_displacement"]["top"]["y"] = "2.5e-06 m"
        data["mesh"] = {"element_size": "4.5e-05 m",
                        "controls": [{"select": {"provenance": "path.line"}, "near": "2e-05 m", "far": "4.5e-05 m",
                                      "refinement_distance": "0.00025 m"}]}
    return data


def test_s2_millimetres_and_metres_give_the_same_solution():
    a = run(Document.from_dict(small_plate("mm")), verbose=False)
    b = run(Document.from_dict(small_plate("m")), verbose=False)
    assert np.array_equal(a.mesh.triangles, b.mesh.triangles)
    for key in ("displacement_history", "reaction_force_per_depth_history"):
        x, y = getattr(a.solid, key), getattr(b.solid, key)
        assert np.abs(x - y).max() <= 1e-10 * np.abs(x).max(), key
    assert np.abs(a.solid.damage_history - b.solid.damage_history).max() <= 1e-10
    assert a.solver_arguments["length_scale"] == b.solver_arguments["length_scale"] == 1e-4


# ------------------------------------------------------------------------------------------------ S3

ELL = 1 * MM


def bar(model, factors, **extra):
    """A 0.5 x 0.25 mm bar (l = 1 mm), x held on the left, y on the bottom, the right end moved by L times each
    load factor: the load factor is the strain."""
    physics = {"type": "mechanics.phase_field_fracture2d", "plane": "stress", "crack_density": model,
               "split": "none", "length_scale": "1 mm",
               "prescribed_displacement": {"left": {"x": "0 mm"}, "bottom": {"y": "0 mm"}, "right": {"x": "0.5 mm"}},
               "load_factors": {"values": [float(f) for f in factors]}, "residual_stiffness": 0,
               "damage_tolerance": 1e-12, "energy_tolerance": 1e-14}
    physics.update(extra)
    return {"openphysics": "0.3", "name": "bar",
            "geometry": {"version": 1, "components": {"bar": {
                "dimension": "2d", "length_unit": "mm", "depth": None,
                "domain": {"xmin": 0, "xmax": 0.5, "ymin": 0, "ymax": 0.25},
                "background": {"material": "glass"}, "features": []}}},
            "materials": {"glass": {"youngs_modulus": "210 GPa", "poisson_ratio": 0,
                                    "critical_energy_release_rate": "2.7 kJ/m^2"}},
            "physics": {"bar": physics}, "mesh": {"element_size": "0.1 mm"}}


def critical_strain(model):
    return np.sqrt(GC / (3 * E * ELL)) if model == "AT2" else np.sqrt(3 * GC / (8 * E * ELL))


def homogeneous_damage(model, eps):
    if model == "AT2":
        return E * eps ** 2 * ELL / (E * eps ** 2 * ELL + GC)
    return max(0.0, 1 - 3 * GC / (8 * E * ELL * eps ** 2)) if eps > 0 else 0.0


@pytest.mark.parametrize("model", ["AT2", "AT1"])
def test_s3_the_homogeneous_bar_document_follows_the_closed_form(model):
    ec = critical_strain(model)
    path = (list(np.linspace(0, 4 * ec, 41)[1:]) + list(np.linspace(4 * ec, 0, 11)[1:])
            + list(np.linspace(0, 4.5 * ec, 21)[1:]))
    result = run(Document.from_dict(bar(model, path)), verbose=False)
    summary = result.summary()
    floor = (9 / 16) * np.sqrt(E * GC / (3 * ELL)) * 1e-6
    envelope = 0.0
    for k, eps in enumerate(path):
        envelope = max(envelope, homogeneous_damage(model, eps))
        sigma = (1 - envelope) ** 2 * E * eps
        force = summary["steps"][k]["reaction_force_per_depth"]["right"]["values"][0]
        assert abs(force / (0.25 * MM) - sigma) <= 1e-8 * max(abs(sigma), floor), (k, force, sigma)
        assert np.abs(result.solid.damage_history[k] - envelope).max() <= 1e-8


# ------------------------------------------------------------------------------------------------ S4

A = 0.3 * MM


def griffith_displacement(n=100, unit=1e-6):
    """U_c = U sqrt(Gc / J(U)) of the plate with a sharp notch (faces 1e-12 m apart, sharing the tip) on a uniform
    n x 2n grid, J from galerkin.fracture.crack_tip_integrals on the annulus 0.05 to 0.15 mm."""
    m = rectangle_mesh(1 * MM, 2 * MM, n, 2 * n)
    p = m.nodes.copy()
    p[:, 1] -= 1 * MM
    tri = m.triangles.copy()
    line = np.flatnonzero(np.isclose(p[:, 1], 0, atol=1e-12) & (p[:, 0] < A - 1e-12))
    tip = int(np.flatnonzero(np.isclose(p[:, 1], 0, atol=1e-12) & np.isclose(p[:, 0], A, atol=1e-12))[0])
    copies = {int(k): len(p) + i for i, k in enumerate(line)}
    p = np.vstack([p, p[line] + [0.0, 1e-12]])
    for t in np.flatnonzero(m.nodes[m.triangles].mean(axis=1)[:, 1] > 1 * MM):
        tri[t] = [copies.get(int(k), int(k)) for k in tri[t]]
    mesh = Mesh(p, tri, dict(m.boundary), dict(m.boundary_edges))
    solved = solve_elasticity(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain",
                              prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 1): unit})
    j = crack_tip_integrals(solved, mesh, position=tuple(mesh.nodes[tip]), crack_direction=(1.0, 0.0),
                            youngs_modulus=E, poisson_ratio=NU, plane="strain",
                            integration_annulus_radii=[(0.05 * MM, 0.15 * MM)]).j_integral[0]
    return unit * np.sqrt(GC / j)


@pytest.fixture(scope="module")
def u_c():
    return griffith_displacement()


def tip_advance(result):
    """The registered tip rule: the largest x of a node with damage >= 0.9 outside the held band, less a, in l
    (0 when no such node)."""
    held = np.zeros(len(result.mesh.nodes), dtype=bool)
    held[result.held_nodes()] = True
    hit = (result.damage >= 0.9) & ~held
    if not hit.any():
        return 0.0
    return (float(np.asarray(result.mesh.nodes)[hit, 0].max()) - A) / (0.06 * MM)


@pytest.mark.parametrize("model", ["AT2", "AT1"])
def test_s4_the_document_crack_runs_between_0_8_and_1_3_of_the_griffith_load(model, u_c):
    advance = {}
    for s in (0.8, 1.3):
        data = gate_document()
        p = entry(data)
        p.update(crack_density=model, split="none", load_factors={"values": [1.0]}, staggered_iteration_limit=20000)
        p["prescribed_displacement"]["top"]["y"] = f"{float(s * u_c / MM)!r} mm"
        advance[s] = tip_advance(run(Document.from_dict(data), verbose=False))
    assert advance[0.8] < 2 and advance[1.3] >= 2, advance


# ------------------------------------------------------------------------------------------------ S5

def no_engine(monkeypatch):
    def fail():
        raise AssertionError("the engine ran")
    monkeypatch.setattr(kind, "engine", fail)


@pytest.mark.parametrize("key", ["length_scale", "crack_density", "split", "plane", "load_factors",
                                 "prescribed_displacement"])
def test_s5_a_missing_required_key_is_refused_by_name(key):
    data = example()
    del entry(data)[key]
    assert ("E-KEY-MISSING", f"physics.crack.{key}") in codes(refused(data))


def test_s5_a_missing_toughness_is_refused_by_name():
    data = example()
    del data["materials"]["steel"]["critical_energy_release_rate"]
    assert codes(refused(data)) == [("E-KEY-MISSING", "materials.steel.critical_energy_release_rate")]


@pytest.mark.parametrize("key,value,code", [
    ("color", "red", "E-KEY-UNKNOWN"),
    ("length_scale", "1 Pa", "E-UNIT-DIMENSION"),
    ("length_scale", True, None),
    ("split", "tension", None),
    ("supports", {"bottom": "fixed"}, "E-CONTRACT"),
    ("body_force_density", ["0 N/m^3", "1 N/m^3"], "E-CONTRACT"),
    ("youngs_modulus", "1 GPa", "E-CONTRACT")])
def test_s5_unknown_keys_wrong_units_and_values_are_refused(key, value, code):
    data = example()
    entry(data)[key] = value
    found = codes(refused(data))
    assert found and all(path.startswith(f"physics.crack.{key}") for _code, path in found), found
    if code is not None:
        assert found[0][0] == code, found


def test_s5_a_split_in_plane_stress_and_a_second_material_are_refused():
    data = example()
    entry(data)["plane"] = "stress"
    assert codes(refused(data)) == [("E-CONTRACT", "physics.crack.split")]
    data = full_plate()
    comp = data["geometry"]["components"]["plate"]
    comp["features"].append({"name": "patch", "type": "rect", "x": 0.6, "y": 0.5, "w": 0.2, "h": 0.2,
                             "material": "glass"})
    data["materials"]["glass"] = dict(data["materials"]["steel"])
    assert codes(refused(data)) == [("E-CONTRACT", "materials")]


@pytest.mark.parametrize("crack,what", [
    ({"from": ["0 mm", "0 mm"], "to": ["1.2 mm", "0 mm"]}, "outside"),
    ({"from": ["0.5 mm", "0.5 mm"], "to": ["0.5 mm", "0.5 mm"]}, "a point")])
def test_s5_a_crack_outside_the_domain_or_of_no_length_is_refused_before_meshing(crack, what):
    data = example()
    entry(data)["initial_cracks"] = [crack]
    found = codes(refused(data))
    assert found[0][0] == "E-DOMAIN" and found[0][1].startswith("physics.crack.initial_cracks[0]"), (what, found)


def test_s5_too_many_cracks_or_load_factors_are_refused():
    data = example()
    entry(data)["initial_cracks"] = [{"from": ["0 mm", "0 mm"], "to": ["0.3 mm", "0 mm"]}] * 21
    assert codes(refused(data)) == [("E-DOMAIN", "physics.crack.initial_cracks")]
    data = example()
    entry(data)["load_factors"] = {"values": [1.0] * 501}
    assert codes(refused(data)) == [("E-DOMAIN", "physics.crack.load_factors")]


def void_plate(crack, extra_feature=None):
    data = full_plate()
    comp = data["geometry"]["components"]["plate"]
    comp["features"].append(extra_feature or {"name": "hole", "type": "circle", "cx": 0.5, "cy": 0.5, "r": 0.1,
                                              "material": None})
    entry(data)["initial_cracks"] = [crack]
    return data


@pytest.mark.parametrize("data,where", [
    (void_plate({"from": ["0.3 mm", "0.5 mm"], "to": ["0.7 mm", "0.5 mm"]}), "a void"),
    (void_plate({"from": ["0.2 mm", "0.3 mm"], "to": ["0.5 mm", "0.3 mm"]},
                {"name": "patch", "type": "rect", "x": 0.1, "y": 0.3, "w": 0.6, "h": 0.3, "material": "steel"}),
     "a region boundary"),
    (void_plate({"from": ["0.2 mm", "-1 mm"], "to": ["0.5 mm", "-1 mm"]}), "the body's boundary")])
def test_s5_a_crack_across_a_void_or_along_a_boundary_is_refused_before_the_solve(data, where, monkeypatch):
    no_engine(monkeypatch)
    found = codes(refused(data, run_it=True))
    assert found == [("E-DOMAIN", "physics.crack.initial_cracks[0]")], (where, found)


def test_s5_a_crack_that_touches_the_boundary_and_crosses_into_a_feature_of_its_material_is_taken():
    data = void_plate({"from": ["0 mm", "0.4 mm"], "to": ["0.5 mm", "0.4 mm"]},
                      {"name": "patch", "type": "rect", "x": 0.1, "y": 0.3, "w": 0.6, "h": 0.3, "material": "steel"})
    doc = Document.from_dict(data)
    doc.validate()
    mesh, _materials = kind.fracture2d_mesh(data)
    held, report = kind.crack_hold(doc, mesh)
    assert held and report[0]["crossed_triangles"] > 0


def test_s5_the_triangle_and_history_bounds_refuse_before_the_solve(monkeypatch):
    no_engine(monkeypatch)
    monkeypatch.setattr(kind, "MAXIMUM_TRIANGLES", 100)
    assert codes(refused(example(), run_it=True)) == [("E-DOMAIN", "mesh.element_size")]
    monkeypatch.setattr(kind, "MAXIMUM_TRIANGLES", 200_000)
    data = example()
    entry(data)["load_factors"] = {"values": [0.1 * k for k in range(1, 401)]}
    nodes = len(kind.fracture2d_mesh(data)[0].nodes)
    monkeypatch.setattr(kind, "MAXIMUM_HISTORY_BYTES", 400 * 5 * nodes * 8 - 1)
    exc = refused(data, run_it=True)
    assert codes(exc) == [("E-DOMAIN", "physics.crack.load_factors")] and "MB" in str(exc)


def resolution_bar(near, far):
    """The S3 bar 2 x 1 l, l = 1 mm, meshed at ``near`` mm on its left side graded to ``far`` mm at 1 mm, one load
    factor."""
    data = bar("AT2", [1e-4])
    comp = data["geometry"]["components"]["bar"]
    comp["domain"] = {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 1}
    entry(data)["prescribed_displacement"]["right"] = {"x": "2 mm"}
    data["mesh"] = {"element_size": f"{far} mm", "controls": [{"select": "left", "near": f"{near} mm",
                                                              "far": f"{far} mm", "refinement_distance": "1 mm"}]}
    return data


def longest_edge(mesh):
    c = np.asarray(mesh.nodes)[np.asarray(mesh.triangles)]
    return np.linalg.norm(c - np.roll(c, -1, axis=1), axis=2).max()


def test_s5_a_mesh_longer_than_half_the_length_scale_warns_and_one_with_no_fine_triangle_is_refused():
    data = resolution_bar(0.3, 0.6)
    ratio = longest_edge(kind.fracture2d_mesh(data)[0]) / ELL
    assert 0.5 < ratio <= 1.0, ratio                     # between the limit and the length scale
    doc = Document.from_dict(data)
    run(doc, verbose=False)
    found = [(d.code, d.path, d.message) for d in doc.diagnostics if d.code == "W-RESOLUTION"]
    assert [(c, p) for c, p, _m in found] == [("W-RESOLUTION", "mesh"), ("W-RESOLUTION", "physics.bar.load_factors")]
    assert "largest damage driving force" in found[1][2]      # the uniform bar can break in its coarse cells
    data = resolution_bar(0.3, 0.3)
    doc = Document.from_dict(data)
    run(doc, verbose=False)
    assert longest_edge(kind.fracture2d_mesh(data)[0]) <= 0.5 * ELL
    assert not [d for d in doc.diagnostics if d.code == "W-RESOLUTION"]
    data = example()
    data["mesh"] = {"element_size": "0.2 mm"}
    assert codes(refused(data, run_it=True)) == [("E-DOMAIN", "physics.crack.length_scale")]


def test_s5_a_step_that_leaves_a_coarse_damaged_triangle_warns_at_the_load_factors():
    data = gate_document()
    entry(data)["load_factors"] = {"values": [0.8]}
    data["mesh"]["controls"][0]["near"] = "0.032 mm"
    doc = Document.from_dict(data)
    run(doc, verbose=False)
    found = [(d.path, d.message) for d in doc.diagnostics if d.code == "W-RESOLUTION"]
    assert [path for path, _m in found] == ["mesh", "physics.crack.load_factors"]
    assert "load steps [0]" in found[1][1]


def test_s5_the_engine_warnings_reach_the_document_once_each():
    """The engine's warnings become diagnostics, each once: a crack run in one step that raises the load
    (W-LOAD-STEP) beside the coarse far field (W-RESOLUTION before and after the solve), and a length scale across
    the plate (W-LENGTH-SCALE)."""
    data = gate_document()
    entry(data)["load_factors"] = {"values": [1.6]}
    doc = Document.from_dict(data)
    with warnings.catch_warnings():
        warnings.simplefilter("error")                  # the engine's warnings are diagnostics, not Python warnings
        run(doc, verbose=False)
    found = [(d.code, d.path) for d in doc.diagnostics if d.code.startswith("W-")]
    assert sorted(found) == sorted([("W-RESOLUTION", "mesh"), ("W-RESOLUTION", "physics.crack.load_factors"),
                                    ("W-LOAD-STEP", "physics.crack.load_factors")]), found
    text = {d.code + " " + d.path: d.message for d in doc.diagnostics}
    assert "load steps [0]" in text["W-LOAD-STEP physics.crack.load_factors"]
    data = gate_document()
    entry(data)["load_factors"] = {"values": [0.1]}
    entry(data)["length_scale"] = "0.3 mm"
    doc = Document.from_dict(data)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        run(doc, verbose=False)
    found = [d for d in doc.diagnostics if d.code == "W-LENGTH-SCALE"]
    assert [(d.code, d.path) for d in found] == [("W-LENGTH-SCALE", "physics.crack.length_scale")]
    assert "tanh" in found[0].message


def test_s5_a_path_that_stops_at_its_first_factor_keeps_the_engine_warnings():
    """Review R3: the engine's warnings reach the document also when the path stops at its first load factor."""
    data = gate_document()
    entry(data)["load_factors"] = {"values": [1.6]}
    entry(data)["length_scale"] = "0.3 mm"
    entry(data)["staggered_iteration_limit"] = 1
    doc = Document.from_dict(data)
    with pytest.raises(DocumentError) as err:
        run(doc, verbose=False)
    assert err.value.code == "E-PATH-STOPPED"
    assert [d.path for d in doc.diagnostics if d.code == "W-LENGTH-SCALE"] == ["physics.crack.length_scale"]


def test_the_run_warnings_of_this_kind_fail_strict():
    """Review R4: the warnings this kind raises after its solve are refused under --strict."""
    from physmat.units import Diagnostic
    from simcase.cli import _late_exit
    for code in ("W-RESOLUTION", "W-LOAD-STEP", "W-LENGTH-SCALE", "W-CRACK-CLOSING", "W-BAND-LOCKING"):
        assert _late_exit([Diagnostic(code, "physics.crack.split", "a run warning")], True) == 3, code


def test_s5_a_path_that_stops_keeps_its_converged_steps(gate_run, tmp_path):
    data = gate_document()
    entry(data)["staggered_iteration_limit"] = 20                         # the cracking step needs about 100
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    exc = err.value
    assert (exc.code, exc.path) == ("E-PATH-STOPPED", "physics.crack.load_factors")
    assert "step 2" in str(exc) and kind.ADVICE in str(exc) and kind.SOLVER_ADVICE not in str(exc)
    partial = exc.partial
    assert not partial.complete and list(partial.solid.load_factor) == [0.4, 0.8]
    for key in ("displacement_history", "damage_history", "reaction_force_per_depth_history"):
        assert digest(getattr(partial.solid, key)) == digest(getattr(gate_run.solid, key)[:2]), key
    stopped = partial.summary()["stopped"]
    assert stopped["at_load_factor"]["value"] == 0.8 and stopped["target"]["value"] == 1.6
    partial.save(tmp_path / "partial")
    assert (tmp_path / "partial" / "fields.npz").is_file()
    entry(data)["staggered_iteration_limit"] = 1                          # the first step needs more than one
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    assert (err.value.code, getattr(err.value, "partial", None)) == ("E-PATH-STOPPED", None)
    assert "nothing is kept" in str(err.value)


@pytest.mark.parametrize("split,undamaged", [("spectral", True), ("none", False)])
def test_s5_a_compressed_body_with_the_spectral_split_stays_intact(split, undamaged):
    data = bar("AT2", [1.0], plane="strain", split=split)
    comp = data["geometry"]["components"]["bar"]
    comp["domain"] = {"xmin": 0, "xmax": 0.5, "ymin": 0, "ymax": 0.5}
    entry(data)["prescribed_displacement"] = {"left": {"x": "0 mm"}, "right": {"x": "0 mm"},
                                              "bottom": {"y": "0 mm"}, "top": {"y": "-2 um"}}
    result = run(Document.from_dict(data), verbose=False)
    # the spectral split's psi+ is zero but for the rounding of the in-plane strain on an unstructured mesh
    if undamaged:
        assert result.damage.max() <= 1e-20, result.damage.max()
    else:
        assert result.damage.min() >= 1e-6, result.damage.min()


# ------------------------------------------------------------------------------------------------ S6

def test_s6_saved_files_result_format_and_field_units(gate_run, tmp_path):
    out = gate_run.save(tmp_path / "run")
    assert sorted(p.name for p in Path(out).iterdir()) == ["fields.npz", "log.txt", "model.json", "summary.json"]
    summary = json.loads((Path(out) / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == "mechanics.phase_field_fracture2d-result-v1"
    assert summary["complete"] is True and len(summary["steps"]) == 3
    with np.load(Path(out) / "fields.npz", allow_pickle=False) as f:
        assert str(f["result_format"]) == summary["result_format"]
        assert str(f["field_layout"]) == summary["field_layout"]
        for name, (quantity, _location, _axis, _components) in kind.FIELDS.items():
            assert name in f.files, name
            if quantity is not None:
                assert summary["field_units"][name] == units.quantity(quantity).unit, name
    with pytest.raises(OSError):
        gate_run.save(tmp_path / "run")
    assert json.loads((Path(out) / "model.json").read_text(encoding="utf-8")) == gate_document()


def test_s6_the_reactions_by_boundary_sum_to_the_engines(gate_run):
    total = np.asarray(gate_run.solid.reaction_force_per_depth_history).sum(axis=1)
    by_name = gate_run.reaction_by_boundary()
    assert set(by_name) == {"bottom", "top"}
    scale = max(np.abs(v).max() for v in by_name.values())
    assert np.abs(sum(by_name.values()) - total).max() <= 1e-12 * scale
    steps = gate_run.summary()["steps"]
    for k, step in enumerate(steps):
        assert step["reaction_force_per_depth"]["top"]["values"] == list(by_name["top"][k])
        assert step["strain_energy_per_depth"]["value"] == gate_run.solid.strain_energy_per_depth[k]
        assert step["fracture_energy_per_depth"]["value"] == gate_run.solid.fracture_energy_per_depth[k]


def test_s6_a_depth_adds_the_totals():
    data = small_plate()
    data["geometry"]["components"]["plate"]["depth"] = "2 mm"
    step = run(Document.from_dict(data), verbose=False).summary()["steps"][0]
    assert step["fracture_energy"]["value"] == pytest.approx(step["fracture_energy_per_depth"]["value"] * 2e-3,
                                                             rel=1e-15)
    assert step["reaction_force"]["top"]["values"][1] == pytest.approx(
        step["reaction_force_per_depth"]["top"]["values"][1] * 2e-3, rel=1e-15)


def test_s5_a_step_that_fails_inside_the_damage_solve_says_the_limit_does_not_help(monkeypatch):
    from galerkin.phase_field_fracture2d import PhaseFieldConvergenceError

    def cycles(mesh, **arguments):
        n = len(mesh.nodes)
        raise PhaseFieldConvergenceError("load step 0 (factor 0.4): the damage active set cycles", step_index=0,
                                         load_factor=0.0, displacement=np.zeros((n, 2)), damage=np.zeros(n),
                                         iterate_damage=np.zeros(n))
    monkeypatch.setattr(kind, "engine", lambda: cycles)
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(example()), verbose=False)
    assert err.value.code == "E-PATH-STOPPED"
    assert kind.SOLVER_ADVICE in str(err.value) and kind.ADVICE not in str(err.value)


def test_s5_a_body_that_separates_under_a_traction_is_told_to_prescribe_a_displacement(monkeypatch):
    from galerkin.phase_field_fracture2d import PhaseFieldConvergenceError

    def separates(mesh, **arguments):
        n = len(mesh.nodes)
        raise PhaseFieldConvergenceError("load step 0 (factor 0.4): the body separated under the traction",
                                         step_index=0, load_factor=0.0, displacement=np.zeros((n, 2)),
                                         damage=np.zeros(n), iterate_damage=np.zeros(n))
    monkeypatch.setattr(kind, "engine", lambda: separates)
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(example()), verbose=False)
    assert err.value.code == "E-PATH-STOPPED" and kind.SEPARATION_ADVICE in str(err.value)


def test_accept_acknowledges_the_run_warnings_for_strict(tmp_path):
    """Review B2: physics.<n>.accept {code: reason} acknowledges this kind's warnings, so run --strict passes; without
    it the same run is refused under --strict."""
    from simcase.cli import main
    data = gate_document()
    entry(data)["load_factors"] = {"values": [0.1]}
    entry(data)["length_scale"] = "0.3 mm"
    path = tmp_path / "plain.json"
    path.write_text(json.dumps(data))
    assert main(["run", str(path), "-o", str(tmp_path / "plain"), "--strict"]) == 3
    entry(data)["accept"] = {"W-LENGTH-SCALE": "a band across the plate on purpose",
                             "W-RESOLUTION": "the far field is coarse on purpose"}
    doc = Document.from_dict(data)
    run(doc, verbose=False)
    found = [d for d in doc.diagnostics if d.code in ("W-LENGTH-SCALE", "W-RESOLUTION")]
    assert found and all(d.acknowledged for d in found)
    path = tmp_path / "accepted.json"
    path.write_text(json.dumps(data))
    assert main(["run", str(path), "-o", str(tmp_path / "accepted"), "--strict"]) == 0


def test_a_spectral_newton_stall_passes_the_engines_advice_on():
    """Review F1: the stop advice follows the engine's residual_stiffness advice rather than asking for a report."""
    advice = kind.stop_advice("the displacement subproblem did not converge in 50 Newton iterations; with split "
                              "'spectral' and residual_stiffness 1e-06 the broken band can stall Newton's method: "
                              "residual_stiffness 1e-4 converges on the shipped example")
    assert "1e-4" in advice and advice != kind.SOLVER_ADVICE


def test_an_initial_crack_is_held_as_long_as_written():
    """Review (crack length): the hold radius r reaches past an end inside the body, so the held crack would be r
    longer than written. The inner end is moved in by r: no held node projects beyond the written tip, and the hold
    reaches it (a node within r of it is held). The end on the boundary is not moved. A crack not longer than r is
    refused."""
    data = example()
    doc = Document.from_dict(data)
    mesh = kind.fracture2d_mesh(data)[0]
    held, report = kind.crack_hold(doc, mesh)
    nodes = np.asarray(mesh.nodes)[sorted(held)]
    r = report[0]["hold_radius"]
    assert report[0]["inner_ends_moved"] == 1
    assert nodes[:, 0].max() <= 0.3 * MM * (1 + 1e-9)             # nothing held beyond the written tip
    assert nodes[:, 0].max() >= 0.3 * MM - r                      # the hold reaches the tip
    assert nodes[:, 0].min() <= 1e-12                              # the end on the boundary is held to the edge
    short = example()
    entry(short)["initial_cracks"] = [{"from": ["0.2 mm", "0.25 mm"], "to": ["0.205 mm", "0.25 mm"]}]
    assert codes(refused(short, run_it=True)) == [("E-DOMAIN", "physics.crack.initial_cracks[0]")]


def test_a_crack_written_as_joined_pieces_is_held_like_one():
    """Recheck of the crack-length repair: an end that lies on another initial crack is a joint, not an end, and is
    not moved in. The example's crack written as two collinear pieces joined at 0.15 mm holds the same nodes as one
    piece."""
    data = example()
    mesh = kind.fracture2d_mesh(data)[0]
    one, _ = kind.crack_hold(Document.from_dict(data), mesh)
    two = example()
    entry(two)["initial_cracks"] = [{"from": ["0 mm", "0 mm"], "to": ["0.15 mm", "0 mm"]},
                                    {"from": ["0.15 mm", "0 mm"], "to": ["0.3 mm", "0 mm"]}]
    held, report = kind.crack_hold(Document.from_dict(two), mesh)
    assert held == one
    assert [r["inner_ends_moved"] for r in report] == [0, 1]


# ----------------------------------------------------------------------------- a crack that runs between two factors

def run_notes(result):
    return [d for d in result.doc.diagnostics if d.code == "I-CRACK-RUN"]


def at_factors(*values, **changes):
    data = gate_document()
    entry(data)["load_factors"]["values"] = list(values)
    entry(data).update(changes)
    return run(Document.from_dict(data), verbose=False)


def test_a_run_between_two_factors_is_told_with_a_bound_that_holds(gate_run):
    """The crack of the coarse steps runs between 0.8 and 1.6. In steps of 0.05 its reaction is larger than any the three factors store."""
    note, = run_notes(gate_run)
    assert (note.severity, note.path) == ("info", "physics.crack.load_factors")
    assert "between the load factors 0.8 and 1.6" in note.message
    tag, component, stored, ((before, after),), bound = kind.missed_peak(gate_run)
    # the two reactions balance: rounding picks the side
    assert tag in ("top", "bottom") and (component, before, after) == ("y", 0.8, 1.6)
    top = gate_run.reaction_by_boundary()["top"][:, 1]
    assert stored == pytest.approx(top.max(), rel=1e-9) and bound == pytest.approx(2 * top[1], rel=1e-12)
    fine = at_factors(0.4, 0.8, *np.arange(0.85, 1.61, 0.05).round(2).tolist())
    peak = fine.reaction_by_boundary()["top"][:, 1].max()
    assert 1.05 * stored < peak < bound
    assert run_notes(fine) == []                       # the steps of 6 % leave no more than 5 % open here


def test_a_crack_that_does_not_run_or_ran_before_is_not_told():
    assert run_notes(at_factors(0.4, 0.8, 0.0, 0.8)) == []


def test_a_run_in_the_first_step_is_bounded_by_the_unbroken_plate(gate_run):
    """No reaction is stored before it. After it the broken plate is loaded again without a word."""
    *_, ((before, after),), bound = kind.missed_peak(at_factors(1.6, 0.0, 1.6))
    assert (before, after) == (0.0, 1.6)
    # in AT2 the plate has softened a little at the first factor already
    assert bound == pytest.approx(4 * gate_run.reaction_by_boundary()["top"][0, 1], rel=0.05)
    assert bound > 4 * gate_run.reaction_by_boundary()["top"][0, 1]


def test_a_short_growth_that_softens_the_plate_is_told_and_a_traction_takes_the_bound_away(gate_run, monkeypatch):
    """The crack's length does not count alone: the reaction over the factor fell in the step, so the reaction passed a peak."""
    monkeypatch.setattr(kind, "steps_with_a_run", lambda result: [])
    *_, ((before, after),), bound = kind.missed_peak(gate_run)
    assert (before, after) == (0.8, 1.6) and bound > 0
    doc = Document.from_dict(gate_document())
    entry(doc.si)["traction"] = {"right": [1.0, 0.0]}
    monkeypatch.setattr(gate_run, "doc", doc)
    assert kind.missed_peak(gate_run)[3:] == ([(0.8, 1.6)], None)
    kind._note_runs(gate_run)
    assert "nothing bounds it" in run_notes(gate_run)[-1].message


def test_a_small_step_that_does_not_converge_costs_the_bound_and_not_the_result(monkeypatch):
    from galerkin.phase_field_fracture2d import PhaseFieldConvergenceError
    solve_with, small = kind.engine(), []

    def fails_when_small(mesh, **arguments):
        if len(arguments["load_factors"]) == 1 and abs(arguments["load_factors"][0]) < 0.01:
            small.append(arguments["load_factors"][0])
            raise PhaseFieldConvergenceError("no convergence", step_index=0, load_factor=0.0, displacement=None, damage=None, iterate_damage=None)
        return solve_with(mesh, **arguments)
    monkeypatch.setattr(kind, "engine", lambda: fails_when_small)
    result = at_factors(1.6)
    assert small == [pytest.approx(1.6e-3)] and kind.missed_peak(result)[3:] == ([(0.0, 1.6)], None)
    assert "nothing bounds it" in run_notes(result)[0].message


def test_the_bound_after_an_unloading_is_of_the_last_loaded_factor():
    result = at_factors(0.8, 0.0, 1.6)
    top = result.reaction_by_boundary()["top"][:, 1]
    assert kind.missed_peak(result)[3:] == ([(0.0, 1.6)], pytest.approx(2 * top[0], rel=1e-12))


def test_the_bound_is_of_the_reactions_in_every_direction():
    """Pulled up and sideways: what is largest after the run (x) is not what was largest before it (y)."""
    data = gate_document()
    entry(data)["prescribed_displacement"]["top"] = {"x": "10 um", "y": "3 um"}
    entry(data)["load_factors"]["values"] = [0.4, 2.0]
    result = run(Document.from_dict(data), verbose=False)
    before = np.abs(result.reaction_by_boundary()["top"][0])
    _tag, component, _top, steps, bound = kind.missed_peak(result)
    assert component == "x" and before[1] > 1.5 * before[0] and steps == [(0.4, 2.0)]
    assert bound == pytest.approx(5 * before[1], rel=1e-6)


def test_a_body_moved_by_tractions_alone_has_no_peak_to_miss(gate_run, monkeypatch):
    doc = Document.from_dict(gate_document())
    for components in entry(doc.si)["prescribed_displacement"].values():
        components.update(dict.fromkeys(components, 0.0))
    monkeypatch.setattr(gate_run, "doc", doc)
    assert kind.missed_peak(gate_run) is None
