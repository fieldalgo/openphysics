# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.cohesive3d``: 3D cohesive-zone delamination documents.

Registered before the implementation (2026-12-23), never loosened:
- C1: every array of a run, and of the fields.npz the command line writes, has the SHA-256 of the engine called by the
  test on the saved mesh with SI numbers the test writes itself.
- C2: twice in one process and once in a new process: bit-identical.
- C3: the refusals, by code and path, before any solve.
- C4: the same mesh 100 mm further: force and damage within 1e-9.
- C5: the quantity, unit, components and location of every array.
- C6: splitting the mesh (tests/galerkin/test_cohesive_zone3d.py).
- C7: the engine's warnings reach the caller, the log and the summary.
- C8: the summary gives the delaminated length of each strip and its growth from the drawn crack.
- D2: external work - strain energy = dissipated energy within 1 % of the external work at the last step.
- D5: unloading: the damage never falls, and the force returns within 1e-6.
- D6: the document written in metres and in millimetres: arrays within 1e-9.
D1 and D3 at 1.5 mm (propagation loads against 3D fracture mechanics) are the slow tests of
test_mechanics_cohesive3d_propagation.py. D1 at 1 mm, D4 and the halved steps of D2 take up to two hours each; they were
run once and are reported in docs/packages/simcase/mechanics_cohesive3d.md.
"""

from __future__ import annotations

import copy
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.cohesive_zone3d as engine_module  # noqa: E402
from simcase import Document, run  # noqa: E402
from simcase import mechanics_cohesive3d as kind  # noqa: E402
from simcase.diagnostics import DocumentError  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = {n: ROOT / "examples" / "simcase" / f"cohesive3d_{n}.json"
            for n in ("double_cantilever_beam", "end_loaded_split")}
P, C = ("physics", "peel"), ("geometry", "components", "beam")
STEPS = [0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.25, 0, 0.25, 0.5, 0.55]
TOP, BACK = 10, 14


def example(name="double_cantilever_beam") -> dict:
    return json.loads(EXAMPLES[name].read_text(encoding="utf-8"))


def changed(d, path, value) -> dict:
    at = d
    for key in path[:-1]:
        at = at[key]
    if value is KeyError:
        del at[path[-1]]
    else:
        at[path[-1]] = value
    return d


def short(steps=(0.05, 0.1, 0.15)) -> dict:
    return changed(example(), (*P, "control_displacement"), {"unit": "mm", "values": list(steps)})


def solve(d):
    return run(Document.from_dict(copy.deepcopy(d)), verbose=False)


def shas(arrays) -> dict:
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in arrays.items()}


@pytest.fixture(scope="module")
def peel():
    return solve(example())


@pytest.fixture(scope="module")
def three_steps():
    return solve(short())


GROW_AND_CLOSE = [0.1, 0.25, 0.4, 0.1]                                  # the crack grows, then the arms close again


@pytest.fixture(scope="module")
def grown():
    return solve(short(GROW_AND_CLOSE))


# ----------------------------------------------------------------------------- C1, C2, C5

def engine(saved, tags, steps) -> dict:
    """The engine on the saved mesh, in SI numbers written here. The faces of the two arm ends and the held faces are
    the run's (their order fixes the last bit of the load); the test checks by position that they are the right ones."""
    from galerkin.mesh3d import Mesh3D
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    # a run's tag is the JSON list of the document's names on its faces
    tags = {(json.loads(k) or ["free"])[0] if k.startswith("[") else k: v for k, v in tags.items()}
    corners = saved["tetrahedra"][:, :4]
    nodes = saved["node_coordinates"][:corners.max() + 1]
    faces = {k: np.asarray(v)[:, :3] for k, v in tags.items()}
    for tag, axis, at, low in (("upper_end", 0, 0.0, 1.5e-3), ("lower_end", 0, 0.0, 0.0), ("x1", 0, 16e-3, None),
                               ("y0", 1, 0.0, None)):
        q = nodes[faces[tag]]
        area = np.linalg.norm(np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]), axis=1).sum() / 2
        assert np.allclose(q[..., axis], at, atol=1e-12)
        assert area == pytest.approx({"upper_end": 4.5e-6, "lower_end": 4.5e-6, "x1": 9e-6, "y0": 48e-6}[tag])
        if low is not None:
            assert q[..., 2].min() == pytest.approx(low, abs=1e-12) and np.ptp(q[..., 2]) == pytest.approx(1.5e-3)
    mesh = QuadraticMesh3D.from_mesh(Mesh3D(nodes, corners, regions=np.zeros(len(corners), dtype=int),
                                            region_names=["aluminium"], tagged_faces=faces))
    crack = nodes[saved["interface_lower_faces"][:, :3]].mean(axis=1)[:, 0] < 6e-3
    law = engine_module.CohesiveLaw3D(cohesive_stiffness=1e16, cohesive_normal_strength=15e6,
                                      cohesive_shear_strength=21.2e6, mode_i_fracture_energy=300.0,
                                      mode_ii_fracture_energy=600.0)
    from physmat.units import q
    pattern = {("upper_end", 2): 1.0, ("lower_end", 2): -1.0}
    s = engine_module.solve_cohesive_zone_3d(
        mesh, youngs_modulus=70e9, poisson_ratio=0.3, cohesive_interface=("interface_lower", "interface_upper"),
        cohesive_law=law, prescribed_displacement={("x1", 0): 0.0, ("x1", 1): 0.0, ("x1", 2): 0.0, ("y0", 1): 0.0},
        load_pattern=pattern, control_pattern=pattern,
        control_displacement=[q(f"{v} mm", "displacement") for v in steps], initial_damage=crack.astype(float))
    return {k: np.asarray(getattr(s, k), dtype=saved[k].dtype) for k in saved if hasattr(s, k)}


@pytest.mark.filterwarnings("ignore:load step:RuntimeWarning")       # large steps, for a short test
def test_c1_c2_run_command_line_and_engine_have_one_sha(grown, tmp_path):
    d, source, out = short(GROW_AND_CLOSE), tmp_path / "d.json", tmp_path / "out"
    arrays = grown.arrays()
    assert arrays["damage"][-1].min(axis=1).sum() > 1.01 * grown.initial_damage.sum()
    assert shas(solve(d).arrays()) == shas(arrays)
    source.write_text(json.dumps(d), encoding="utf-8")
    subprocess.run([sys.executable, "-m", "simcase", "run", str(source), "-o", str(out)],
                   check=True, capture_output=True, cwd=ROOT)
    with np.load(out / "fields.npz") as f:
        saved = {k: f[k] for k in f.files if k not in ("result_format", "field_layout", "metadata_json")}
    assert shas(saved) == shas(arrays)
    direct = shas(engine(saved, grown.mesh.tagged_faces, GROW_AND_CLOSE))
    assert direct == {k: v for k, v in shas(arrays).items() if k in direct}
    assert len(arrays) == len(direct) + 10       # the rest: the mesh, the interface, the initial damage and the strips
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["force"]["values"] == arrays["force"].tolist() and summary["complete"] is True


@pytest.mark.filterwarnings("ignore:load step:RuntimeWarning")       # one large step, for a short test
def test_a_run_whose_first_step_softens_nothing_is_saved(tmp_path):
    """While nothing softens there is no zone to count elements across: infinity in the array, null in the summary."""
    peel = solve(short([0.002, 0.1]))
    count = peel.arrays()["softening_zone_element_count"]
    assert np.isinf(count[0]) and np.isfinite(count[1])
    out = peel.save(tmp_path / "out")
    with np.load(out / "fields.npz") as f:
        assert np.array_equal(f["softening_zone_element_count"], count)
    text = (out / "summary.json").read_text(encoding="utf-8")
    assert "Infinity" not in text and json.loads(text)["softening_zone_element_count"] == [None, count[1]]


def test_solving_on_a_kept_mesh_reports_its_steps_and_can_be_cancelled(three_steps):
    from simcase import build_thermal3d_mesh, solve_cohesive3d
    document = Document.from_dict(short())
    mesh, calls = build_thermal3d_mesh(document), []
    r = solve_cohesive3d(document, mesh, verbose=False, on_step=lambda *a: calls.append(a))
    assert calls == [(1, 3), (2, 3), (3, 3)] and shas(r.arrays()) == shas(three_steps.arrays())
    # what the caller raises comes back as it is, also when it looks like one of the engine's own errors
    for error in (ValueError("mine"), engine_module.CohesiveConvergenceError("mine", 2)):
        def cancel(done, count):
            if done == 1:
                raise error
        with pytest.raises(type(error)) as caught:
            solve_cohesive3d(document, mesh, verbose=False, on_step=cancel)
        assert caught.value is error


def test_example_files_are_the_examples_python_lists():
    from simcase.examples import EXAMPLES as listed
    for name in EXAMPLES:
        assert listed[f"cohesive3d_{name}"] == example(name)


UNITS = {**{k: "m" for k in ("node_coordinates", "control_displacement", "load_point_displacement", "displacement",
                             "interface_separation", "strip_edges", "delaminated_length",
                             "delaminated_length_increase", "process_zone_length")},
         **{k: "J" for k in ("dissipated_energy", "external_work", "strain_energy")},
         **{k: "m^2" for k in ("delaminated_area", "process_zone_area")},
         **{k: "1" for k in ("initial_damage", "damage", "mean_damage", "iteration_count", "substep_count",
                             "dissipation_control_substep_count", "softening_zone_element_count")}, "force": "N", "interface_traction": "Pa"}


def test_c5_the_names_units_components_and_places_of_the_arrays(peel):
    summary, arrays = peel.summary(), peel.arrays()
    n, e, s = peel.mesh.num_nodes, len(peel.initial_damage), len(STEPS)
    assert summary["field_units"] == UNITS
    assert set(arrays) - set(UNITS) == {"tetrahedra", "tetrahedron_regions", "interface_lower_faces",
                                        "interface_upper_faces", "interface_axes"}       # indices and directions
    components = {k: v for k, v in summary["field_components"].items() if v is not None}
    local, xyz = ["sliding_1", "sliding_2", "opening"], ["x", "y", "z"]
    assert components == {"node_coordinates": xyz, "displacement": xyz, "interface_separation": local,
                          "interface_traction": local}
    assert (arrays["displacement"].shape, arrays["damage"].shape) == ((n, 3), (s, e, 3))
    assert summary["field_locations"]["delaminated_length"] == "steps_strips"
    # the physical meaning of the components: the arms open along z, and the traction ahead of the crack pulls
    last = arrays["interface_separation"][peel.initial_damage == 1]
    assert last[..., 2].max() > 20 * np.abs(last[..., :2]).max()
    tip = arrays["interface_traction"][(arrays["damage"][-1] > 0).any(axis=1) & (peel.initial_damage == 0)]
    assert 0.5 * 15e6 < tip[..., 2].max() <= 15e6 * (1 + 1e-9)
    assert np.allclose(arrays["interface_axes"][:, 2], [0, 0, 1], atol=1e-12)


# ----------------------------------------------------------------------------- C4, C8, D2, D5, D6

@pytest.mark.filterwarnings("ignore:load step:RuntimeWarning")       # large steps, for a short test
def test_c4_the_answer_does_not_depend_on_the_position(grown):
    from galerkin.mesh3d import Mesh3D
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    here = grown
    m = here.mesh.linear_mesh
    there = QuadraticMesh3D.from_mesh(Mesh3D(m.nodes + [0.1, -0.1, 0.1], m.tets.copy(), regions=m.regions,
                                             region_names=m.region_names, tagged_faces=m.tagged_faces))
    s = engine_module.solve_cohesive_zone_3d(there, **here.solver_arguments)
    assert np.allclose(s.force, here.solution.force, rtol=1e-9, atol=0)
    assert np.max(np.abs(s.damage - here.solution.damage)) <= 1e-9


def test_c8_the_strips_of_the_front(peel):
    arrays, front = peel.arrays(), peel.summary()["front"]
    length, growth = arrays["delaminated_length"], arrays["delaminated_length_increase"]
    assert np.allclose(arrays["strip_edges"], np.linspace(0, 3e-3, 5), rtol=1e-12)
    assert np.allclose(length - growth, 6e-3, rtol=1e-12) and np.all(growth[0] == 0)     # the drawn 6 mm in each strip
    # the strips share out the whole delaminated area
    assert np.allclose(length @ np.diff(arrays["strip_edges"]), arrays["delaminated_area"], rtol=1e-12)
    zone = arrays["process_zone_length"] @ np.diff(arrays["strip_edges"])
    assert np.allclose(zone, arrays["process_zone_area"], rtol=1e-12, atol=1e-18)
    assert front["growth_axis"] == "x" and front["width_axis"] == "y" and growth[-1].min() > 4e-3
    assert front["delaminated_length_increase"]["values"] == growth[-1].tolist()
    assert front["front_spread"]["values"] == np.ptp(length, axis=1).tolist()
    assert peel.summary()["delaminated_area_increase"]["values"][0] == 0


def test_the_strips_cut_triangles_exactly():
    """One triangle with corners at y = 0, 0 and 2 (area 1): of its area 7/16 lies below 0.5, 5/16 in 0.5 to 1."""
    nodes = np.array([[0, 0, 0], [1, 0, 0], [0, 2, 0.0], [1, 2, 0]])
    strips = kind.Strips(nodes, np.array([[0, 1, 2], [1, 3, 2]]), "x", 4, "front")
    assert np.allclose(strips.shares, np.array([[7, 5, 3, 1], [1, 3, 5, 7]]) / 16, rtol=1e-14)
    assert np.allclose(strips.length(np.array([1.0, 1.0])), 1.0, rtol=1e-14)
    assert np.allclose(strips.length(np.array([1.0, 0.0])), np.array([7, 5, 3, 1]) / 8, rtol=1e-14)


def test_d2_d5_energy_balance_and_unloading(peel):
    s = peel.solution
    assert np.abs(peel.relative_energy_imbalance[-1]) <= 0.01 and s.dissipated_energy[-1] > 0
    assert peel.summary()["relative_energy_imbalance"] == peel.relative_energy_imbalance.tolist()
    assert peel.summary()["warnings"] == []
    assert np.diff(s.damage, axis=0).min() >= 0 and s.delaminated_area[TOP] > 3e-3 * 8e-3
    assert abs(s.force[BACK] / s.force[TOP] - 1) <= 1e-6


@pytest.mark.filterwarnings("ignore:load step:RuntimeWarning")       # large steps, for a short test
def test_d6_metres_and_millimetres_give_one_answer(three_steps):
    d = short()
    c = d["geometry"]["components"]["beam"]
    c["length_unit"] = "m"
    c["domain"] = {k: v / 1000 for k, v in c["domain"].items()}
    for f in c["features"]:
        f.update({k: v / 1000 for k, v in f.items() if k[1:] in ("min", "max")})
    changed(d, (*P, "control_displacement"), {"unit": "um", "values": [50, 100, 150]})
    d["mesh"]["element_size"] = "0.0015 m"
    here, there = three_steps.arrays(), solve(d).arrays()
    for key, value in here.items():
        scale = np.abs(value).max() if value.size else 0.0
        assert there[key].shape == value.shape and np.abs(there[key] - value).max(initial=0) <= 1e-9 * scale, key


def test_the_answer_does_not_depend_on_the_names_of_the_boundaries():
    """Any text is a name: ones that look like a joined pair, like no name, or like the interface's own tags."""
    plain, odd = short([0.02, 0.05]), short([0.02, 0.05])
    new = {"upper_end": "a+b", "lower_end": "a", "x1": "unnamed", "y0": "interface_lower"}
    for d, names in ((plain, {k: k for k in new}), (odd, new)):
        tags = d["geometry"]["components"]["beam"]["boundary_tags"]
        for entry in tags:
            entry["tag"] = names[entry["tag"]]
        if d is odd:
            tags += [{"tag": names[k], "select": {"boundary": k}} for k in ("x1", "y0")]
        for key in ("supports", "load_pattern", "control_pattern"):
            d["physics"]["peel"][key] = {names[k]: v for k, v in d["physics"]["peel"][key].items()}
    here, there = solve(plain), solve(odd)
    assert shas(there.arrays()) == shas(here.arrays())
    assert here.summary()["mesh"]["boundary_tags"] == ["lower_end", "upper_end", "x1", "y0"]
    assert there.summary()["mesh"]["boundary_tags"] == ["a", "a+b", "interface_lower", "unnamed"]


# ----------------------------------------------------------------------------- C3

def _box(name, x0, x1, z0, z1):
    return {"name": name, "type": "box", "xmin": x0, "xmax": x1, "ymin": 0, "ymax": 3, "zmin": z0, "zmax": z1,
            "material": "aluminium"}


THIRD = [_box("lower", 0, 10, 0, 1.5), _box("patch", 10, 16, 0, 1.5), _box("cracked", 0, 6, 1.5, 3),
         _box("bonded", 6, 16, 1.5, 3)]
APART = [_box("lower", 0, 16, 0, 1), _box("middle", 0, 16, 1, 2), _box("cracked", 0, 6, 2, 3), _box("bonded", 6, 16, 2, 3)]
STEPPED = [_box("lower", 0, 16, 0, 1.5), _box("under", 10, 16, 1.5, 2), _box("cracked", 0, 6, 1.5, 3),
           _box("bonded", 6, 16, 1.5, 3), _box("under", 10, 16, 1.5, 2)]
I = (*P, "interface")
REFUSALS = {
    "one region on both sides": ((*I, "upper_regions"), ["lower", "bonded"], "E-CONTRACT",
                                 "physics.peel.interface.upper_regions"),
    "an unknown region": ((*I, "upper_regions"), ["bnded"], "E-SELECTION-UNKNOWN",
                          "physics.peel.interface.upper_regions"),
    "no region": ((*I, "lower_regions"), [], "E-KEY-MISSING", "physics.peel.interface.lower_regions"),
    "no interface": (I, KeyError, "E-KEY-MISSING", "physics.peel.interface"),
    "layers that do not touch": ((*C, "features"), APART, "E-CONTRACT", "physics.peel.interface"),
    "a third region at the interface": ((*C, "features"), THIRD, "E-CONTRACT", "physics.peel.interface"),
    "a crack of a region of the wrong side": ((*P, "initial_cracks"), [{"lower_region": "cracked",
                                                                       "upper_region": "bonded"}],
                                              "E-SELECTION-UNKNOWN", "physics.peel.initial_cracks[0].lower_region"),
    "a crack twice": ((*P, "initial_cracks"), [{"lower_region": "lower", "upper_region": "cracked"}] * 2,
                      "E-CONTRACT", "physics.peel.initial_cracks[1]"),
    "a crack over the whole interface": ((*P, "initial_cracks"), [{"lower_region": "lower", "upper_region": u}
                                                                  for u in ("cracked", "bonded")],
                                         "E-DOMAIN", "physics.peel.initial_cracks"),
    "imposed motion": ((*P, "prescribed_displacement"), {"z0": {"z": "1 mm"}}, "E-CONTRACT",
                       "physics.peel.prescribed_displacement.z0.z"),
    "a free body": ((*P, "supports"), {"y0": "roller"}, "E-CONTRACT", "physics.peel.supports"),
    "a load on a support": ((*P, "load_pattern"), {"x1": {"z": 1}}, "E-CONTRACT", "physics.peel.load_pattern.x1.z"),
    "a control on a roller": ((*P, "control_pattern"), {"y0": {"y": 1}}, "E-CONTRACT",
                              "physics.peel.control_pattern.y0.y"),
    "a load of zeros": ((*P, "load_pattern"), {"upper_end": {"z": 0}}, "E-KEY-MISSING", "physics.peel.load_pattern"),
    "a load on an unknown boundary": ((*P, "load_pattern"), {"end": {"z": 1}}, "E-SELECTION-UNKNOWN",
                                      "physics.peel.load_pattern.end"),
    "no steps": ((*P, "control_displacement"), {"unit": "mm", "values": []}, "E-DOMAIN",
                 "physics.peel.control_displacement"),
    "501 steps": ((*P, "control_displacement"), {"unit": "mm", "values": [0.1] * 501}, "E-DOMAIN",
                  "physics.peel.control_displacement"),
    "a law that does not soften": ((*I, "mode_i_fracture_energy"), "0.001 N/m", "E-DOMAIN",
                                   "physics.peel.interface.mode_i_fracture_energy"),
    "an exponent below 1": ((*I, "mixed_mode_exponent"), 0.5, "E-DOMAIN",
                            "physics.peel.interface.mixed_mode_exponent"),
    "strips along the normal": ((*P, "front", "growth_axis"), "z", "E-CONTRACT", "physics.peel.front.growth_axis"),
    "51 strips": ((*P, "front", "strip_count"), 51, "E-DOMAIN", "physics.peel.front.strip_count"),
    "a mesh past the limit": (("mesh", "element_size"), "0.35 mm", "E-MESH-COUNT", "mesh.element_size"),
    "a traction": ((*P, "traction"), {"upper_end": ["0 MPa", "0 MPa", "1 MPa"]}, "E-CONTRACT",
                   "physics.peel.traction"),
    "a plane": ((*P, "plane"), "strain", "E-CONTRACT", "physics.peel.plane"),
    "an element order": ((*P, "element_order"), 1, "E-CONTRACT", "physics.peel.element_order"),
    "no poisson ratio": (("materials", "aluminium", "poisson_ratio"), KeyError, "E-PROPERTY-MISSING",
                         "materials.aluminium.poisson_ratio"),
}


@pytest.mark.parametrize("name", REFUSALS)
def test_c3_refusals_come_before_any_solve(name, monkeypatch):
    def solved(*_a, **_k):
        raise AssertionError("the engine was called")
    monkeypatch.setattr(engine_module, "solve_cohesive_zone_3d", solved)
    path, value, code, where = REFUSALS[name]
    d = changed(example(), path, value)
    with pytest.raises((DocumentError, ValueError)) as caught:
        solve(d)
    assert (getattr(caught.value, "code", None), getattr(caught.value, "path", None)) == (code, where), \
        str(caught.value)


# ----------------------------------------------------------------------------- C7 and a stopped path

def test_c7_the_engines_warnings_reach_the_caller_the_log_and_the_summary():
    with pytest.warns(RuntimeWarning, match="load step 0 .* smaller steps"):
        r = solve(short([0.4]))
    assert len(r.summary()["warnings"]) == 1 and r.summary()["warnings"][0].startswith("load step 0 ")
    assert any(line.lstrip().startswith("warning: load step 0") for line in r.log)


def test_a_crack_the_mesh_cannot_show_reaches_the_summary():
    """200 times the strength: nothing softens at 0.4 mm, where the example's own crack has grown."""
    d = short([0.4])
    d["physics"]["peel"]["interface"].update(cohesive_normal_strength="3000 MPa", cohesive_shear_strength="4240 MPa",
                                             cohesive_stiffness="4e11 MPa/mm")
    r = solve(d)
    assert r.solution.dissipated_energy[-1] == 0
    message, = r.summary()["warnings"]
    assert message.startswith("nothing of the interface softens, but at load step 0 ")
    assert ["nothing of the interface softens" in n["message"] for n in r.summary()["diagnostics"] if n["code"] == "W-ENGINE"] == [True]


@pytest.mark.filterwarnings("ignore:load step:RuntimeWarning")       # large steps, for a short test
def test_a_path_that_stops_keeps_its_converged_steps(three_steps, monkeypatch, tmp_path, capsys):
    """The engine is made to fail at step 3: the error carries the first three steps, bit for bit, and the command
    line saves them and names the control displacement."""
    from galerkin._cohesive import LoadPath
    from simcase.cli import main
    real = LoadPath.advance

    def failing(self, index, start, target):
        if index == 3:
            raise engine_module.CohesiveConvergenceError("load step 3 did not converge", 3)
        return real(self, index, start, target)
    monkeypatch.setattr(LoadPath, "advance", failing)
    d = short([0.05, 0.1, 0.15, 0.2])
    with pytest.raises(DocumentError) as caught:
        solve(d)
    assert (caught.value.code, caught.value.path) == ("E-PATH-STOPPED", "physics.peel.control_displacement")
    assert shas(caught.value.partial.arrays()) == shas(three_steps.arrays())
    assert caught.value.partial.summary()["stopped"]["target"]["value"] == pytest.approx(2e-4)
    source, out = tmp_path / "d.json", tmp_path / "out"
    source.write_text(json.dumps(d), encoding="utf-8")
    assert main(["run", str(source), "-o", str(out), "--quiet"]) == 2
    assert "stopped at control displacement 0.00015 m (target 0.0002 m)" in capsys.readouterr().err
    assert json.loads((out / "summary.json").read_text(encoding="utf-8"))["complete"] is False


@pytest.mark.filterwarnings("ignore:load step:RuntimeWarning")       # large elements, for a short test
def test_a_path_that_separates_a_loose_arm_stops_there():
    """Only the lower layer is held: once the interface is open everywhere the upper one could be anywhere."""
    d = short([round(0.008 * k, 3) for k in range(1, 31)])
    boxes = [_box("lower", 0, 4, 0, 1.5), _box("cracked", 0, 1, 1.5, 3), _box("bonded", 1, 4, 1.5, 3)]
    changed(d, (*C, "features"), boxes)
    changed(d, (*C, "domain", "xmax"), 4)
    changed(d, (*C, "boundary_tags"), KeyError)
    changed(d, (*P, "front"), KeyError)
    changed(d, (*P, "supports"), {"lower.z0": "fixed"})
    for key in ("load_pattern", "control_pattern"):
        changed(d, (*P, key), {"cracked.z1": {"z": 0.25}, "bonded.z1": {"z": 0.75}})
    with pytest.raises(DocumentError, match="separates a part of the body that no support holds") as caught:
        solve(d)
    assert caught.value.code == "E-PATH-STOPPED" and "np.float64" not in str(caught.value)
    assert "End the path before the parts separate" in str(caught.value) and "Refine" not in str(caught.value)
    kept = caught.value.partial
    a = kept.arrays()
    assert not kept.complete and 0.2e-3 < a["control_displacement"][-1] < 0.24e-3
    assert np.abs(a["displacement"]).max() < 1e-3 and (a["damage"][-1] < 1).any()
    # up to there the upper layer turns about its last joined edge, and the force falls towards zero
    assert 0 < a["force"][-1] < 1e-2 * a["force"].max() and np.all(np.diff(a["force"][10:]) < 0)


def test_an_interface_that_is_not_flat_runs_without_strips_only(monkeypatch):
    """The upper layer reaches down past the end of the lower one's step: two faces normal to z and one normal to x."""
    boxes = [_box("lower", 0, 16, 0, 1), _box("step", 0, 10, 1, 1.5), _box("cracked", 0, 6, 1.5, 3),
             _box("bonded", 6, 16, 1.5, 3), _box("tongue", 10, 16, 1, 1.5)]
    d = changed(short([0.02]), (*C, "features"), boxes)
    changed(d, (*I, "lower_regions"), ["lower", "step"])
    changed(d, (*I, "upper_regions"), ["cracked", "bonded", "tongue"])
    changed(d, (*P, "initial_cracks"), [{"lower_region": "step", "upper_region": "cracked"}])
    changed(d, (*P, "load_pattern"), {"upper_end": {"z": 1}})
    changed(d, (*P, "control_pattern"), {"upper_end": {"z": 1}})
    with pytest.raises(DocumentError, match="plane interface") as caught:
        solve(d)
    assert (caught.value.code, caught.value.path) == ("E-CONTRACT", "physics.peel.front")
    r = solve(changed(d, (*P, "front"), KeyError))
    assert r.solution.force[0] > 0 and "front" not in r.summary() and "strip_edges" not in r.arrays()
    assert r.summary()["interface"]["area"]["value"] == pytest.approx(3e-3 * 16.5e-3, rel=1e-12)
