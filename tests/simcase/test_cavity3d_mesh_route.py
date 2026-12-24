# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.cavity3d`` on a 3d component meshed by ``mesh.element_size`` (the mesh route), pull-request tier.

Pre-registered checks (fixed before implementation, 2026-12-04):

- QE2: four documents through the kind at h = 0.24 m, against ``build_mesh3d`` and the engine solver
  called directly with the same tags: (a) the unit cube, every wall PEC (``solve_cavity``); (b) the cube
  with an eps_r = 4 slab over its lower half (``solve_material_cavity``); (c) (a) with a magnetic wall on
  x0 (``solve_cavity`` with x0 left out of ``pec_faces``); (d) (b) with copper on z0. SHA-256 of the
  wavenumbers, frequencies and edge fields identical.
- A1: a conducting wall on a named selection that covers two tags (x0 and z0): after the carve every outer
  triangle carries exactly one tag; the tags together are the original outer boundary, by triangle count
  and by area within 1e-12; the solve equals the engine's on the carved tags (SHA-256).
- QE7: refusals in words before any solve (the solvers patched to fail if called).
- QE8: the free-edge bound of each solver: a mesh one edge over is refused before any solve, a mesh at the
  bound passes the check; a magnetic wall's edges count as free.

QE1 (every existing cavity test unchanged) is the existing files; QE3, QE4 and QE-M are in
``test_cavity3d_mesh_route_main.py`` (main only); QE6 is ``test_crosscheck_skfem_cavity3d_mesh_route.py``.
"""

import copy
import hashlib
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin  # noqa: E402
from simcase import Document, DocumentError, build_mesh3d, cavity_mesh, run  # noqa: E402

C0 = 299_792_458.0
EPS_SLAB = 4.0
SLAB = [{"name": "slab", "type": "box", "xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 0.5,
         "material": "dielectric"}]
DIELECTRIC = {"dielectric": {"relative_permittivity": EPS_SLAB}}


def frequency(k_squared):
    return C0 * math.sqrt(k_squared) / (2 * math.pi)


def cavity(features=(), boundary="pec", magnetic=None, materials=None, h=0.24, count=5, target=None,
           selections=None):
    comp = {"dimension": "3d", "length_unit": "m",
            "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1},
            "background": {"material": "physmat:vacuum"}, "features": copy.deepcopy(list(features))}
    if selections:
        comp["selections"] = selections
    entry = {"type": "em.cavity3d", "search": "near_target", "mode_count": count, "boundary": boundary,
             "target_frequency": f"{target if target is not None else frequency(math.pi ** 2)!r} Hz"}
    if magnetic is not None:
        entry["magnetic_walls"] = magnetic
    return {"openphysics": "0.3", "name": "unit cube cavity",
            "geometry": {"version": 1, "components": {"cavity": comp}},
            "materials": copy.deepcopy(materials or {}), "physics": {"em1": entry},
            "mesh": {"element_size": f"{h} m"}}


CASES = {
    "a": dict(),
    "b": dict(features=SLAB, materials=DIELECTRIC, count=6, target=frequency(0.5 * math.pi ** 2)),
    "c": dict(magnetic=["x0"], count=4, target=frequency(0.5 * math.pi ** 2)),
    "d": dict(features=SLAB, materials=DIELECTRIC, boundary={"electrical_conductivity": {"z0": "58 MS/m"}}, count=6,
              target=frequency(0.5 * math.pi ** 2)),
}


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.ascontiguousarray(np.asarray(a)).tobytes())
    return h.hexdigest()


def _cavity_sha(c):
    return _sha(c.wavenumber_squared, c.resonant_frequency, c.mass_normalized_electric_field_line_integral)


def _direct(case, mesh):
    target = CASES[case].get("target", frequency(math.pi ** 2))
    count = CASES[case].get("count", 5)
    if case in ("a", "c"):
        pec = None if case == "a" else sorted(t for t in mesh.tagged_faces if t != "x0")
        return galerkin.solve_cavity(mesh, pec_faces=pec, mode_count=count, target_frequency=target)
    eps = {"background": complex(1.0), "slab": complex(EPS_SLAB)}
    mu = {"background": complex(1.0), "slab": complex(1.0)}
    sigma = {"z0": 5.8e7} if case == "d" else None
    return galerkin.solve_material_cavity(mesh, relative_permittivity=eps, relative_permeability=mu,
                                          electrical_conductivity=sigma, mode_count=count, target_frequency=target)


@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin, "solve_cavity", boom)
    monkeypatch.setattr(galerkin, "solve_material_cavity", boom)


def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return err.value.code, err.value.path, errors[0].message


# ----------------------------------------------------------------------------- QE2

@pytest.mark.parametrize("case", list(CASES))
def test_qe2_the_kind_equals_the_engine_on_the_same_mesh(case):
    data = cavity(**CASES[case])
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    mesh = build_mesh3d(copy.deepcopy(data)).mesh
    direct = _direct(case, mesh)
    assert _cavity_sha(result) == _cavity_sha(direct)
    s = result.summary()
    assert s["mesh_route"] == "meshloom"
    assert s["field_layout"] == ("cavity3d-edge-v2" if case in ("a", "c") else "cavity3d-edge-complex-v2")
    walls = {t: w for t, w in s["walls"].items() if w != "pec"}
    assert walls == ({"x0": "pmc"} if case == "c" else
                     {"z0": {"value": 5.8e7, "unit": "S/m"}} if case == "d" else {})
    print("QE2", case, [round(float(abs(v)) / math.pi ** 2, 6) for v in result.wavenumber_squared])


# ----------------------------------------------------------------------------- A1

PAIR = {"floor_and_side": {"boundary": {"any": [{"provenance": "domain.x0"}, {"provenance": "domain.z0"}]}}}


def _a1():
    return cavity(features=SLAB, materials=DIELECTRIC, selections=PAIR, count=6,
                  boundary={"electrical_conductivity": {"floor_and_side": "58 MS/m"}},
                  target=frequency(0.5 * math.pi ** 2))


def _areas(nodes, faces):
    p = nodes[np.asarray(faces).reshape(-1, 3)]
    return 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)


def test_a1_a_wall_on_a_selection_over_two_tags_is_carved_without_loss():
    data = _a1()
    doc = Document.from_dict(copy.deepcopy(data))
    built = build_mesh3d(copy.deepcopy(data))
    mesh = built.mesh
    carved, tags = cavity_mesh.tagged_mesh(doc, mesh, built, ["floor_and_side"])
    assert tags == {"floor_and_side": "selection:floor_and_side"}
    original = np.sort(np.concatenate([np.asarray(f).reshape(-1, 3) for f in mesh.tagged_faces.values()]), axis=1)
    after = np.sort(np.concatenate([np.asarray(f).reshape(-1, 3) for f in carved.tagged_faces.values()]), axis=1)
    keys, counts = np.unique(after, axis=0, return_counts=True)
    assert np.all(counts == 1)                                        # every outer triangle carries one tag
    assert len(after) == len(original)
    assert np.array_equal(np.unique(original, axis=0), keys)
    area_before = _areas(mesh.nodes, original).sum()
    area_after = sum(_areas(mesh.nodes, f).sum() for f in carved.tagged_faces.values())
    assert abs(area_after - area_before) <= 1e-12 * area_before
    selected = _areas(mesh.nodes, carved.tagged_faces["selection:floor_and_side"]).sum()
    assert abs(selected - 2.0) <= 1e-12 * 2.0                         # the x0 and z0 faces of the unit cube
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    direct = galerkin.solve_material_cavity(
        carved, relative_permittivity={"background": complex(1.0), "slab": complex(EPS_SLAB)},
        relative_permeability={"background": complex(1.0), "slab": complex(1.0)},
        electrical_conductivity={"selection:floor_and_side": 5.8e7}, mode_count=6,
        target_frequency=frequency(0.5 * math.pi ** 2))
    assert _cavity_sha(result) == _cavity_sha(direct)
    assert "x0" not in result.summary()["walls"] and "z0" not in result.summary()["walls"]


# ----------------------------------------------------------------------------- QE7

MAGNETIC_WORDS = ("physics.em1.magnetic_walls: a magnetic wall is available only in an empty cavity with perfect "
                  "walls; this model has materials or lossy walls")


@pytest.mark.parametrize("change, code, path, words", [
    (dict(features=SLAB, materials=DIELECTRIC, magnetic=["x0"]), "E-CONTRACT", "physics.em1.magnetic_walls",
     MAGNETIC_WORDS),
    (dict(boundary={"electrical_conductivity": {"z0": "58 MS/m"}}, magnetic=["x0"]), "E-CONTRACT",
     "physics.em1.magnetic_walls", MAGNETIC_WORDS),
    (dict(features=SLAB, materials=DIELECTRIC, boundary={"electrical_conductivity": {"slab.z1": "58 MS/m"}}),
     "E-CONTRACT", "physics.em1.boundary.electrical_conductivity.slab.z1", "A wall needs an outer face; slab.z1 is inside"),
    (dict(features=SLAB, materials=DIELECTRIC, magnetic=["slab.z1"]), "E-CONTRACT", "physics.em1.magnetic_walls[0]",
     "A magnetic wall needs an outer face; slab.z1 is inside"),
    (dict(magnetic=["nowhere"]), "E-SELECTION-UNKNOWN", "physics.em1.magnetic_walls[0]", None),
    (dict(boundary={"electrical_conductivity": {"x0": "58 MS/m"}}, magnetic=["x0"]), "E-CONTRACT",
     "physics.em1.magnetic_walls[0]", "physics.em1.magnetic_walls[0]: 'x0' is also a conducting wall; give each face "
     "one kind of wall"),
    (dict(features=[{"name": "rod", "type": "cylinder", "cx": 0.5, "cy": 0.5, "r": 0.2, "zmin": 0, "zmax": 1,
                     "material": "dielectric"}], materials=DIELECTRIC), "E-CONTRACT", "geometry.components.cavity",
     "geometry.components.cavity: a cavity meshed by mesh.element_size takes boxes and slab layers; cylinders and "
     "spheres are not taken yet"),
    (dict(features=[dict(SLAB[0], material=None)]), "E-CONTRACT", "geometry.components.cavity.features[0].material",
     "geometry.components.cavity.features[0].material: a cavity meshed by mesh.element_size takes no void "
     "(material null) yet"),
])
def test_qe7_refusals_in_words_before_any_solve(change, code, path, words, no_solve):
    got = _refusal(lambda: run(Document.from_dict(cavity(**change)), verbose=False))
    print("QE7", got)
    assert got[:2] == (code, path)
    if words is not None:
        assert got[2].startswith(words) or got[2] == words


@pytest.mark.parametrize("first, second", [("x0", "skin"), ("skin", "x0"), ("x0", "side")])
def test_two_conductivities_of_one_wall_face_are_refused(first, second, no_solve):
    """The faces where the slab meets x0 are part of ``x0``; the later name took them from the first without a word."""
    selections = {"skin": {"boundary": {"between": ["slab", "exterior"]}}, "side": {"boundary": "domain.x0"}}
    code, path, words = _refusal(lambda: run(Document.from_dict(cavity(
        features=SLAB, materials=DIELECTRIC, selections=selections,
        boundary={"electrical_conductivity": {first: "58 MS/m", second: "1 MS/m"}})), verbose=False))
    assert (code, path) == ("E-CONTRACT", f"physics.em1.boundary.electrical_conductivity.{second}")
    assert f"{second!r} shares mesh faces with {first!r}; give each face one conductivity" in words


def test_one_conductivity_under_two_names_is_that_of_their_faces():
    """Two names that agree on their shared faces leave nothing to decide (review of 2026-12-23)."""
    selections = {"side": {"boundary": "domain.x0"}, "again": {"boundary": "domain.x0"}, **PAIR}

    def quality(*names):
        result = run(Document.from_dict(cavity(
            features=SLAB, materials=DIELECTRIC, selections=selections, count=2, target=frequency(0.5 * math.pi ** 2),
            boundary={"electrical_conductivity": dict.fromkeys(names, "58 MS/m")})), verbose=False)
        return result.summary()["quality_factor"]["values"]
    for names in (("x0", "side"), ("side", "x0"), ("side", "again")):
        assert quality(*names) == pytest.approx(quality("x0"), rel=1e-9)
    for names in (("floor_and_side", "side"), ("x0", "floor_and_side"), ("side", "floor_and_side")):
        assert quality(*names) == pytest.approx(quality("floor_and_side"), rel=1e-9)


def test_magnetic_walls_named_twice_are_one_wall():
    selections = {"side": {"boundary": "domain.x0"}, "again": {"boundary": "domain.x0"}, **PAIR}

    def frequencies(*names):
        result = run(Document.from_dict(cavity(selections=selections, magnetic=list(names), count=2)), verbose=False)
        return np.asarray(result.resonant_frequency)
    assert frequencies("side", "again") == pytest.approx(frequencies("x0"), rel=1e-9)
    assert frequencies("x0", "floor_and_side") == pytest.approx(frequencies("x0", "z0"), rel=1e-9)


def test_qe7_a_missing_target_and_both_mesh_keys_are_refused():
    data = cavity()
    del data["physics"]["em1"]["target_frequency"]
    code, path, _ = _refusal(lambda: Document.from_dict(data).validate())
    assert (code, path) == ("E-KEY-MISSING", "physics.em1.target_frequency")
    both = cavity()
    both["mesh"]["subdivision_count"] = [4, 4, 4]
    code, path, words = _refusal(lambda: Document.from_dict(both).validate())
    assert (code, path) == ("E-CONTRACT", "mesh.subdivision_count")
    assert words == ("mesh.subdivision_count: a cavity meshed by mesh.element_size takes no subdivision_count; "
                     "give one of the two")


def test_qe7_gain_is_refused_as_on_the_box_route():
    data = cavity(features=SLAB, materials={"dielectric": {"relative_permittivity": {"re": 4.0, "im": -0.1}}})
    code, path, _ = _refusal(lambda: Document.from_dict(data).validate())
    assert (code, path) == ("E-GAIN", "materials.dielectric.relative_permittivity.im")


def test_qe7_magnetic_walls_on_the_box_route_are_refused():
    from simcase import examples
    data = copy.deepcopy(examples.EXAMPLES["cavity_box"])
    data["physics"]["em1"]["magnetic_walls"] = ["x0"]
    code, path, _ = _refusal(lambda: Document.from_dict(data).validate())
    assert (code, path) == ("E-CONTRACT", "physics.em1.magnetic_walls")


# ----------------------------------------------------------------------------- QE8

@pytest.mark.parametrize("case, which", [("a", "real"), ("b", "complex")])
def test_qe8_one_edge_over_the_bound_is_refused_before_any_solve(case, which, monkeypatch, no_solve):
    data = cavity(**CASES[case])
    mesh = build_mesh3d(copy.deepcopy(data)).mesh
    free = cavity_mesh.free_edges(mesh)
    monkeypatch.setitem(cavity_mesh.MAXIMUM_FREE_EDGES, which, free - 1)
    code, path, words = _refusal(lambda: run(Document.from_dict(copy.deepcopy(data)), verbose=False))
    assert (code, path) == ("E-MESH-COUNT", "mesh.element_size")
    limits = cavity_mesh.MAXIMUM_FREE_EDGES
    other = "complex" if which == "real" else "real"
    named = {"real": "an empty perfect-walled cavity", "complex": "a cavity with materials or lossy walls"}
    assert words == (f"mesh.element_size: {free:,} free edges; the limit is {free - 1:,} for {named[which]} "
                     f"({limits[other]:,} for {named[other]}). Use a larger mesh.element_size.")
    monkeypatch.setitem(cavity_mesh.MAXIMUM_FREE_EDGES, which, free)
    assert cavity_mesh.check_size(mesh, which) == free                # at the bound: the check passes


def test_qe8_the_ruled_bounds_and_their_counting():
    assert cavity_mesh.MAXIMUM_FREE_EDGES == {"real": 85_000, "complex": 45_000}
    data = cavity(**CASES["c"])
    mesh = build_mesh3d(copy.deepcopy(data)).mesh
    tets = np.asarray(mesh.tets)
    edges = np.unique(np.sort(tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2), axis=1), axis=0)

    def held(tags):
        faces = np.concatenate([np.asarray(mesh.tagged_faces[t]).reshape(-1, 3) for t in tags])
        return len(np.unique(np.sort(faces[:, [[0, 1], [1, 2], [0, 2]]].reshape(-1, 2), axis=1), axis=0))
    walls = [t for t in mesh.tagged_faces if t != "x0"]
    assert cavity_mesh.free_edges(mesh, {"x0"}) == len(edges) - held(walls)       # x0's edges stay free
    assert cavity_mesh.free_edges(mesh) == len(edges) - held(list(mesh.tagged_faces))
    assert cavity_mesh.free_edges(mesh, {"x0"}) > cavity_mesh.free_edges(mesh)
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    assert result.summary()["free_edges"] == cavity_mesh.free_edges(mesh, {"x0"})
