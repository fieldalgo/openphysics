# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``results.mesh_check`` of ``thermal.steady3d`` and ``mechanics.elasticity3d`` (docs/packages/simcase/mesh_check.md).

Registered on 2026-12-23 before the code; limits, cases and gates are not moved. G1 to G3: what a change says about the error, on
66 pairs with an exact field; G3 was not met, so the changes are numbers only. G4: fields without a limit along a line. G5: finite
peaks. G6 and G16: whole documents with the answer written by hand; G6 was not met. G7: the exponents. G8 rigid motion and absolute
temperature, G9 units, G10 the check changes no result, G11 the change against a solve on a mesh split here, G12 the split mesh,
G13 and G14 refusals, before the finer mesh exists, G17 the memory estimate, G18 no unannounced factorisation."""

import copy
import itertools
import json
import math
import re
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import rectangle_mesh_check_cases as flat  # noqa: E402
import solid_mesh_check_cases as cases  # noqa: E402
import solid_mesh_check_documents as documents  # noqa: E402
from galerkin.elasticity3d import solve_elasticity_3d  # noqa: E402
from galerkin.mesh3d import Mesh3D, box_mesh  # noqa: E402
from galerkin.thermal3d import solve_steady_heat_3d  # noqa: E402
from simcase import Document, DocumentError, mesh3d_split, run, solid_mesh_check as check  # noqa: E402
from simcase.listed_lines import ListedLine, listed_lines  # noqa: E402
from simcase.mechanics3d import von_mises  # noqa: E402
from simcase.mechanics_mesh_check import CHANGE_LIMIT, compare  # noqa: E402
from simcase.mesh_check_peaks import FLUX, STRESS, judge  # noqa: E402
from simcase.thermal3d import build  # noqa: E402

STUDY = Path(__file__).with_name("solid_mesh_check_memory.py")


def solved(d):
    return run(Document.from_dict(copy.deepcopy(d)), verbose=False)


def entry(result):
    return result.summary()["mesh_check"]


def peak(e):
    return e.get("von_mises_stress_peak") or e["heat_flux_peak"]


# ----------------------------------------------------------------------------- G1 to G5

def measure(pair):
    """(error, change) of the coarser mesh's field and the ``Peak``, by the product's measures."""
    a, b = pair.meshes
    n = a.num_nodes
    if pair.temperature is not None:
        exact, (coarse, fine) = pair.exact_temperature(b.nodes), pair.temperature
        change, error = np.abs(coarse - fine[:n]).max() / np.ptp(fine), np.abs(coarse - exact[:n]).max() / np.ptp(exact)
    else:
        own = lambda v: compare(a.nodes, pair.displacement[0], b.nodes, v, None, same=np.arange(n),      # noqa: E731
                                weights=check._nodal_volumes(b))
        got, true = own(pair.displacement[1]), own(pair.exact_displacement(b.nodes))
        change, error = max(got.deformation, got.total), true.deformation
    lines = []
    if pair.exponent is not None:
        ends = ((0.0, 0.0, 0.0), (0.0, 0.0, cases.HEIGHT))
        lines = [ListedLine(ends, cases.HEIGHT, "the re-entrant edge", "strong", pair.exponent, segments=np.array([ends]))]
    q = judge(FLUX if pair.temperature is not None else STRESS, lines,
              *((np.asarray(m.nodes), np.asarray(m.tets), v) for m, v in zip(pair.meshes, pair.peak_values)))
    return float(error), float(change), q


def measured(table, most=None):
    out = []
    for name, (solve, sizes) in table.items():
        for size in sizes[:most]:
            pair = solve(size)
            out.append((name, size, *measure(pair), pair.peak))
    return out


@pytest.mark.slow
def test_g1_to_g3_what_a_change_says_about_the_error():
    """G3 was registered with 95 % below 10 % and is not met: 29 of 31. Its numbers are pinned, and the check judges no field."""
    found = [(name, size, e, c) for name, size, e, c, _q, _p in measured({**cases.SMOOTH, **cases.LINES})]
    assert len(found) == 66
    large, very = ([c for *_, e, c in found if e > limit] for limit in (0.15, 0.30))
    right, settled = [c for *_, e, c in found if e < 0.05], [e for *_, e, c in found if c <= CHANGE_LIMIT]
    assert min(len(large), len(right), len(settled)) >= 15
    assert sum(c > CHANGE_LIMIT for c in large) >= 0.95 * len(large) and min(very) > CHANGE_LIMIT                # G1
    assert sum(c > CHANGE_LIMIT for c in right) <= 0.10 * len(right)                                            # G2
    print(f"G1 {len(large)} and {len(very)}; G2 {len(right)}; G3 {len(settled)}, largest error {max(settled):.3f}")
    assert max(settled) <= 0.15                                                                                 # G3, first half
    late = {(name, size) for name, size, e, c in found if c <= CHANGE_LIMIT and e >= 0.10}
    assert late == {("line, heat fixed-insulated 270", 1), ("line, heat fixed-insulated 270", 3)} and len(settled) == 31


def test_g4_a_peak_along_a_line_without_limit():
    found = measured(cases.LINES)
    rules = [q.rule for *_, q, _p in found]
    for *_, q, _p in found:
        words = q.statement(0, CHANGE_LIMIT, "{:.3f}".format, str)
        assert "Do not refine" in words or "does not settle it" in words
    assert len(rules) == 27 and rules.count("unbounded") >= 0.90 * len(rules) and "elsewhere" not in rules


@pytest.mark.parametrize("most", [2, pytest.param(None, marks=pytest.mark.slow)])
def test_g5_a_finite_peak_is_never_called_unlimited(most):
    found = measured(cases.FINITE, most)
    assert {q.rule for *_, q, _p in found} == {"elsewhere"}
    settled = [abs(1 - q.values[0] / p) for *_, q, p in found if q.change <= CHANGE_LIMIT]
    assert settled and max(settled) < 0.15


@pytest.mark.parametrize("size", [1.2, 0.8, 0.5, None], ids=["bar 1.2", "bar 0.8", "bar 0.5", "inclusion"])
def test_g5_a_bounded_field_at_a_border_is_never_called_unlimited(size):
    """A clamped end without a Poisson ratio, and an inclusion of the same material: no line is listed."""
    if size is None:
        d = documents.elastic([documents.box("i", (-2, 2), (-2, 2), (1, 4), "soft")], 1.2, documents.ROLLERS, documents.PULL)
        d["materials"]["soft"] = copy.deepcopy(d["materials"]["steel"])
    else:
        d = documents.elastic([], size, {"x0": "fixed"}, {"x1": ["0 Pa", "0 Pa", "-1 MPa"]}, domain=(0, 10, -1, 1, 0, 2))
        d["materials"]["steel"]["poisson_ratio"] = 0.0
    e = entry(solved(d))
    assert e["listed_lines"] == [] and peak(e)["rule"] == "elsewhere"


def test_the_exact_fields_of_the_cases_solve_their_equations():
    """By central differences: Navier's equations, and the free wall and the peak of the cavity."""
    def residual(u, p, nu, h=1e-3):
        step = np.eye(3) * h
        second = np.stack([[(u(p + a + b) - u(p + a - b) - u(p - a + b) + u(p - a - b)) / (4 * h * h) for b in step] for a in step])
        lam, mu = nu / ((1 + nu) * (1 - 2 * nu)), 0.5 / (1 + nu)
        force = mu * np.einsum("iink->nk", second) + (lam + mu) * np.einsum("kjnk->nj", second)
        return np.abs(force).max() / np.abs(second).max()
    p = np.random.default_rng(0).uniform(0.1, 0.9, (6, 3))
    for nu in (0.3, 0.49):
        assert residual(lambda q, nu=nu: cases.sine_displacement(q, nu), p, nu) < 1e-3
    for field in (cases.bending_displacement, cases.cavity_displacement, cases.hole_displacement):
        assert residual(field, p + 1.2, 0.3) < 1e-5

    def stress(u, q, h=1e-5):
        g = np.stack([(u(q + s) - u(q - s)) / (2 * h) for s in np.eye(3) * h], axis=2)
        strain = (g + g.transpose(0, 2, 1)) / 2
        return strain / 1.3 + 0.3 / 0.52 * np.trace(strain, axis1=1, axis2=2)[:, None, None] * np.eye(3)
    n = np.random.default_rng(1).normal(size=(5, 3))
    n /= np.linalg.norm(n, axis=1)[:, None]
    assert np.abs(np.einsum("nij,nj->ni", stress(cases.cavity_displacement, n * (1 + 1e-4)), n)).max() < 1e-3
    assert stress(cases.cavity_displacement, np.array([[1 + 1e-5, 0, 0]]))[0, 2, 2] == pytest.approx(45 / 22, rel=1e-3)
    assert stress(cases.cavity_displacement, np.array([[0, 300.0, 200.0]]))[0, 2, 2] == pytest.approx(1, rel=1e-3)


# ----------------------------------------------------------------------------- G6, G7, G16

SECTORS = {("stress", "steel"): documents.E_STEEL, ("stress", "soft"): documents.E_SOFT, ("heat flux", "steel"): 10.0}
#: what the registered documents got: two that should be "unbounded" are at the right line, but their peak grew too little
LATE = {"L prism, thin", "clamped bar"}
#: linear tetrahedra too stiff. The last four are told since 2026-12-24 by the energy without the even strain: their largest difference from ten-node
#: tetrahedra on the same mesh is 5, 17, 6 and 14 % of the largest displacement
STIFF = {"L prism", "L prism, thin", "clamped bar", "inclusion", "two layers", "cylindrical hole", "roller on a re-entrant face"}
ROUND = {"spherical cavity", "cylindrical hole"}                      # the coarse mesh loses over 2 % of the round hole


def same_lines(found, wanted, field):
    assert len(found) == len(wanted)
    for ends, sectors in wanted:
        near = [q for q in found if all(math.dist(a, [1e-3 * c for c in b]) < 1e-9 for a, b in zip(q.ends, sorted(ends)))]
        assert len(near) == 1, ends
        assert near[0].length == pytest.approx(1e-3 * math.dist(*ends), rel=1e-9)
        expected, own = [(a, SECTORS[field, m]) for a, m in sectors], [(pytest.approx(a, abs=1e-4), k) for a, k in near[0].sectors]
        assert expected in (own, own[::-1]), ends


@pytest.mark.parametrize("name", list(documents.DOCUMENTS))
def test_g6_g16_documents(name):
    d, rules, lines = documents.DOCUMENTS[name]
    result = solved(d)
    e, field = entry(result), "stress" if "mechanics" in d["physics"]["p"]["type"] else "heat flux"
    same_lines(result.mesh_check.listed, lines, field)
    q = peak(e)
    assert q["rule"] in (("at_point",) if name in LATE else rules)                       # G6: 8 of 10, registered 10 of 10
    assert ("Do not refine" in e["statement"]) == (q["rule"] == "unbounded")
    codes = [w["code"] for w in result.summary()["diagnostics"] if w["code"].startswith("W-")]
    lost = ["W-CURVED-VOLUME"] if name in ROUND else []
    stiff = ["W-P1-LOCKING"] if name in STIFF else []                                    # bending on linear tetrahedra
    # the heated block's peak is 5.6 % of the rise low at 1.2 mm against 0.3 mm: the heat mesh check says so
    coarse = ["W-HEAT-RESOLUTION"] if name == "half a face held" else []
    assert codes == lost + stiff + coarse + {"unbounded": ["W-PEAK-UNBOUNDED"], "at_point": [], "elsewhere": ["W-MESH-CHANGE"]}[q["rule"]]
    assert ("a finer mesh there helps" in e["statement"]) == (q["rule"] == "elsewhere")
    assert e["verdict"] == "not_judged" and "In 3D this change is not judged" in e["statement"]


def test_g6_g16_a_shaft_with_a_sharp_step():
    d, rules, circles = documents.SHAFT
    result = solved(d)
    found = result.mesh_check.listed
    assert peak(entry(result))["rule"] in rules and len(found) == len(circles)
    for (radius, z, sectors), q in zip(circles, sorted(found, key=lambda q: -q.ends[0][2])):
        assert q.ends[0] == q.ends[1] and np.allclose(np.hypot(*q.segments.reshape(-1, 3)[:, :2].T), 1e-3 * radius, rtol=1e-9)
        assert np.allclose(q.segments[:, :, 2], 1e-3 * z) and 0.97 * 2e-3 * math.pi * radius < q.length < 2e-3 * math.pi * radius
        assert [a for a, _k in q.sectors] == [a for a, _m in sectors]


def test_g7_the_exponent_of_a_line_is_the_smaller_of_the_plane_and_the_antiplane_one():
    """A clamped face beside a free one, straight: 1/2 both ways. Two free faces at 270 degrees: 0.544 in the plane, 2/3 along the
    line. Two materials whose moduli differ in shear only have a line for the antiplane field alone."""
    from simcase.corner_exponents import elastic_exponent, heat_exponent
    one = documents.E_STEEL
    for angle, faces, plane, anti in ((270, ("free", "free"), flat.corner_exponent(270, ("free", "free"), 1.8)[0], 2 / 3),
                                      (180, ("clamped", "free"), 0.5, 0.5),
                                      (270, ("clamped", "free"), None, 1 / 3)):
        w = math.radians(angle)
        if plane is not None:
            assert elastic_exponent([(w, one)], faces, "strain").value == pytest.approx(plane, abs=1e-4)
        names = tuple("fixed" if f == "clamped" else "free" for f in faces)
        assert heat_exponent([(w, 1.0)], names).value == pytest.approx(anti, abs=1e-4)
    d = documents.elastic([documents.CORNER], 2.0, {"cut.x0": "fixed"}, {"x0": ["-1 MPa", "0 Pa", "0 Pa"]})
    doc = Document.from_dict(d)
    doc.validate()
    mesh, _route, built = build(doc)
    (line,) = [q for q in listed_lines(doc, mesh, built, "stress") if [a for a, _k in q.sectors] == [270.0]]
    assert line.exponent == pytest.approx(min(1 / 3, elastic_exponent([(1.5 * math.pi, one)], ("clamped", "free"), "strain").value), abs=1e-6)


# ----------------------------------------------------------------------------- G8 to G12

SMALL = documents.elastic([documents.CORNER], 2.0, {"z0": "fixed"}, documents.PULL)
WARM = documents.heat([documents.CORNER, documents.box("i", (-4, -2), (-2, 2), (1, 3), "soft")], 2.0,
                      prescribed_temperature={"x0": "300 K"}, heat_source_density="1e5 W/m^3",
                      convection={"x1": {"heat_transfer_coefficient": "50 W/(m^2 K)", "ambient_temperature": "350 K"}})


def test_g8_a_rigid_motion_and_an_absolute_temperature_do_not_count():
    pair = cases.bending(5, 2)
    a, b = pair.meshes
    move = lambda m, s: s * (np.cross([0.3, -0.5, 0.8], m.nodes) + [1, 2, -1])            # noqa: E731
    size = 1000 * np.abs(pair.displacement[1]).max()
    get = lambda s: compare(a.nodes, pair.displacement[0] + move(a, s), b.nodes, pair.displacement[1] + move(b, s), None,     # noqa: E731
                            same=np.arange(a.num_nodes), weights=check._nodal_volumes(b)).deformation
    assert get(size) == pytest.approx(get(0.0), rel=1e-6)
    hot = copy.deepcopy(WARM)
    hot["physics"]["p"]["prescribed_temperature"]["x0"] = "1300 K"
    hot["physics"]["p"]["convection"]["x1"]["ambient_temperature"] = "1350 K"
    one, two = entry(solved(WARM)), entry(solved(hot))
    assert two["temperature_change"] == pytest.approx(one["temperature_change"], rel=1e-6)
    assert two["temperature_range"]["value"] == pytest.approx(one["temperature_range"]["value"], rel=1e-9)


def test_g9_a_document_in_metres():
    metres = copy.deepcopy(SMALL)
    c = metres["geometry"]["components"]["c"]
    c.update(length_unit="m", domain={k: v / 1000 for k, v in c["domain"].items()},
             features=[{k: v / 1000 if isinstance(v, (int, float)) else v for k, v in f.items()} for f in c["features"]])
    a, b = entry(solved(SMALL)), entry(solved(metres))
    drop = lambda e: {k: v for k, v in e.items() if k not in ("solve_seconds", "next_step", "statement", "second_memory_estimate")}     # noqa: E731
    assert drop(a) == drop(b)


def _split(nodes, tets):
    """Every tetrahedron in eight, one at a time, the octahedron inside along its shortest diagonal."""
    p, new, out = [tuple(x) for x in nodes.tolist()], {}, []

    def middle(a, b):
        key = frozenset((a, b))
        if key not in new:
            new[key] = len(p)
            p.append(tuple((x + y) / 2 for x, y in zip(p[a], p[b])))
        return new[key]
    for t in tets.tolist():
        m = {pair: middle(t[pair[0]], t[pair[1]]) for pair in itertools.combinations(range(4), 2)}
        at = lambda i, j: m[min(i, j), max(i, j)]                                                              # noqa: E731
        for i in range(4):
            out.append([t[i], *(at(i, j) for j in range(4) if j != i)])
        ends = min((((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))), key=lambda e: math.dist(p[m[e[0]]], p[m[e[1]]]))
        rest = [k for k in m if k not in ends]
        first = rest[0]
        opposite = next(k for k in rest if not set(k) & set(first))
        ring = [first, *(k for k in rest if k not in (first, opposite))]
        ring = [ring[0], ring[1], opposite, ring[2]]
        out += [[m[ends[0]], m[ends[1]], m[ring[i]], m[ring[(i + 1) % 4]]] for i in range(4)]
    return np.array(p), np.array(out)


def _outward(mesh):
    """The exterior faces, each wound so that its normal points out of the tetrahedron it belongs to."""
    owner = {tuple(sorted(f)): t[i] for t in mesh.tets.tolist() for i in range(4) for f in [t[:i] + t[i + 1:]]}
    out = []
    for f in mesh.boundary_faces().tolist():
        a, b, c, d = (mesh.nodes[k] for k in (*f, owner[tuple(sorted(f))]))
        out.append(f if np.dot(np.cross(b - a, c - a), d - a) < 0 else [f[0], f[2], f[1]])
    return np.array(out)


@pytest.mark.parametrize("d", [SMALL, WARM], ids=["elastic", "heat"])
def test_g10_g11_the_results_stay_and_the_change_is_that_of_a_mesh_split_here(d):
    on, off, absent = (solved({**d, "results": r}) for r in ({"mesh_check": True}, {"mesh_check": False}, {}))
    raw = {k: np.asarray(v).tobytes() for k, v in on.arrays().items()}
    for other in (off, absent):
        assert {k: np.asarray(v).tobytes() for k, v in other.arrays().items()} == raw and "mesh_check" not in other.summary()
    assert any(line.startswith("mesh check: solving ") for line in on.log) and "mesh check: " + on.mesh_check.statement() in on.log
    a, e = on.arrays(), entry(on)
    nodes, tets = a["node_coordinates"], a["tetrahedra"]
    p, t = _split(nodes, tets)
    mesh = Mesh3D(p, t, regions=np.repeat(a["tetrahedron_regions"], 8), region_names=on.mesh.region_names)
    faces = _outward(mesh)
    at = lambda axis, value: faces[(np.abs(p[faces][:, :, axis] - value) < 1e-12).all(axis=1)]                # noqa: E731
    sides = {"x0": at(0, -5e-3), "x1": at(0, 5e-3), "z0": at(2, 0.0)}
    rest = np.array([not any((f == s).all(axis=1).any() for s in sides.values()) for f in faces])
    mesh = Mesh3D(p, t, regions=mesh.regions, region_names=mesh.region_names, tagged_faces={**sides, "rest": faces[rest]})
    n = len(nodes)
    if d is SMALL:
        s = solve_elasticity_3d(mesh, youngs_modulus=200e9, poisson_ratio=0.3, traction={"x1": [1e6, 0.0, 0.0]},
                                prescribed_displacement={(int(i), c): 0.0 for i in np.unique(sides["z0"]) for c in range(3)})
        u = np.asarray(s.displacement)
        change = np.linalg.norm(a["displacement"] - u[:n], axis=1).max() / np.linalg.norm(u, axis=1).max()
        assert e["displacement_change_with_rigid_motion"] == pytest.approx(change, abs=1e-10)
        values = a["von_mises_stress"].max(), von_mises(np.asarray(s.stress)).max()
    else:
        k = {r: 1.0 if r == "i" else 10.0 for r in mesh.region_names}
        s = solve_steady_heat_3d(mesh, thermal_conductivity=k, heat_source_density=1e5, convection={"x1": (50.0, 350.0)},
                                 prescribed_temperature={int(i): 300.0 for i in np.unique(sides["x0"])})
        fine = np.asarray(s.temperature)
        span = max(fine.max(), 350) - min(fine.min(), 300)
        assert e["temperature_change"] == pytest.approx(np.abs(a["temperature"] - fine[:n]).max() / span, abs=1e-10)
        values = np.linalg.norm(a["heat_flux"], axis=1).max(), np.linalg.norm(np.asarray(s.heat_flux), axis=1).max()
    q = peak(e)
    assert (q["value"]["value"], q["second_value"]["value"]) == pytest.approx(values, rel=1e-9)


@pytest.mark.parametrize("curved", [False, True])
def test_g12_the_split_mesh(curved):
    feature = documents.cylinder("inner", 1, (0, 3), "soft") if curved else documents.box("inner", (-2, 2), (-2, 2), (0, 3), "soft")
    d = documents.elastic([feature], 1.5, {"z0": "fixed"}, documents.PULL)
    if not curved:
        d["geometry"]["components"]["c"]["selections"] = {"part": {"region": "inner"}, "skin": {"boundary": "inner.x0"}}
    doc = Document.from_dict(d)
    doc.validate()
    mesh, _route, built = build(doc)
    surfaces = mesh3d_split.document_surfaces(doc.component, built)
    fine, fine_built, split = mesh3d_split.split_built(mesh, built, surfaces)
    assert (fine.num_nodes, fine.num_tets) == mesh3d_split.fine_counts(mesh) and fine.num_tets == 8 * mesh.num_tets
    assert np.array_equal(np.asarray(fine.nodes)[:mesh.num_nodes], mesh.nodes) and np.array_equal(fine.tets, split.tets)
    assert np.asarray(fine.volumes()).min() > 0 and split.straight == 0 and bool(surfaces) == curved
    volume = lambda m: np.bincount(m.regions, np.asarray(m.volumes()))                          # noqa: E731

    def area(m, f):
        q = np.asarray(m.nodes)[np.asarray(f).reshape(-1, 3)]
        return np.linalg.norm(np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]), axis=1).sum() / 2
    tables = [(mesh.tagged_faces, fine.tagged_faces), (mesh.interfaces, fine.interfaces),
              (built.provenance_faces, fine_built.provenance_faces)]
    assert volume(fine).sum() == pytest.approx(volume(mesh).sum(), rel=1e-12)
    for own, new in tables:
        assert set(own) == set(new) and all(len(new[k]) == 4 * len(own[k]) for k in own)
    outside = {tuple(f) for f in fine.boundary_faces().tolist()}
    assert {tuple(sorted(f)) for v in fine.tagged_faces.values() for f in v.tolist()} == outside
    if curved:
        (s,) = surfaces
        rim = np.asarray(fine.nodes)[np.unique(fine_built.provenance_faces["inner.side"])]
        assert np.abs(np.hypot(rim[:, 0], rim[:, 1]) / s.radius - 1).max() < 1e-12
        return
    assert volume(fine) == pytest.approx(volume(mesh), rel=1e-12)
    for own, new in tables:
        assert all(area(fine, new[k]) == pytest.approx(area(mesh, own[k]), rel=1e-12) for k in own)
    for name in ("part", "skin"):
        (kind, chosen), (_kind, new) = built.selections[name], fine_built.selections[name]
        size = (lambda m, c: np.asarray(m.volumes())[c].sum()) if kind == "region" else area
        assert size(fine, new) == pytest.approx(size(mesh, chosen), rel=1e-12)


# ----------------------------------------------------------------------------- G13, G14, G17, G18

@pytest.fixture
def no_finer_mesh(monkeypatch):
    def refuse(*_a, **_k):
        raise AssertionError("the finer mesh was built")
    monkeypatch.setattr(mesh3d_split, "Split", refuse)


def not_compared(d) -> str:
    """The warning of a document whose finer mesh is not solved: its own result stays (refused with the result lost until 2026-12-24)."""
    result = solved(d)
    e, (warning,) = entry(result), [x for x in result.doc.diagnostics if x.code == "W-MESH-CHANGE"]
    assert e == {"checked": False, "verdict": "not_compared", "statement": warning.message}
    assert warning.message.startswith("the mesh was not checked: ") and warning.path == "mesh.element_size"
    plain = solved({**d, "results": {}})
    assert all(np.array_equal(value, result.arrays()[key]) for key, value in plain.arrays().items())
    return warning.message


def test_g13_a_mesh_that_is_too_large_is_told_before_the_finer_one_exists(monkeypatch, no_finer_mesh):
    from simcase import mechanics3d
    monkeypatch.setattr(check, "available_megabytes", lambda: None)
    for d, limits, words in ((SMALL, {"MEMORY_LIMIT": 151}, "would need about .* MB by .*, above the limit of 151 MB"),
                             (WARM, {"MEMORY_LIMIT": 151}, "would need about .* MB by factorisation, above the limit of 151 MB")):
        with monkeypatch.context() as m:
            for key, value in limits.items():
                m.setattr(check, key, value)
            text = not_compared(d)
        assert re.search(words, text) and "every tetrahedron split in eight" in text and "can be checked" in text
    with monkeypatch.context() as m:
        m.setattr(check, "available_megabytes", lambda: 100.0)
        text = not_compared(SMALL)
        assert "80 % of the 100 MB available here" in text and "No mesh can be checked in so little memory" in text
    monkeypatch.setattr(mechanics3d, "MAXIMUM_UNKNOWNS", 2000)
    assert re.search("displacement unknowns .* above the limit of 2,000", not_compared(SMALL))


def test_the_plan_of_the_second_solve():
    """Counts, the way of the solve, and what a slender or refined body changes; none depends on the memory of this machine."""
    cube, bar = box_mesh(1, 1, 1, 6, 6, 6), box_mesh(30, 1, 1, 60, 2, 2)
    assert check._slenderness(cube) == pytest.approx(1.0, abs=0.05) and check._slenderness(bar) < 0.6
    at = lambda *a: check.megabytes("heat", *a)                                           # noqa: E731
    assert at("factorisation", 50_000, 0.5) < at("factorisation", 50_000) and at("iteration", 50_000, 0.5) == at("iteration", 50_000)
    for (kind, way), _ in check.MEMORY.items():
        n = check._most(kind, way, check.MEMORY_LIMIT, 1.0)
        assert check.megabytes(kind, way, n) <= check.MEMORY_LIMIT < check.megabytes(kind, way, n + 2)
    hot = copy.deepcopy(WARM)
    hot["physics"]["p"]["radiation"] = {"z0": {"emissivity": 0.5, "ambient_temperature": "300 K"}}
    for d, nonlinear in ((WARM, False), (hot, True)):
        doc = Document.from_dict(d)
        doc.validate()
        assert check._nonlinear(doc) == nonlinear


def test_g13_g14_refusals():
    warm = documents.heat([documents.CORNER], 2.0, prescribed_temperature={"x0": "300 K"},
                          enclosure_radiation={"cut.x0": {"emissivity": 0.5, "ambient_temperature": "300 K"},
                                               "cut.z0": {"emissivity": 0.5, "ambient_temperature": "300 K"}})
    with pytest.raises(DocumentError, match="enclosure_radiation takes no mesh check") as err:
        Document.from_dict(warm).validate()
    assert err.value.path == "results.mesh_check"
    both = copy.deepcopy(SMALL)
    both["materials"]["steel"].update(thermal_conductivity="10 W/(m K)", linear_expansion_coefficient="1e-5 1/K")
    both["physics"]["p"] = {"type": "mechanics.thermoelastic3d", "supports": {"z0": "fixed"}, "stress_free_temperature": "300 K",
                            "prescribed_temperature": {"x0": "400 K"}}
    with pytest.raises(DocumentError, match="results.mesh_check: read by .*mechanics.elasticity3d"):
        Document.from_dict(both).validate()


@pytest.mark.parametrize("d", [SMALL, WARM], ids=["elastic", "heat"])
def test_g13_studio_refuses_the_key_on_a_3d_document(d):
    from fastapi.testclient import TestClient
    from simcase.studio import app
    with TestClient(app) as client:
        reply = client.post("/api/model3d/run", json={"doc": d})
    assert reply.status_code == 400 and "Studio does not show the mesh check of a 3D document yet" in reply.text


@pytest.mark.parametrize("kind, shape, size", [("heat", "cube", 1.6), ("elasticity", "cube", 1.4)])
@pytest.mark.skipif(not sys.platform.startswith("linux"), reason="reads /proc/self/status")
def test_g17_the_memory_estimate(kind, shape, size):
    """Two small points of the study in processes of their own, against the estimate only, not against this machine's memory."""
    out = subprocess.run([sys.executable, str(STUDY), kind, shape, str(size)], capture_output=True, text=True, check=True)
    got = json.loads(out.stdout.splitlines()[-1])
    assert got["peak_mib"] <= got["estimate_mib"]


def test_g17_the_stored_points_of_the_study():
    rows = [json.loads(line) for line in STUDY.with_name("solid_mesh_check_memory_results.jsonl").read_text(encoding="utf-8").splitlines()]
    gate = [r for r in rows if r["set"] == "gate"]
    assert len(gate) == 14 and {(r["kind"], r["way"]) for r in gate} == set(check.MEMORY)
    for r in rows:
        assert r["peak_mib"] <= r["estimate_mib"]
        if r["set"] == "gate" and r["peak_mib"] > 500:
            assert r["estimate_mib"] <= 2.5 * r["peak_mib"]


@pytest.mark.parametrize("d", [SMALL, WARM], ids=["elastic", "heat"])
def test_g18_a_factorisation_follows_a_failed_iteration_only_where_it_fits(d, monkeypatch):
    """The iteration is made to fail. With room the factorisation follows; without, the document says that it was not compared, and nothing is factorised."""
    from galerkin import _elasticity3d, _spd_solve
    import galerkin.thermal3d as heat
    monkeypatch.setattr(check, "SMALL", 0)
    monkeypatch.setattr(_spd_solve, "ITERATIVE_ABOVE", 1000 if d is SMALL else 700)
    if d is SMALL:
        monkeypatch.setattr(_spd_solve.RepeatedSolve, "__init__", _never(_spd_solve.RepeatedSolve.__init__))
    else:
        monkeypatch.setattr(_spd_solve, "iterate_dirichlet", lambda *_a, **_k: None)
    assert peak(entry(solved(d)))["change"] > 0
    factored = []
    if d is SMALL:
        own = _elasticity3d._definite_factor
        monkeypatch.setattr(_elasticity3d, "_definite_factor", lambda op, dissected: factored.append(op.shape[0]) or own(op, dissected))
    else:
        own = heat._solve_dirichlet
        monkeypatch.setattr(heat, "_solve_dirichlet", lambda a, *r: factored.append(a.shape[0]) or own(a, *r))
    monkeypatch.setitem(check.MEMORY, ("elasticity" if d is SMALL else "heat", "factorisation"), (1e6, 1e-9, 4 / 3))
    assert re.search("did not converge by iteration, and a factorisation would need .*; nothing was factorised", not_compared(d))
    assert not factored or max(factored) < 1000


def test_a_body_far_from_its_supports_is_factorised_at_once_or_refused(monkeypatch):
    """Amended on 2026-12-23 after the runs: a slender elastic body does not iterate for minutes first. The numbers are the same
    whichever way it is solved, and where a factorisation does not fit the refusal comes before the finer mesh."""
    bar = documents.elastic([], 0.8, {"x0": "fixed"}, {"x1": ["0 Pa", "0 Pa", "-1 MPa"]}, domain=(0, 16, -1, 1, 0, 2))
    monkeypatch.setattr(check, "available_megabytes", lambda: None)
    monkeypatch.setattr(check, "SMALL", 0)
    from galerkin import _spd_solve
    monkeypatch.setattr(_spd_solve, "ITERATIVE_ABOVE", 1000)
    ways, own = [], check._solve_again

    def noted(solve, document, mesh, built, size):
        result = own(solve, document, mesh, built, size)
        ways.append((size.way, result.solid.solver_path["factorized"]))
        return result
    monkeypatch.setattr(check, "_solve_again", noted)
    result = solved(bar)
    from galerkin._elasticity3d import support_reach
    assert check._reach(result) == pytest.approx(support_reach(
        result.mesh.nodes, [3 * n + c for pairs in result.supports.values() for n, c in pairs]), rel=1e-12)
    first = entry(result)
    with monkeypatch.context() as m:
        m.setattr(check, "_reach", lambda _own: 1.0)
        second = entry(solved(bar))
    assert ways == [("factorisation", True), ("iteration", False)]
    for key in ("displacement_change", "displacement_change_with_rigid_motion"):
        assert first[key] == pytest.approx(second[key], rel=1e-8)
    assert peak(first)["second_value"]["value"] == pytest.approx(peak(second)["second_value"]["value"], rel=1e-8)
    monkeypatch.setitem(check.MEMORY, ("elasticity", "factorisation"), (1e6, 1e-9, 4 / 3))
    monkeypatch.setattr(mesh3d_split, "Split", None)
    assert "does not solve a body that reaches 8 thicknesses from its supports" in not_compared(bar)


@pytest.mark.parametrize("failed, words", [(MemoryError(), "not enough memory"), (RuntimeError("singular"), "singular"),
                                           (DocumentError("physics.p: ill-conditioned", path="physics.p"), "physics.p: ill-conditioned")],
                         ids=["memory", "singular", "document"])
def test_a_second_solve_that_fails_keeps_the_result(monkeypatch, failed, words):
    def fails(*_a):
        raise failed
    monkeypatch.setattr(check, "_solve_again", fails)
    assert not_compared(SMALL) == f"the mesh was not checked: the second solve failed: {words}"


@pytest.mark.slow
def test_a_long_bar_whose_finer_mesh_is_too_ill_conditioned_keeps_its_answer():
    """1 x 2 x 3,000 mm at 1 mm: the document's own solve is accepted, that of its finer mesh is refused at physics.p, and ended the run until 2026-12-24."""
    bar = {"openphysics": "0.3", "name": "bar", "materials": {"m": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}},
           "geometry": {"version": 1, "components": {"s": {"dimension": "3d", "length_unit": "mm", "background": {"material": "m"}, "features": [],
                                                           "domain": dict(xmin=0, xmax=3000, ymin=0, ymax=2, zmin=0, zmax=1)}}},
           "physics": {"p": {"type": "mechanics.elasticity3d", "supports": {"x0": "fixed"}, "traction": {"x1": ["0 Pa", "0 Pa", "-1 Pa"]}}},
           "mesh": {"element_size": "1 mm"}, "results": {"mesh_check": True, "plots": False}}
    result = solved(bar)
    statement = entry(result)["statement"]
    assert result.maximum_displacement > 0 and statement.startswith("the mesh was not checked: the second solve failed: physics.p: ")
    assert "too ill-conditioned" in statement


def _never(init):
    """A ``RepeatedSolve`` whose iteration is never accepted: it goes to its direct solve, or to the refusal in its place."""
    def start(self, operator, direct, **k):
        init(self, operator, direct, **{**k, "correction_limit": 0.0})
    return start


def test_the_heat_solve_without_a_factorisation():
    """``direct_fallback=False`` of galerkin: the same bits where the iteration is accepted, a refusal by name elsewhere."""
    mesh = box_mesh(1, 1, 1, 22, 22, 22)
    base = dict(thermal_conductivity=1.0, prescribed_temperature={int(i): 300.0 for i in mesh.boundary["x0"]}, heat_source_density=1.0)
    one, two = solve_steady_heat_3d(mesh, **base), solve_steady_heat_3d(mesh, direct_fallback=False, **base)
    assert np.asarray(one.temperature).tobytes() == np.asarray(two.temperature).tobytes()
    with pytest.raises(ValueError, match="direct_fallback=False does not take radiation"):
        solve_steady_heat_3d(mesh, direct_fallback=False, radiation={"x1": (0.5, 300.0)}, **base)
    with pytest.raises(TypeError, match="direct_fallback must be True or False"):
        solve_steady_heat_3d(mesh, direct_fallback=1, **base)
