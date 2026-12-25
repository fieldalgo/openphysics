# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Second-order studies whose edges follow the CAD's round faces (cad_document_v16.md section 17), through cad_study.run.

A quarter of a tube between its two planes of symmetry has exact answers with no end effects: under a pressure in the bore,
its ends held flat, the bore moves by Lame's plane strain formula, and with its walls at two temperatures heat flows by
2 pi k L (Ti - To) / ln(b / a). The mesh's own geometry decides the error, so the same mesh size with straight edges is the
comparison. The nodes are checked alone too: skin nodes stay, every element is proved, both sides of a separated contact
get the same bits, and a face that would fold goes back whole.

The tests need the CAD worker and the compiled mesher, and are skipped without them.
"""
import copy
import math

import numpy as np
import pytest
import cad_worker
import cad_enclosure_docs as D

from test_studio_cad_defeature import plate

from simcase.studio import cad_curved, cad_heat, cad_mesh, cad_replay, cad_study

A, B, L = 4.0, 10.0, 6.0                                      # bore, outer radius and length, mm
E, NU, K = 70e9, 0.3, 167.0


class Jobs:
    def claim_slot(self, owner):
        return True

    def release_slot(self, owner):
        pass


@pytest.fixture(autouse=True)
def native():
    if not cad_worker.worker_path() or not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("Pinned CAD worker and compiled mesher required")


def quarter(core=False):
    """The quarter tube x > 0, y > 0 (body3); with ``core``, a quarter rod (body8) fills its bore."""
    c = 3 * B
    commands = [D.circle("s1", "XY", 0, 0, B, "o"), D.ext("e2", "s1", "body3", "new", L),
                D.circle("s4", "XY", 0, 0, A, "i"), D.ext("e5", "s4", "body3", "cut", L)]
    if core:
        commands += [D.circle("s6", "XY", 0, 0, A, "c"), D.ext("e7", "s6", "body8", "new", L)]
    n = 10
    for body in ("body3", "body8") if core else ("body3",):
        for box in ((-c, -c, c, 0), (-c, -c, 0, c)):
            commands += [D.rect(f"s{n}", "XY", *box, f"q{n}"), D.ext(f"e{n + 1}", f"s{n}", body, "cut", L)]
            n += 2
    doc, refusal = cad_heat.upgrade_to_v6(D.doc(commands))
    assert refusal is None, refusal
    return dict(doc, version=16)


def faces(doc):
    """``find(body, surface, axis, value)``: the face references by surface kind and, for a plane, its centroid."""
    got = cad_replay.replay(doc)
    assert got["ok"], got
    table = {b["id"]: b["face_table"] for b in got["bodies"]}

    def find(body, surface, axis=None, value=None, radius=None):
        out = [f["reference"] for f in table[body] if f["surface"] == surface
               and (axis is None or abs(f["centroid_mm"][axis] - value) < 1e-6)
               and (radius is None or abs(f["area_mm2"] - math.pi / 2 * radius * L) < 1e-3)]
        assert out, (body, surface, axis, value, radius)
        return out
    return find


def study(doc, conditions, kind, shape="curved", bodies=("body3",), interfaces=(), stiff=None):
    doc = copy.deepcopy(doc)
    material = dict(id="mat90", name="Aluminium", thermal_conductivity=K, density=2700.0, specific_heat=896.0,
                    young_modulus=E, poisson_ratio=NU, thermal_expansion=2.3e-5)
    extra = {} if shape is None else dict(element_shape=shape)
    materials, of = [material], {b: "mat90" for b in bodies}
    if stiff is not None:                                                 # the last body is of another material
        materials.append(dict(material, id="mat91", name="Stiffer", young_modulus=stiff))
        of[bodies[-1]] = "mat91"
    return dict(doc, next_id=200, materials=materials, bodies=[dict(body=b, material=of[b]) for b in bodies],
                interfaces=list(interfaces), conditions=[dict(c, id=f"bc{80 + i}", unresolved=[]) for i, c in enumerate(conditions)],
                studies=[dict(id="study99", name="Study", kind=kind,
                              **(dict(reference_kelvin=300.0) if kind == "thermo_structural" else {}),
                              element_order=2, **extra)])


def run(doc, h):
    reply = cad_study.run(doc, "study99", h, None, jobs=Jobs(), reuse=False)
    assert reply["ok"], reply
    return reply["record"]


def unpack(text, dtype, width=None):
    import base64
    out = np.frombuffer(base64.b64decode(text), dtype)
    return out if width is None else out.reshape(-1, width)


def symmetry(find, body="body3"):
    return [dict(kind="displacement", dx=0, faces=find(body, "plane", 0, 0.0)),
            dict(kind="displacement", dy=0, faces=find(body, "plane", 1, 0.0)),
            dict(kind="displacement", dz=0, faces=find(body, "plane", 2, 0.0) + find(body, "plane", 2, L))]


def ten_nodes(record):
    f = record["field"]
    nodes, edges = unpack(f["nodes_m"], "<f8", 3), unpack(f["quadratic_edges"], "<u4", 2).astype(np.int64)
    middle = unpack(f["edge_nodes_m"], "<f8", 3) if "edge_nodes_m" in f else nodes[edges].mean(axis=1)
    return nodes, edges, middle


def test_a_tube_under_pressure_moves_by_lames_formula():
    doc = quarter()
    find = faces(doc)
    pressure = 1e7
    conditions = symmetry(find) + [dict(kind="pressure", pa=pressure, faces=find("body3", "cylinder", radius=A))]
    a, b = A * 1e-3, B * 1e-3
    exact = (1 + NU) * pressure * a / E * ((1 - 2 * NU) * a * a + b * b) / (b * b - a * a)
    error = {}
    size = math.sqrt(2 * B * B + L * L) / 20                     # a twentieth of the body's diagonal, and twice that
    for shape, h in (("curved", size), ("curved", 2 * size), (None, size)):
        record = run(study(doc, conditions, "structural", shape), h)
        nodes, edges, middle = ten_nodes(record)
        x = np.vstack((nodes, middle))
        u = unpack(record["field"]["displacement_m"], "<f8", 3)
        r = np.hypot(x[:, 0], x[:, 1])
        on = r < a * 1.0001
        error[shape, h] = abs(((u[on, :2] * x[on, :2]).sum(axis=1) / r[on]).mean() / exact - 1)
        values = record["values"]
        body = values["bodies"]["body3"]
        if shape == "curved":                            # read at the nodes: the hoop stress at the bore, held ends
            hoop, radial = pressure * (a * a + b * b) / (b * b - a * a), -pressure
            axial = NU * (hoop + radial)
            mises = math.sqrt(((hoop - radial) ** 2 + (radial - axial) ** 2 + (axial - hoop) ** 2) / 2)
            assert body["max_von_mises_nodal_pa"] == pytest.approx(mises, rel=0.02)
            assert math.hypot(*body["max_von_mises_nodal_at_mm"][:2]) == pytest.approx(A, abs=1e-6)
        else:
            assert body["max_von_mises_nodal_pa"] > body["max_von_mises_pa"]
        assert values["stress_work_j"] == pytest.approx(values["load_work_j"], rel=1e-9)
        volume = values["bodies"]["body3"]["volume_mm3"] / (math.pi / 4 * (B * B - A * A) * L) - 1
        if shape == "curved":
            assert record["mesh"]["straight_faces"] == []
            assert record["mesh"]["moved"]["least_jacobian"] > 0
            assert abs(volume) < 1e-3
            # every edge of the bore has its node on the cylinder: a chord's middle is well inside it
            bore = np.abs(np.hypot(*nodes[edges].transpose(2, 0, 1)[:2]) - a).max(axis=1) < 1e-9
            assert bore.any() and np.abs(np.hypot(*middle[bore, :2].T) - a).max() < 1e-12
        else:
            assert "straight_faces" not in record["mesh"] and "edge_nodes_m" not in record["field"]
    assert error["curved", size] < 1e-3
    assert error["curved", 2 * size] > 5 * error["curved", size]
    assert error[None, size] > 5 * error["curved", size]


def test_heat_through_a_tube_and_its_free_growth():
    doc = quarter()
    find = faces(doc)
    hot, cold = 400.0, 300.0
    inner, outer = find("body3", "cylinder", radius=A), find("body3", "cylinder", radius=B)
    conditions = symmetry(find) + [dict(kind="fixed_temperature", kelvin=hot, faces=inner),
                                   dict(kind="fixed_temperature", kelvin=cold, faces=outer)]
    exact = math.pi / 2 * K * L * 1e-3 * (hot - cold) / math.log(B / A)
    record = run(study(doc, conditions, "thermo_structural"), 2.0)
    heat = record["values"]["heat"]
    assert heat["outward_w"][outer[0]] == pytest.approx(exact, rel=1e-3)
    assert abs(heat["balance_w"]) < 1e-9 * exact
    straight = run(study(doc, conditions, "thermo_structural", None), 2.0)["values"]["heat"]
    assert abs(heat["outward_w"][outer[0]] / exact - 1) < abs(straight["outward_w"][outer[0]] / exact - 1) / 5
    # convection and a flux on curved walls: what goes in through one comes out through the other, exactly
    flux = 1e5
    conditions[-2:] = [dict(kind="heat_flux", flux=flux, faces=inner),
                       dict(kind="convection", coefficient=500.0, ambient_kelvin=300.0, faces=outer)]
    values = run(study(doc, conditions, "thermo_structural"), 2.0)["values"]["heat"]
    area = math.pi / 2 * A * L * 1e-6
    assert values["outward_w"][inner[0]] == pytest.approx(-flux * area, rel=1e-4)
    assert values["outward_w"][outer[0]] == pytest.approx(flux * area, rel=1e-4)
    assert abs(values["balance_w"]) < 1e-9 * flux * area


def test_the_amounts_of_a_curved_run_are_those_of_its_curved_faces():
    """What a flux on the bore puts in, beside what was asked: the curved faces give it whole, the chords of a straight mesh
    do not. The heat of the solve itself is the same number."""
    doc = quarter()
    find = faces(doc)
    inner, outer = find("body3", "cylinder", radius=A), find("body3", "cylinder", radius=B)
    conditions = symmetry(find) + [dict(kind="heat_flux", flux=1e5, faces=inner),
                                   dict(kind="convection", coefficient=500.0, ambient_kelvin=300.0, faces=outer)]
    given = {}
    for shape in ("curved", None):
        reply = cad_study.run(study(doc, conditions, "thermo_structural", shape), "study99", 4.0, None, jobs=Jobs(), reuse=False)
        assert reply["ok"], reply
        entry = reply["amounts"]["conditions"]["bc83"]
        assert entry["asked"] == pytest.approx(1e5 * math.pi / 2 * A * L * 1e-6, rel=1e-9)
        solved = -reply["record"]["values"]["heat"]["outward_w"][inner[0]]
        assert entry["applied"] == pytest.approx(solved, rel=1e-7)
        given[shape] = abs(entry["applied"] / entry["asked"] - 1)
    assert given["curved"] < 1e-4 and given[None] > 20 * given["curved"]


def built(doc, h, tolerance=None):
    prepared, refusal = cad_mesh.prepare(doc, h, tolerance, edge_points=True)
    assert refusal is None, refusal
    return cad_mesh.build(prepared["solid"], prepared["doc"], prepared["settings"])


def place(mesh):
    p = mesh["edge_points"]
    return cad_curved.place(mesh["nodes_m"], mesh["tetrahedra"], mesh["faces"], (p["edges"], p["points_m"]), p["round_faces"])


def test_the_skin_stays_and_both_sides_of_a_contact_get_the_same_nodes():
    mesh = built(quarter(core=True), 2.0)
    placed = place(mesh)
    skin = np.unique(np.concatenate(list(mesh["faces"].values())))
    assert np.array_equal(placed.nodes[skin], mesh["nodes_m"][skin])
    assert placed.straight_faces == [] and placed.moved["least_jacobian"] > 0
    split = cad_mesh.split_nodes(mesh, set())                             # the contact separated: two sets of nodes
    (tag,) = [t for t in mesh["faces"] if t.startswith("~")]
    sides = []
    for body in ("body3", "body8"):
        tri = split["source"][split["sides"][body][tag]]
        pairs = np.unique(np.sort(tri[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0)
        sides.append(placed.middles(pairs))
    assert np.array_equal(*sides)
    r = np.hypot(*sides[0][:, :2].T)
    assert np.abs(r - A * 1e-3).max() < 1e-12


@pytest.mark.parametrize("state", ["bonded", "separated"])
def test_a_core_in_the_tube_is_solved(state):
    """Pressed alike on the outside and on top, bonded core and tube are one quarter rod under the same pressure on every
    side: linear in space, which curved elements hold to rounding whatever the shape of the wall."""
    doc = quarter(core=True)
    find = faces(doc)
    pressure = 1e7
    top = find("body3", "plane", 2, L) + find("body8", "plane", 2, L)
    conditions = [dict(c, faces=[f for f in c["faces"] if f not in top]) for c in symmetry(find) + symmetry(find, "body8")] + [
        dict(kind="pressure", pa=pressure, faces=find("body3", "cylinder", radius=B) + top)]
    interface = [] if state == "bonded" else [dict(bodies=["body3", "body8"], state=state)]
    record = run(study(doc, conditions, "structural", bodies=("body3", "body8"), interfaces=interface), 3.0)
    assert record["mesh"]["straight_faces"] == []
    nodes, _, middle = ten_nodes(record)
    x, u = np.vstack((nodes, middle)), unpack(record["field"]["displacement_m"], "<f8", 3)
    if state == "bonded":
        exact = -pressure * (1 - 2 * NU) / E * x
        assert max(b["max_von_mises_nodal_pa"] for b in record["values"]["bodies"].values()) < 1e-6 * pressure
        assert np.abs(u - exact).max() < 1e-9 * np.abs(exact).max()
        (pressed,) = [r for name, r in record["values"]["loads_n"].items() if name == "bc86"]
        assert pressed == pytest.approx([-pressure * B * L * 1e-6] * 2 + [-pressure * math.pi / 4 * B * B * 1e-6], rel=1e-3)
    else:
        assert np.abs(u[len(nodes):]).max() > 0
        (overlap,) = record["values"]["overlaps"].values()
        assert overlap["max_overlap_mm"] > 0                              # the tube closes on a core that does not push


def test_the_nodal_stress_of_two_materials_is_read_on_each_side():
    """A stiff core bonded in the tube and pressed from outside, in plane strain: a uniform stress in the core and Lame's in
    the tube, whose hoop stress jumps at the joint. An average over both bodies would miss both."""
    doc = quarter(core=True)
    find = faces(doc)
    p, stiff = 1e7, 3 * E
    conditions = symmetry(find) + symmetry(find, "body8") + [dict(kind="pressure", pa=p, faces=find("body3", "cylinder", radius=B))]
    bodies = run(study(doc, conditions, "structural", bodies=("body3", "body8"), stiff=stiff), 1.0)["values"]["bodies"]
    # the tube's stress is A1 - B1 / r^2 along the radius and A1 + B1 / r^2 round it, -q at the joint and -p outside
    a2, b2 = A * A, B * B

    def constants(q):
        second = (q - p) * a2 * b2 / (b2 - a2)
        return second / a2 - q, second

    def gap(q):                                                          # the walls' displacements over the radius
        first, second = constants(q)
        return ((1 - 2 * NU) * first + second / a2) / E + q * (1 - 2 * NU) / stiff
    q = -gap(0.0) / (gap(1.0) - gap(0.0))
    first, second = constants(q)
    radial, hoop = first - second / a2, first + second / a2
    axial = NU * (radial + hoop)
    tube = math.sqrt(((radial - hoop) ** 2 + (hoop - axial) ** 2 + (axial - radial) ** 2) / 2)
    outer = [first - second / b2, first + second / b2]
    outer_axial = NU * sum(outer)
    tube = max(tube, math.sqrt(((outer[0] - outer[1]) ** 2 + (outer[1] - outer_axial) ** 2 + (outer_axial - outer[0]) ** 2) / 2))
    core = q * (1 - 2 * NU)
    assert abs(core / tube - 1) > 0.05                                    # the two sides are told apart
    assert bodies["body8"]["max_von_mises_nodal_pa"] == pytest.approx(core, rel=0.02)
    assert bodies["body3"]["max_von_mises_nodal_pa"] == pytest.approx(tube, rel=0.02)


def coarse_hole(x=4.4):
    """A 60 x 40 x 5 mm plate with a hole of 8 mm cut in five pieces, 0.4 mm of plate left beside it: less than the arcs rise
    over their chords, so a triangle there folds once curved however the plate's face is cut."""
    doc, _ = plate([(x, 20, 8, "through")], [], [])
    return doc, 15.0, 1.2


def test_a_flat_face_cut_anew_keeps_the_round_edges_points_and_straight_new_edges():
    """With the hole in the middle of the plate the mesher step cuts the folding triangles of the flat faces anew, and the
    whole hole follows its cylinder."""
    mesh = built(*coarse_hole(20))
    assert mesh["curved_unfolded"]["flips"] + mesh["curved_unfolded"]["nodes"] > 0
    placed = place(mesh)                                                  # raises when a given edge is not in the mesh
    assert placed.straight_faces == []
    given = mesh["edge_points"]
    assert np.array_equal(placed.middles(given["edges"]), given["points_m"])
    known = set(map(tuple, given["edges"].tolist()))
    flat = [f for t, f in mesh["faces"].items() if t not in given["round_faces"]]
    edges = np.unique(np.sort(np.concatenate(flat)[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0)
    edges = np.array([e for e in edges.tolist() if tuple(e) not in known])
    assert np.array_equal(placed.middles(edges), 0.5 * (placed.nodes[edges[:, 0]] + placed.nodes[edges[:, 1]]))


def test_a_face_that_would_fold_goes_back_whole_with_its_rims_listed():
    doc, h, tolerance = coarse_hole()
    mesh = built(doc, h, tolerance)
    placed = place(mesh)
    listed = {f["face"].split("/", 1)[1]: f for f in placed.straight_faces}
    wall = next(f for name, f in listed.items() if "wall" in name)
    assert (wall["kept"], wall["reason"], wall["triangles"]) == ("straight", "fold", len(mesh["faces"][wall["face"]]))
    rims = [f for f in listed.values() if f is not wall]
    assert len(rims) == 2 and all((f["kept"], f["reason"]) == ("partly", "rim") for f in rims)
    assert all(0 < f["triangles"] < len(mesh["faces"][f["face"]]) for f in rims)
    edges = np.unique(np.sort(mesh["faces"][wall["face"]][:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0)
    assert np.array_equal(placed.middles(edges), 0.5 * (placed.nodes[edges[:, 0]] + placed.nodes[edges[:, 1]]))


def test_a_loaded_face_that_would_fold_is_refused_and_the_advice_works():
    doc, h, tolerance = coarse_hole()
    find = faces(doc)
    wall = find("body3", "cylinder")
    conditions = [dict(kind="fixed", faces=find("body3", "plane", 0, 0.0)), dict(kind="pressure", pa=1e6, faces=wall)]
    asked = study(doc, conditions, "structural")
    reply = cad_study.run(asked, "study99", h, tolerance, jobs=Jobs(), reuse=False)
    assert reply["ok"] is False and reply["code"] == "CAD_ELEMENT_SHAPE"
    assert [(f["face"], f["kept"], f["reason"]) for f in reply["params"]["faces"]] == [(wall[0], "straight", "fold")]
    again = cad_study.run(asked, "study99", h, reply["params"]["curve_tolerance_mm"], jobs=Jobs(), reuse=False)
    assert again["ok"], again
    assert again["record"]["mesh"]["straight_faces"] == []


def test_an_edge_without_a_point_keeps_its_face_straight():
    mesh = built(quarter(), 3.0)
    points = mesh["edge_points"]["points_m"].copy()
    outer = next(t for t in mesh["edge_points"]["round_faces"]
                 if abs(np.hypot(*mesh["nodes_m"][mesh["faces"][t][0, 0], :2]) - B * 1e-3) < 1e-9)
    inside = np.isin(mesh["edge_points"]["edges"], np.unique(mesh["faces"][outer])).all(axis=1)
    points[np.flatnonzero(inside)[0]] = np.nan
    mesh["edge_points"]["points_m"] = points
    listed = {f["face"]: (f["kept"], f["reason"]) for f in place(mesh).straight_faces}
    assert listed.pop(outer) == ("straight", "no_point")
    assert listed and set(listed.values()) == {("partly", "rim")}


def test_a_curved_study_s_estimate_counts_the_curved_mesh_s_extra_tetrahedra():
    """Before meshing, a curved study's expected tetrahedra are cad_limits.CURVED_TETRAHEDRA (1.11) times the
    straight study's on the same part and size: curved meshes split elements with two faces on one round face (827-9999-907
    measured up to 1.104, at D/15). Its unknowns follow from them."""
    from simcase.studio import cad_limits
    doc = quarter()
    find = faces(doc)
    conditions = symmetry(find) + [dict(kind="pressure", pa=1e7, faces=find("body3", "cylinder", radius=A))]
    h = math.sqrt(2 * B * B + L * L) / 20
    curved = cad_study.estimate(study(doc, conditions, "structural", "curved"), "study99", h, None)
    straight = cad_study.estimate(study(doc, conditions, "structural", None), "study99", h, None)
    assert curved["ok"] and straight["ok"], (curved, straight)
    assert cad_limits.CURVED_TETRAHEDRA == 1.11
    assert curved["tetrahedra"] == pytest.approx(1.11 * straight["tetrahedra"], abs=2)
    assert curved["unknowns"] > straight["unknowns"]


def test_nodes_that_fold_elements_are_placed_one_by_one():
    """An inner node and an inner edge's node carried across an element, as an elastic move of the inside can do: both find
    a place where nothing folds, and neither the skin nor the mesh farther off moves."""
    mesh = built(quarter(), 3.0)
    placed = place(mesh)
    cells, n = mesh["tetrahedra"], len(placed.nodes)
    code = placed.edges[:, 0] * n + placed.edges[:, 1]
    pairs = np.sort(cells[:, cad_curved.EDGES].reshape(-1, 2), axis=1)
    ten = np.column_stack((cells, n + np.searchsorted(code, pairs[:, 0] * n + pairs[:, 1]).reshape(-1, 6)))
    points = np.vstack((placed.nodes, placed.edge_nodes))
    fixed = np.zeros(len(points), dtype=bool)
    for triangles in mesh["faces"].values():
        fixed[triangles] = True
        edges = np.sort(triangles[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
        fixed[n + np.searchsorted(code, edges[:, 0] * n + edges[:, 1])] = True
    vertex, middle = np.flatnonzero(~fixed[:n])[0], n + np.flatnonzero(~fixed[n:])[-1]
    spoilt = points.copy()
    for node in (vertex, middle):
        around = points[ten[(ten == node).any(axis=1)]]
        spoilt[node] += 0.5 * np.ptp(around, axis=(0, 1))
    _, proof = cad_curved.jacobians(spoilt, ten)
    assert (proof <= 0).any()
    cured, found = cad_curved._settle(spoilt, ten, fixed, proof)
    _, proof = cad_curved.jacobians(cured, ten)
    assert (proof > 0).all() and np.array_equal(proof, found)
    assert np.array_equal(cured[fixed], points[fixed])
    near = np.isin(ten, ten[np.isin(ten, (vertex, middle)).any(axis=1)]).any(axis=1)        # and the elements round those
    far = ~np.isin(np.arange(len(points)), ten[near])
    assert far.any()
    assert np.array_equal(cured[far], spoilt[far])


def test_the_inside_is_moved_only_where_the_smallest_value_rises(monkeypatch):
    """No element folds before the move, and the move folds none but lowers the smallest value: it is not taken. Every element
    counts as poor here, so that the move is tried."""
    mesh = built(quarter(), 3.0)
    unmoved = place(mesh)
    assert unmoved.moved["rings"] == 0 and unmoved.moved["least_jacobian"] > 0
    monkeypatch.setattr(cad_curved, "POOR", np.inf)
    tried = []

    def move(flat, target, ten, poor, fixed, rings):
        """One inner vertex moved so far that the smallest value of the mesh falls."""
        out, node = target.copy(), np.flatnonzero(~fixed[:len(mesh["nodes_m"])])[0]
        size = np.ptp(target[ten[(ten == node).any(axis=1)]], axis=(0, 1))
        for step in np.linspace(0.02, 0.5, 60):
            out[node] = target[node] + step * size
            least = cad_curved.jacobians(out, ten)[1].min()
            if 0 < least < unmoved.moved["least_jacobian"]:
                tried.append(least)
                return out
        raise AssertionError("no step makes the mesh worse without a fold")
    monkeypatch.setattr(cad_curved, "_move", move)
    kept = place(mesh)
    assert tried
    assert kept.moved == unmoved.moved
    assert np.array_equal(kept.nodes, unmoved.nodes) and np.array_equal(kept.edge_nodes, unmoved.edge_nodes)


def test_an_export_puts_the_edge_nodes_on_the_curved_edges(tmp_path):
    meshio = pytest.importorskip("meshio")
    from simcase import export
    doc = quarter()
    find = faces(doc)
    record = run(study(doc, symmetry(find) + [dict(kind="pressure", pa=1e7, faces=find("body3", "cylinder", radius=A))], "structural"), 3.0)
    nodes, _, middle = ten_nodes(record)
    out = meshio.read(export.export_cad_record(record, tmp_path / "fields.vtu"))
    assert np.array_equal(out.points, np.vstack((nodes, middle)))
