# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A pressure on curved faces in the amounts beside a run (cad_document_v16.md section 16, "Pressure on curved faces").

Without a worker: the exact vector areas stand in for the worker's ``vector_area_mm2`` by their closed forms, and the meshes
are built here, so that what the mesh pushes with is known in closed form too. A cone's side of base radius R, cut into n
fans from its apex, pushes along its axis with pi R^2 exactly and with the n-gon's area (n/2) R^2 sin(2 pi/n) on the
mesh, whatever its height; a closed face (a whole sphere, a cylinder's whole side with the same n-gon at both ends)
pushes with nothing either way; a half cylinder's side pushes with 2 R h both ways, its straight rims kept."""
import base64
import math

import numpy as np
import pytest

from simcase.studio import cad_amounts

R, H, PA = 3.0, 4.0, 2e6                         # mm, mm, Pa
P = PA * 1e-6                                    # N/mm²


def pack(a, dtype):
    return base64.b64encode(np.ascontiguousarray(a, dtype=dtype).tobytes()).decode()


def ring(n, z, r=R, start=0.0, stop=2 * math.pi, closed=True):
    count = n if closed else n + 1
    t = start + (stop - start) * np.arange(count) / n
    return np.column_stack((r * np.cos(t), r * np.sin(t), np.full(count, z)))


def cone(n):
    """Apex at the origin, base circle of radius R at z = H; the side's triangles wound outward (normal down and out)."""
    x = np.vstack(([[0.0, 0.0, 0.0]], ring(n, H)))
    tri = [[0, 1 + (k + 1) % n, 1 + k] for k in range(n)]
    return x, np.array(tri)


def cylinder_side(n, half=False):
    a, b = ring(n, 0.0, stop=math.pi if half else 2 * math.pi, closed=not half), None
    b = ring(n, H, stop=math.pi if half else 2 * math.pi, closed=not half)
    m = len(a)
    x = np.vstack((a, b))
    tri = []
    for k in range(n):
        j = (k + 1) % m if not half else k + 1
        tri += [[k, j, m + j], [k, m + j, m + k]]                       # outward: counter-clockwise seen from outside
    return x, np.array(tri)


def sphere(level):
    """An octahedron split ``level`` times, its points pushed onto the sphere of radius R, wound outward."""
    x = [np.array(v, dtype=float) for v in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))]
    tri = [(0, 2, 4), (2, 1, 4), (1, 3, 4), (3, 0, 4), (2, 0, 5), (1, 2, 5), (3, 1, 5), (0, 3, 5)]
    for _ in range(level):
        middle, split = {}, []

        def mid(i, j):
            key = (min(i, j), max(i, j))
            if key not in middle:
                v = x[i] + x[j]
                x.append(v / np.linalg.norm(v))
                middle[key] = len(x) - 1
            return middle[key]
        for a, b, c in tri:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
            split += [(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)]
        tri = split
    return R * np.array(x), np.array(tri)


def table(meshes, exact, surface="cone", pa=PA, **face):
    """``(record, solid)`` of one body ``a`` with one face per mesh, all in one pressure ``c1``; ``exact``: each face's
    closed-form vector area, None for none."""
    x, faces, rows = [], {}, []
    for k, ((points, tri), vector) in enumerate(zip(meshes, exact)):
        ref = f"a/{k + 1}"
        faces[ref] = pack(np.asarray(tri) + len(x), "<u4")
        x += list(points)
        area = float(0.5 * np.linalg.norm(np.cross(points[tri[:, 1]] - points[tri[:, 0]], points[tri[:, 2]] - points[tri[:, 0]]), axis=1).sum())
        rows.append(dict(reference=ref, surface=surface, area_mm2=area * 1.01, **face,
                         **({} if vector is None else {"vector_area_mm2": [float(v) for v in vector]})))
    total = -P * sum((0.5 * np.cross(p[t[:, 1]] - p[t[:, 0]], p[t[:, 2]] - p[t[:, 0]]).sum(axis=0) for p, t in meshes), np.zeros(3))
    doc = dict(bodies=[], conditions=[dict(id="c1", kind="pressure", pa=pa, faces=list(faces))])
    record = dict(document=doc, values=dict(structure=dict(loads_n=dict(c1=[float(v) for v in total]))),
                  field=dict(nodes_m=pack(np.array(x) * 1e-3, "<f8"), boundary_faces=faces))
    return record, dict(contacts=[], bodies=[dict(id="a", measure=dict(volume=1.0), face_table=rows)])


def test_a_cone_pushes_with_its_base_and_the_mesh_with_the_polygon():
    n = 8
    record, solid = table([cone(n)], [(0.0, 0.0, -math.pi * R * R)])
    out = cad_amounts.of_record(record, solid)
    assert set(out) == {"net_force"}                                 # no area entry for a curved face, as before
    e = out["net_force"]["c1"]
    polygon = n / 2 * R * R * math.sin(2 * math.pi / n)
    assert e["quantity"] == "force_n" and e["faces"] == ["a/1"] and "reason" not in e
    assert e["asked"] == pytest.approx(P * math.pi * R * R, rel=1e-12)
    assert e["applied"] == pytest.approx(P * polygon, rel=1e-12)
    # the mesh's force is the solve's own sum of the consistent nodal loads
    assert e["applied"] == pytest.approx(np.linalg.norm(record["values"]["structure"]["loads_n"]["c1"]), rel=1e-12)
    assert e["off"] == pytest.approx(P * (math.pi * R * R - polygon), rel=1e-9) and e["differs"] is True
    assert e["gross"] == pytest.approx(P * solid["bodies"][0]["face_table"][0]["area_mm2"], rel=1e-12)
    # the two forces in N along the model's axes; the share is of the force asked
    assert e["asked_vector"] == pytest.approx([0, 0, P * math.pi * R * R], abs=1e-12) and e["off_of"] == "asked"
    assert e["applied_vector"] == pytest.approx(record["values"]["structure"]["loads_n"]["c1"], rel=1e-12)


def test_the_cone_s_difference_falls_as_the_square_of_its_pieces():
    shares = []
    for n in (8, 16, 32, 64, 128):
        e = cad_amounts.of_record(*table([cone(n)], [(0.0, 0.0, -math.pi * R * R)]))["net_force"]["c1"]
        shares.append(e["off"] / e["asked"])
        assert shares[-1] == pytest.approx(1 - math.sin(2 * math.pi / n) / (2 * math.pi / n), rel=1e-9)
    ratios = [a / b for a, b in zip(shares, shares[1:])]
    assert 3.9 < ratios[0] < ratios[1] < ratios[2] < ratios[3] < 4.0 and ratios[3] == pytest.approx(4.0, abs=2e-3)
    assert [e > 0.01 for e in shares] == [True, True, False, False, False]          # marked above one per cent


def test_closed_faces_push_with_nothing_and_are_not_marked():
    for mesh in (sphere(3), cylinder_side(12)):
        e = cad_amounts.of_record(*table([mesh], [(0.0, 0.0, 0.0)], surface="sphere"))["net_force"]["c1"]
        assert e["asked"] == 0.0 and e["applied"] < 1e-12 * e["gross"] and e["differs"] is False
    # the same side, its two ends cut into 12 and 16: the mesh pushes along the axis where nothing was asked, and is marked
    a, b = ring(12, 0.0), ring(16, H)
    x = np.vstack((a, b, [[0.0, 0.0, 0.0], [0.0, 0.0, H]]))
    # a fan from each end's centre makes each end's polygon; the side is the vector area between them (Stokes)
    bottom = [[24 + 4, k, (k + 1) % 12] for k in range(12)]           # wound so that both caps point the same way
    top = [[24 + 5, 12 + (k + 1) % 16, 12 + k] for k in range(16)]
    side = (x, np.array(bottom + top))
    e = cad_amounts.of_record(*table([side], [(0.0, 0.0, 0.0)], surface="cylinder"))["net_force"]["c1"]
    want = P * (8 * R * R * math.sin(2 * math.pi / 16) - 6 * R * R * math.sin(2 * math.pi / 12))
    assert e["asked"] == 0.0 and e["applied"] == pytest.approx(want, rel=1e-12) and e["off"] == e["applied"]
    assert e["differs"] is (want > cad_amounts.SHARE * cad_amounts.FLOOR * e["gross"]) and e["off_of"] == "gross"


def test_a_half_cylinder_keeps_its_force_where_its_area_would_say_it_lost():
    n = 3
    x, tri = cylinder_side(n, half=True)
    exact_area, meshed_area = math.pi * R * H, n * 2 * R * math.sin(math.pi / (2 * n)) * H
    assert meshed_area / exact_area < 0.96                            # an area entry would mark a loss of over 4 %
    e = cad_amounts.of_record(*table([(x, tri)], [(0.0, 2 * R * H, 0.0)], surface="cylinder"))["net_force"]["c1"]
    assert e["asked"] == pytest.approx(P * 2 * R * H, rel=1e-12) and e["off"] < 1e-12 * e["asked"] and e["differs"] is False


def test_no_exact_vector_or_a_covered_part_gives_no_asked_amount():
    record, solid = table([cone(8)], [None])
    e = cad_amounts.of_record(record, solid)["net_force"]["c1"]
    assert (e["asked"], e["off"], e["differs"], e["reason"], e["asked_vector"]) == (None, None, None, "no_exact", None)
    assert "off_of" not in e
    assert e["applied"] == pytest.approx(P * 4 * R * R * math.sin(math.pi / 4), rel=1e-12)
    record, solid = table([cone(8)], [(0.0, 0.0, -math.pi * R * R)], exposed_area_mm2=10.0)
    e = cad_amounts.of_record(record, solid)["net_force"]["c1"]
    assert (e["asked"], e["differs"], e["reason"]) == (None, None, "partly_covered")
    # one face without the vector leaves the whole condition open, the other is not counted alone
    record, solid = table([cone(8), sphere(1)], [(0.0, 0.0, -math.pi * R * R), None])
    e = cad_amounts.of_record(record, solid)["net_force"]["c1"]
    assert e["faces"] == ["a/1", "a/2"] and e["reason"] == "no_exact" and e["asked"] is None


def test_a_curved_second_order_face_pushes_with_its_curved_triangles():
    """Six-node triangles with their middle nodes on the circle: the cone's base rim is then a chain of parabolas, and the
    mesh pushes with the area inside them, (n/2) R^2 sin(2 pi/n) plus n times two thirds of chord times sag."""
    n = 8
    x, tri = cone(n)
    k = len(x)
    rim_middles = ring(n, H, start=math.pi / n, stop=2 * math.pi + math.pi / n)                                       # the arc's midpoints, on the circle
    apex_middles = 0.5 * ring(n, H)                                                     # the straight sides' midpoints
    middles = np.vstack((rim_middles, apex_middles))
    edges, nodes = [], []
    for j in range(n):
        edges.append(sorted((1 + j, 1 + (j + 1) % n)))
        nodes.append(rim_middles[j])
    for j in range(n):
        edges.append([0, 1 + j])
        nodes.append(apex_middles[j])
    order = np.lexsort((np.array(edges)[:, 1], np.array(edges)[:, 0]))
    record, solid = table([(x, tri)], [(0.0, 0.0, -math.pi * R * R)])
    record["field"].update(quadratic_edges=pack(np.array(edges)[order], "<u4"), edge_nodes_m=pack(np.array(nodes)[order] * 1e-3, "<f8"))
    e = cad_amounts.of_record(record, solid)["net_force"]["c1"]
    chord, sag = 2 * R * math.sin(math.pi / n), R * (1 - math.cos(math.pi / n))
    inside = n / 2 * R * R * math.sin(2 * math.pi / n) + n * 2 / 3 * chord * sag
    assert e["applied"] == pytest.approx(P * inside, rel=1e-12)
    assert e["off"] / e["asked"] < 0.001 and e["differs"] is False
    assert k == n + 1 and len(middles) == 2 * n


def test_plane_entries_are_as_before_and_a_mixed_pressure_has_both():
    plate = (np.array([[0, 0, 0], [5, 0, 0], [0, 5, 0]], dtype=float), np.array([[0, 2, 1]]))      # wound down: z-
    record, solid = table([plate, cone(8)], [(0.0, 0.0, -12.5), (0.0, 0.0, -math.pi * R * R)])
    solid["bodies"][0]["face_table"][0].update(surface="plane", area_mm2=12.5)
    out = cad_amounts.of_record(record, solid)
    assert out["conditions"]["c1"] == dict(quantity="force_n", asked=pytest.approx(P * 12.5), applied=pytest.approx(P * 12.5),
                                           differs=False, faces=["a/1"])
    assert out["net_force"]["c1"]["faces"] == ["a/2"]
