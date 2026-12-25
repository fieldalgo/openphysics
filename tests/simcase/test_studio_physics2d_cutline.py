# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The cut line of Studio's 2D pages (workspace-physics2d-cutline.mjs): one component for every 2D adapter.

Registered before the implementation (checks C1-C5 here; C6 is the browser script, C7 the time):
- C1 values: every sample of every field equals this test's own evaluation of the record's arrays with the field's
  shape functions (P0 one value per triangle, P1 linear, P2 the six-node quadratic) within 1e-12 of the field's size;
  every sample lies on the line and in the triangle it names. On flow (P2 velocity), conjugate heat (P0 heat flux) and
  porous seepage (P0 Darcy flux).
- C2 gaps: a line through the flow's post has no sample inside the post, a gap there, and its chart breaks there; the
  midpoint of every gap is outside the mesh and the midpoint between two consecutive samples outside a gap inside it.
- C3 interfaces: on the conjugate example, a line across the chip's top edge gives two rows there, one per region
  named; the temperature is the same on both sides and the heat flux (P0) is not.
- C4 CSV: the text equals this test's own writing of the cut (header, units, regions, empty masked cells) byte for
  byte.
- C5 every adapter: a line across the first example of every registered adapter passes C1's check.
"""
from __future__ import annotations

import base64
import copy
import json
import subprocess

import numpy as np
import pytest

from simcase.studio import physics2d_runs as pr

import studio_frame_cases as c
from studio_shell_cases import js_number

RUNNER = c.HERE / "studio_cutline_runner.mjs"
FILES = {"flow2d": "physics2d-examples.json", "conjugate2d": "physics2d-conjugate-examples.json",
         "porous2d": "physics2d-porous-examples.json", "semiconductor2d": "physics2d-semiconductor-examples.json",
         "electrochem2d": "physics2d-electrochem-examples.json", "contact2d": "physics2d-contact-examples.json",
         "acoustics2d": "physics2d-acoustics-examples.json"}


class Conn:
    def __init__(self):
        self.messages = []

    def send(self, message):
        self.messages.append(message)

    def close(self):
        pass


_RECORDS = {}


def record_of(adapter, name=None):
    """The record of a shipped example (its adapter's first without a name), solved once per module."""
    examples = json.loads((c.STATIC / FILES[adapter]).read_text(encoding="utf-8"))
    name = name or examples[0]["name"]
    if (adapter, name) not in _RECORDS:
        _RECORDS[adapter, name] = _solve(adapter, name)
    return _RECORDS[adapter, name]


def _solve(adapter, name):
    examples = json.loads((c.STATIC / FILES[adapter]).read_text(encoding="utf-8"))
    doc = next(x["document"] for x in examples if x["name"] == name)
    conn = Conn()
    pr.child(pr.ADAPTERS[adapter], copy.deepcopy(doc), conn)
    kind, body = conn.messages[-1]
    assert kind == "done", body
    return body["record"]


def cut(record, *lines):
    done = subprocess.run([c.node_exe(), str(RUNNER), c.STATIC.as_uri() + "/"],
                          input=json.dumps({"record": record, "lines": list(lines)}), capture_output=True, text=True,
                          encoding="utf-8")
    assert done.returncode == 0, done.stdout + done.stderr
    out = json.loads(done.stdout)
    for o in out:
        assert "error" not in o, o
    return out


def arrays(record):
    m = record["mesh"]
    xy = np.frombuffer(base64.b64decode(m["nodes"]), "<f8").reshape(-1, 2)
    tri = np.frombuffer(base64.b64decode(m["triangles"]), "<u4").reshape(-1, 3).astype(np.int64)
    edges = (np.frombuffer(base64.b64decode(m["edges"]), "<u4").reshape(-1, 2).astype(np.int64)
             if m.get("edges") else np.zeros((0, 2), np.int64))
    return xy, tri, {tuple(sorted(e)): k for k, e in enumerate(edges.tolist())}


def field_arrays(record):
    """name -> (order, values (float64 from the record's float32), components, component)."""
    out = {}
    for f in record["fields"]:
        order = "p0" if f["where"] == "triangles" else "p2" if f.get("interpolation") == "p2" else "p1"
        out[f["name"]] = (order, np.frombuffer(base64.b64decode(f["values"]), "<f4").astype(np.float64), 1, 0)
    v = record.get("vector")
    if v:
        order = v.get("interpolation", "p1")
        values = np.frombuffer(base64.b64decode(v["values"]), "<f4").astype(np.float64)
        out[f"{v['name']}:x"] = (order, values, 2, 0)
        out[f"{v['name']}:y"] = (order, values, 2, 1)
    return out


def barycentric(xy, tri, t, p):
    a, b, cc = xy[tri[t]]
    m = np.array([[a[0] - cc[0], b[0] - cc[0]], [a[1] - cc[1], b[1] - cc[1]]])
    l1, l2 = np.linalg.solve(m, np.asarray(p) - cc)
    return np.array([l1, l2, 1 - l1 - l2])


def expected(fields, name, t, p, xy, tri, edge_of):
    """This test's evaluation of a field at point p of triangle t with its own shape functions."""
    order, v, comps, k = fields[name]
    if order == "p0":
        return v[comps * t + k]
    lam = np.clip(barycentric(xy, tri, t, p), 0, None)
    lam = lam / lam.sum()
    a, b, cc = tri[t]
    if order == "p1":
        return sum(lam[i] * v[comps * n + k] for i, n in enumerate((a, b, cc)))
    n = len(xy)
    mids = [n + edge_of[tuple(sorted(e))] for e in ((a, b), (b, cc), (cc, a))]
    w = [lam[0] * (2 * lam[0] - 1), lam[1] * (2 * lam[1] - 1), lam[2] * (2 * lam[2] - 1),
         4 * lam[0] * lam[1], 4 * lam[1] * lam[2], 4 * lam[2] * lam[0]]
    return sum(wi * v[comps * d + k] for wi, d in zip(w, [a, b, cc, *mids]))


def complex_values(record, fields, t, p, xy, tri, edge_of):
    """C8: a record's complex field (record.complex) at p: |p|, the phase and the level of this test's own P2
    interpolation of |p| exp(i phase) rebuilt from the record's arrays; {} for a record without one."""
    cx = record.get("complex")
    if not cx:
        return {}
    mag, ph = fields[cx["magnitude"]][1], np.nan_to_num(fields[cx["phase"]][1])
    k = np.pi / 180 if cx.get("phase_unit") == "deg" else 1.0
    parts = {"re": ("p2", mag * np.cos(ph * k), 1, 0), "im": ("p2", mag * np.sin(ph * k), 1, 0)}
    z = complex(expected(parts, "re", t, p, xy, tri, edge_of), expected(parts, "im", t, p, xy, tri, edge_of))
    a = abs(z)
    out = {cx["magnitude"]: a,
           cx["phase"]: None if a < cx["phase_floor"] * mag.max() else float(np.degrees(np.angle(z)) if k != 1 else np.angle(z))}
    if cx.get("level"):
        out[cx["level"]] = 20 * np.log10(a / (np.sqrt(2) * cx["reference_rms"])) if a > 0 else None
    return out


def masked_triangles(record, name):
    f = next((x for x in record["fields"] if x["name"] == name), None)
    if not f or not f.get("mask"):
        return None
    m = record["masks"][f["mask"]]
    tri = arrays(record)[1]
    if m.get("all"):
        return np.ones(len(tri), bool)
    if m.get("triangles") is not None:
        return np.frombuffer(base64.b64decode(m["triangles"]), np.uint8).astype(bool)
    nodes = np.frombuffer(base64.b64decode(m["nodes"]), np.uint8).astype(bool)
    return nodes[tri].any(axis=1)


def check_values(record, out):
    """C1 on one cut: every sample on the line, in its triangle, every value this test's own."""
    xy, tri, edge_of = arrays(record)
    a, b = np.asarray(out["a"]), np.asarray(out["b"])
    length = np.hypot(*(b - a))
    fields = field_arrays(record)
    sizes = {k: np.nanmax(np.abs(v)) if v.size else 0.0 for k, (_o, v, _c, _k) in fields.items()}
    masks = {k: masked_triangles(record, k) for k in fields}
    assert set(f["name"] for f in out["fields"]) == set(fields)
    for f in out["fields"]:
        assert f["order"] == fields[f["name"]][0], f
    checked = 0
    for r in out["rows"]:
        p = np.array([r["x"], r["y"]])
        d, e = b - a, p - a
        assert abs(d[0] * e[1] - d[1] * e[0]) <= 1e-12 * length * length
        assert abs(r["s"] - np.hypot(*(p - a))) <= 1e-12 * length
        assert barycentric(xy, tri, r["triangle"], p).min() >= -1e-9
        derived = complex_values(record, fields, r["triangle"], p, xy, tri, edge_of)
        for name, value in r["values"].items():
            if name in derived:                     # C8: from the interpolated complex pressure
                want = derived[name]
                if want is None:
                    assert value is None, (name, r)
                else:
                    assert abs(value - want) <= 1e-9 * max(sizes[name], 1.0), (name, value, want)
                checked += 1
                continue
            m = masks[name]
            if m is not None and m[r["triangle"]]:
                assert value is None, (name, r)
                continue
            want = expected(fields, name, r["triangle"], p, xy, tri, edge_of)
            assert abs(value - want) <= 1e-12 * max(sizes[name], np.finfo(float).tiny), (name, value, want)
            checked += 1
    assert checked
    return checked


def inside_mesh(record, p):
    xy, tri, _ = arrays(record)
    a, b, cc = xy[tri[:, 0]], xy[tri[:, 1]], xy[tri[:, 2]]
    det = (b[:, 1] - cc[:, 1]) * (a[:, 0] - cc[:, 0]) + (cc[:, 0] - b[:, 0]) * (a[:, 1] - cc[:, 1])
    l1 = ((b[:, 1] - cc[:, 1]) * (p[0] - cc[:, 0]) + (cc[:, 0] - b[:, 0]) * (p[1] - cc[:, 1])) / det
    l2 = ((cc[:, 1] - a[:, 1]) * (p[0] - cc[:, 0]) + (a[:, 0] - cc[:, 0]) * (p[1] - cc[:, 1])) / det
    return bool(np.any((l1 >= -1e-9) & (l2 >= -1e-9) & (1 - l1 - l2 >= -1e-9)))


@pytest.fixture(scope="module")
def flow():
    return record_of("flow2d", "flow_channel_post")


@pytest.fixture(scope="module")
def conjugate():
    return record_of("conjugate2d", "conjugate_chip_channel")


def test_c1_flow_p2_velocity_and_p1_fields_are_the_shape_functions(flow):
    (o,) = cut(flow, {"a": [0.0, 0.0013], "b": [0.02, 0.0031]})
    assert any(f["order"] == "p2" for f in o["cut"]["fields"])
    assert check_values(flow, o["cut"]) > 1000


def test_c1_the_p2_values_inside_a_triangle_are_quadratic_not_the_maps_linear_pieces(flow):
    """At a triangle's centroid the P2 value differs from the linear sub-triangle drawing whenever the field curves."""
    (o,) = cut(flow, {"a": [0.0, 0.0021], "b": [0.02, 0.0021]})
    xy, tri, edge_of = arrays(flow)
    differ = 0
    for r in o["cut"]["rows"]:
        p = np.array([r["x"], r["y"]])
        lam = barycentric(xy, tri, r["triangle"], p)
        order, v, comps, k = field_arrays(flow)["velocity:x"]
        a, b, cc = tri[r["triangle"]]
        linear = sum(lam[i] * v[comps * n + k] for i, n in enumerate((a, b, cc)))
        if abs(r["values"]["velocity:x"] - linear) > 1e-6 * np.abs(v).max():
            differ += 1
    assert differ > 10


def test_c1_conjugate_and_porous_p0_fields(conjugate):
    (o,) = cut(conjugate, {"a": [0.0, 0.0005], "b": [0.02, 0.0025]})
    assert check_values(conjugate, o["cut"]) > 1000
    porous = record_of("porous2d", "porous_sheet_pile_seepage")
    (o,) = cut(porous, {"a": [-30.0, 2.0], "b": [30.0, 8.0]})
    assert any(f["order"] == "p0" for f in o["cut"]["fields"])
    assert check_values(porous, o["cut"]) > 500


def test_c2_a_line_through_the_post_has_a_gap_there_and_no_zero(flow):
    (o,) = cut(flow, {"a": [0.0, 0.002], "b": [0.02, 0.002], "field": "speed"})
    cutline = o["cut"]
    assert len(cutline["gaps"]) == 1
    s0, s1 = cutline["gaps"][0]
    assert 0.0053 < s0 < 0.0055 and 0.0065 < s1 < 0.0067          # the post's chord at y = 2 mm (x = s)
    assert not any(s0 + 1e-12 < r["s"] < s1 - 1e-12 for r in cutline["rows"])
    assert not inside_mesh(flow, [0.0 + (s0 + s1) / 2, 0.002])
    rows = cutline["rows"]
    for r, q in zip(rows, rows[1:]):
        mid = (r["s"] + q["s"]) / 2
        if not (s0 <= mid <= s1):
            assert inside_mesh(flow, [mid, 0.002]), mid
    assert 'data-p2d-cut-pieces="2"' in o["svg"] and o["svg"].count("data-p2d-cut-gap") == 1
    assert f"gaps (outside the body, no rows): {js_number(s0)} to {js_number(s1)} m" in o["csv"].splitlines()[0]


def test_c3_the_chip_s_top_edge_gives_one_row_per_region(conjugate):
    # x = 7.51 mm: between the mesh's node columns, so the line crosses the edge inside one triangle pair
    (o,) = cut(conjugate, {"a": [0.00751, 0.0], "b": [0.00751, 0.003], "field": "heat_flux"})
    crossings = o["cut"]["interfaces"]
    assert len(crossings) == 1 and abs(crossings[0]["s"] - 0.001) <= 1e-15
    assert (crossings[0]["from"], crossings[0]["to"]) == ("chip", "background")      # upwards: out of the chip
    at = [r for r in o["cut"]["rows"] if abs(r["s"] - 0.001) <= 1e-15]
    assert [r["region"] for r in at] == ["chip", "background"]
    temps = [r["values"]["temperature"] for r in at]
    assert abs(temps[0] - temps[1]) <= 1e-12 * max(abs(t) for t in temps)
    assert at[0]["values"]["heat_flux"] != at[1]["values"]["heat_flux"]
    assert o["svg"].count("data-p2d-cut-interface") == 1
    check_values(conjugate, o["cut"])


def test_c4_the_csv_is_this_test_s_own_writing(conjugate):
    (o,) = cut(conjugate, {"a": [0.0075, 0.0], "b": [0.0075, 0.003], "instant": "t = 1 s"})
    cl = o["cut"]

    def q(s):
        s = str(s)
        return '"' + s.replace('"', '""') + '"' if any(ch in s for ch in ',"\n') else s

    def num(v):
        return "" if v is None else js_number(v)
    orders = "; ".join(f"{f['title']}: {f['order'].upper()}" + (" (vertex values; the solution is P2)" if f.get("vertex_of") else "")
                       for f in cl["fields"])
    gaps = ", ".join(f"{num(a)} to {num(b)} m" for a, b in cl["gaps"]) or "none"
    lines = [f"# cut line from ({num(cl['a'][0])}, {num(cl['a'][1])}) m to ({num(cl['b'][0])}, {num(cl['b'][1])}) m, "
             f"t = 1 s; orders: {orders}; gaps (outside the body, no rows): {gaps}",
             ",".join(q(h) for h in ["s (m)", "x (m)", "y (m)", "region",
                                      *(f"{f['title']} ({f['unit']})" if f["unit"] and f["unit"] != "1" else f["title"]
                                        for f in cl["fields"])])]
    lines += [",".join([num(r["s"]), num(r["x"]), num(r["y"]), q(r["region"]),
                        *(num(r["values"][f["name"]]) for f in cl["fields"])]) for r in cl["rows"]]
    assert o["csv"] == "\n".join(lines) + "\n"
    assert ",chip," in o["csv"] and ",background," in o["csv"] and "(W/m²)" in o["csv"]


@pytest.mark.parametrize("adapter", sorted(FILES))
def test_c5_every_adapter_s_record_reads_by_its_shape_functions(adapter):
    record = record_of(adapter)
    xy, _tri, _ = arrays(record)
    lo, hi = xy.min(axis=0), xy.max(axis=0)
    (o,) = cut(record, {"a": [float(lo[0]), float(lo[1] + 0.3 * (hi[1] - lo[1]))],
                        "b": [float(hi[0]), float(lo[1] + 0.7 * (hi[1] - lo[1]))]})
    assert o["cut"]["rows"]
    check_values(record, o["cut"])
    regions = set(r["region"] for r in o["cut"]["rows"])
    names = record["mesh"].get("region_names")
    assert regions <= set(names) if names else all(x.startswith("part ") for x in regions)


def test_the_record_names_each_triangle_s_region_when_the_kind_does(conjugate, flow):
    reg = np.frombuffer(base64.b64decode(conjugate["mesh"]["regions"]), "<u4")
    assert conjugate["mesh"]["region_names"] == ["chip", "background"] and len(reg) == conjugate["mesh"]["triangle_count"]
    assert set(reg.tolist()) == {0, 1}
    contact = record_of("contact2d")
    assert "regions" not in contact["mesh"]          # the kind does not say: the page takes the mesh's parts
    (o,) = cut(contact, {"a": [0.0, -0.004], "b": [0.0, 0.004]})
    assert {r["region"] for r in o["cut"]["rows"]} <= {"part 1", "part 2"}


def test_c8_the_acoustic_phase_comes_from_the_interpolated_complex_pressure():
    """C8 (after a user's review, 2026-12-25): |p|, the phase and the SPL of an acoustic record are read from the
    complex pressure interpolated with the P2 weights, not by interpolating the wrapped phase. On the lined duct at
    2000 Hz, along a line where the phase passes ±180 degrees in many triangles, every sample agrees with this test's own
    P2 interpolation of the complex pressure the solve returns (full precision, not the record): the phase within 0.01
    degrees where |p| is at least 1e-3 of its largest on the line, |p| within 1e-6 of its largest, the SPL within
    1e-4 dB there; the phase chart stays within ±180 degrees."""
    import importlib
    a = importlib.import_module(pr.ADAPTERS["acoustics2d"])
    doc = copy.deepcopy(next(x["document"] for x in json.loads((c.STATIC / FILES["acoustics2d"]).read_text(encoding="utf-8"))
                             if x["name"] == "porous_lined_duct"))
    document = a.read(doc)
    meshed = a.mesh(document)
    result = a.solve(document, meshed)
    record = a.record(result)
    record["mesh"].update(pr.regions_of(result, record["mesh"]))
    p = np.asarray(result.arrays()["acoustic_pressure"])[-1]        # 2000 Hz, the record's shown frequency
    (o,) = cut(record, {"a": [0.0, 0.01395], "b": [0.32, 0.02835]})
    xy, tri, edge_of = arrays(record)
    fields = {"re": ("p2", p.real.astype(np.float64), 1, 0), "im": ("p2", p.imag.astype(np.float64), 1, 0)}
    rows = o["cut"]["rows"]
    want = np.array([complex(expected(fields, "re", r["triangle"], np.array([r["x"], r["y"]]), xy, tri, edge_of),
                             expected(fields, "im", r["triangle"], np.array([r["x"], r["y"]]), xy, tri, edge_of)) for r in rows])
    size = np.abs(want).max()
    got_abs = np.array([r["values"]["acoustic_pressure_magnitude"] for r in rows], dtype=float)
    assert np.all(np.abs(got_abs - np.abs(want)) <= 1e-6 * size)
    strong = np.abs(want) >= 1e-3 * size
    got_phase = np.array([np.nan if r["values"]["acoustic_pressure_phase"] is None else r["values"]["acoustic_pressure_phase"]
                          for r in rows], dtype=float)
    off = np.abs((got_phase - np.degrees(np.angle(want)) + 180) % 360 - 180)
    assert np.all(off[strong] <= 0.01), off[strong].max()
    crossings = sum(1 for k in range(1, len(rows)) if abs(got_phase[k] - got_phase[k - 1]) > 180)
    assert crossings >= 1                    # the line does pass ±180 degrees (twice; first written as > 5, a guess)
    assert np.nanmax(np.abs(got_phase)) <= 180 + 1e-9
    spl = np.array([r["values"]["sound_pressure_level"] for r in rows], dtype=float)
    want_spl = 20 * np.log10(np.abs(want) / (np.sqrt(2) * 20e-6))
    assert np.all(np.abs(spl[strong] - want_spl[strong]) <= 1e-4)


def test_c9_a_p2_solution_kept_at_its_vertices_says_so_on_the_curve(conjugate):
    """C9 (after a user's review, 2026-12-25): a field the record keeps at the vertices of a P2 solution (the chip's
    temperature at element_order 2) is read linearly and says so where it is read: the record marks it
    (vertex_values_of "p2"), the cut line's field names it, the chart carries the words, and the CSV header too."""
    spec = next(f for f in conjugate["fields"] if f["name"] == "temperature")
    assert spec.get("vertex_values_of") == "p2"
    (o,) = cut(conjugate, {"a": [0.0075, 0.0], "b": [0.0075, 0.003], "field": "temperature"})
    f = next(x for x in o["cut"]["fields"] if x["name"] == "temperature")
    assert f["order"] == "p1" and f["vertex_of"] == "p2"
    assert "vertex values; the solution is P2" in o["svg"]
    assert "T: P1 (vertex values; the solution is P2)" in o["csv"].splitlines()[0]
    others = [x for x in o["cut"]["fields"] if x["name"] != "temperature"]
    assert all("vertex_of" not in x for x in others)
