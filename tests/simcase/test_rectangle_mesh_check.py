# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``results.mesh_check`` of the rectangle heat and elasticity documents (docs/packages/simcase/mesh_check.md).

Registered on 2026-12-23 before the code; limits, cases and gates are not moved. G1 to G3: what a change says about the error, on
104 pairs with an exact field. G7: the corner exponents of the cases. G8 rigid motion and absolute temperature, G9 units and place,
G10 the check changes no result, G11 the change is that of two separate runs, G13 the choice of the second grid and its
refusals, G14 the documents that do not take the key."""

import copy
from functools import partial
import json
from pathlib import Path

import numpy as np
import pytest

import rectangle_mesh_check_cases as cases
from simcase import Document, DocumentError, rectangle_mesh_check, run
from simcase.mechanics_mesh_check import CHANGE_LIMIT, UNSURE_LIMIT, compare
from simcase.rectangle_mesh_check import shared_nodes, temperature_range

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
CLAMPED = {"left": {"x": "0 m", "y": "0 m"}}


def flat(u):
    return np.column_stack([u, np.zeros(len(u))])


def heat(cells, check=True, **entry):
    return document(cells, check, type="thermal.steady2d", thermal_conductivity="1 W/(m K)", **entry)


def elastic(cells, check=True, **entry):
    return document(cells, check, **{"type": "mechanics.elasticity2d", "plane": "stress", "youngs_modulus": "200 GPa",
                                     "poisson_ratio": 0.3, "prescribed_displacement": CLAMPED, **entry})


def thermoelastic(cells, check=True, **entry):
    return elastic(cells, check, **{"type": "mechanics.thermoelastic2d", "thermal_conductivity": "1 W/(m K)",
                                    "linear_expansion_coefficient": "1e-5 1/K", "stress_free_temperature": "300 K",
                                    "prescribed_temperature": {"left": "300 K"},
                                    "inward_heat_flux": {"top": "100 W/m^2"}, **entry})


def document(cells, check, **entry):
    entry = {k: v for k, v in entry.items() if v is not None}
    return {"openphysics": "0.3", "name": "rectangle", "materials": {}, "mesh": {"subdivision_count": list(cells)},
            "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1}},
            "physics": {"body": copy.deepcopy(entry)}, **({"results": {"mesh_check": check}} if check is not None else {})}


SHEAR = {"traction": {"right": ["0 Pa", "1 MPa"]}}
CRACK = {"side": "left", "mouth_position": ["0 m", "0.5 m"], "length": "0.25 m",
         "integration_annulus_radii": {"unit": "m", "values": [[0.1, 0.2]]}}
KINDS = {"heat": heat((6, 6), prescribed_temperature={"left": "300 K"}, inward_heat_flux={"top": "100 W/m^2"}),
         "elastic": elastic((8, 8), **SHEAR), "thermoelastic": thermoelastic((6, 6)),
         "crack": elastic((16, 16), prescribed_displacement={"bottom": {"x": "0 m", "y": "0 m"}},
                          traction={"top": ["0 Pa", "1 MPa"]}, edge_crack=CRACK)}


def solved(d):
    return run(Document.from_dict(copy.deepcopy(d)), verbose=False)


def fields(result):
    return result.fields if hasattr(result, "fields") else result._raw_arrays()


def check(d):
    return solved(d).summary()["mesh_check"]


def warned(result):
    return [d for d in result.summary()["diagnostics"] if d["code"] == "W-MESH-CHANGE"]


# ----------------------------------------------------------------------------- G1 to G3, G7

def measured():
    """(case, n, error, change) of every field of every pair, by the product's measures; the limit is for the larger change."""
    out = []
    for name, (solve, sizes) in cases.CASES.items():
        fields_ = {n: solve(n) for n in sorted({*sizes, *(cases.finer(name, n) for n in sizes)})}
        for n in sizes:
            a, b = fields_[n], fields_[cases.finer(name, n)]
            assert np.abs(a.mesh.nodes - b.mesh.nodes[a.same]).max() < 1e-12
            if a.temperature is not None:
                span = temperature_range(b.temperature, [] if a.held is None else [a.held], [])
                out.append((name, n, np.abs(a.temperature - a.exact_temperature).max() / np.ptp(b.exact_temperature),
                            np.abs(a.temperature - b.temperature[a.same]).max() / span))
            if a.displacement is not None:
                change, error = (compare(a.mesh.nodes, flat(a.displacement), b.mesh.nodes, flat(u), b.mesh.triangles,
                                         same=a.same) for u in (b.displacement, b.exact_displacement))
                out.append((name, n, error.deformation, max(change.deformation, change.total)))
    return out


def test_g1_to_g3_what_a_change_says_about_the_error():
    found = measured()
    assert sum(len(sizes) for _, sizes in cases.CASES.values()) == 104
    large, very = ([c for *_, e, c in found if e > limit] for limit in (0.15, 0.30))
    right = [c for *_, e, c in found if e < 0.05]
    settled = [e for *_, e, c in found if c <= CHANGE_LIMIT]
    count = lambda changes: sum(c > CHANGE_LIMIT for c in changes)                       # noqa: E731
    print(f"G1 {count(large)}/{len(large)}, above 30 % {count(very)}/{len(very)}; G2 {count(right)}/{len(right)}; "
          f"G3 {len(settled)} pairs, largest error {max(settled):.3f}, below 10 % {sum(e < 0.10 for e in settled)}")
    assert min(len(large), len(right), len(settled)) >= 20                               # fewer are not judged
    assert count(large) >= 0.95 * len(large) and count(very) == len(very)
    assert count(right) <= 0.10 * len(right)
    assert max(settled) <= 0.15 and sum(e < 0.10 for e in settled) >= 0.95 * len(settled)
    assert min(e for *_, e, c in found if c > UNSURE_LIMIT) > 0.05                       # "too coarse" is said of no right grid


def test_the_exact_fields_of_the_cases_solve_their_equations():
    """By central differences, before any finite element: equilibrium and Hooke's law of the cantilever field, and the corner
    exponents against the roots of their own closed equations (G7)."""
    p, h = np.random.default_rng(1).uniform([0.5, -0.4], [4.5, 0.4], (20, 2)), 1e-5
    for plane, nu in (("stress", 0.3), ("strain", 0.49)):
        field = partial(cases.cantilever_field, length=5.0, half=0.5, youngs_modulus=2e11, poisson_ratio=nu, plane=plane)
        du, ds = ([(field(p + d)[k] - field(p - d)[k]) / (2 * h) for d in h * np.eye(2)] for k in (0, 1))
        s = field(p)[1]
        assert np.abs(np.column_stack([ds[0][:, 0] + ds[1][:, 2], ds[0][:, 2] + ds[1][:, 1]])).max() < 1e-6 * np.abs(s).max()
        strain = np.column_stack([du[0][:, 0], du[1][:, 1], du[0][:, 1] + du[1][:, 0]])
        e, v = (2e11, nu) if plane == "stress" else (2e11 / (1 - nu**2), nu / (1 - nu))
        hooke = np.column_stack([s[:, 0] - v * s[:, 1], s[:, 1] - v * s[:, 0], 2 * (1 + v) * s[:, 2]]) / e
        assert np.abs(strain - hooke).max() < 1e-6 * np.abs(hooke).max()
    k = 3 - 4 * 0.3
    for angle, faces, closed in (
            (270, ("free", "free"), lambda x, w: abs(np.sin(x * w)) - abs(x * np.sin(w))),
            (270, ("clamped", "clamped"), lambda x, w: abs(k * np.sin(x * w)) - abs(x * np.sin(w))),
            (90, ("clamped", "free"), lambda x, w: np.sin(x * w)**2 - ((k + 1)**2 - 4 * x**2 * np.sin(w)**2) / (4 * k))):
        x = cases.corner_exponent(angle, faces, k)[0]
        assert abs(closed(x, np.radians(angle))) < 1e-10, (angle, faces, x)
    assert cases.inclusion_exponent(10)[0] == pytest.approx(0.7317, abs=1e-4)


# ----------------------------------------------------------------------------- G8, G9

def test_g8_a_rigid_motion_and_an_absolute_temperature_do_not_count():
    a, b = (cases.CASES["cantilever 5"][0](n) for n in (4, 8))
    move = lambda m, s: s * np.column_stack([3 - m.nodes[:, 1], m.nodes[:, 0] - 1])       # noqa: E731
    size = 1000 * np.abs(b.displacement).max()
    get = lambda s: compare(a.mesh.nodes, flat(a.displacement + move(a.mesh, s)), b.mesh.nodes,      # noqa: E731
                            flat(b.displacement + move(b.mesh, s)), b.mesh.triangles, same=a.same).deformation
    assert get(size) == pytest.approx(get(0.0), rel=1e-6)
    warm = lambda t: heat((6, 6), prescribed_temperature={"left": f"{300 + t} K"},        # noqa: E731
                          convection={"top": {"heat_transfer_coefficient": "3 W/(m^2 K)", "ambient_temperature": f"{350 + t} K"}})
    one, two = check(warm(0)), check(warm(1000))
    assert two["temperature_change"] == pytest.approx(one["temperature_change"], rel=1e-6)
    assert two["temperature_range"]["value"] == pytest.approx(50.0, rel=1e-9)


def test_g9_units_and_place():
    metres = KINDS["elastic"]
    millimetres = copy.deepcopy(metres)
    millimetres["geometry"].update(length_unit="mm", domain={"xmin": 0, "xmax": 1000, "ymin": 0, "ymax": 1000})
    moved = copy.deepcopy(metres)
    moved["geometry"]["domain"] = {"xmin": 1000, "xmax": 1001, "ymin": 1000, "ymax": 1001}
    a, b, c = (check(d) for d in (metres, millimetres, moved))
    drop = lambda e: {k: v for k, v in e.items() if k not in ("solve_seconds", "next_step", "statement")}     # noqa: E731
    assert drop(a) == drop(b) and a["verdict"] == c["verdict"]
    assert a["von_mises_stress_peak"]["rule"] == c["von_mises_stress_peak"]["rule"] == "unbounded"
    for key in ("displacement_change", "displacement_change_with_rigid_motion"):
        assert c[key] == pytest.approx(a[key], rel=1e-6)


# ----------------------------------------------------------------------------- G10, G11

@pytest.mark.parametrize("kind", list(KINDS))
def test_g10_g11_the_results_stay_and_the_change_is_that_of_two_runs(kind):
    d = KINDS[kind]
    n = d["mesh"]["subdivision_count"]
    on, off, absent, twice = (solved(x) for x in (d, {**d, "results": {"mesh_check": False}}, {**d, "results": {}},
                                                  {**d, "results": {}, "mesh": {"subdivision_count": [2 * k for k in n]}}))
    a, b = fields(on), fields(twice)
    for other in (off, absent):
        assert {k: np.asarray(v).tobytes() for k, v in fields(other).items()} == \
            {k: np.asarray(v).tobytes() for k, v in a.items()}
        assert "mesh_check" not in other.summary() and not warned(other)
    entry = on.summary()["mesh_check"]
    assert entry["second_cells"] == [2 * k for k in n] and entry["second_grid"] == "twice"
    same = shared_nodes(n, 4 if kind == "crack" else 0)
    offset = np.abs(a["node_coordinates"] - b["node_coordinates"][same]).max()
    assert offset <= (1e-6 if kind == "crack" else 1e-15)          # the crack faces' copies are moved by a sliver of a cell
    judged = []
    if "temperature" in a:
        t, p = b["temperature"], d["physics"]["body"]
        given = [float(v.split()[0]) for v in p["prescribed_temperature"].values()]
        span = max(t.max(), *given) - min(t.min(), *given)
        judged.append(np.abs(a["temperature"] - t[same]).max() / span)
        assert entry["temperature_change"] == pytest.approx(judged[-1], rel=1e-12)
    if "displacement" in a:
        u, v = a["displacement"], b["displacement"]
        plain = np.linalg.norm(u - v[same], axis=1).max() / np.linalg.norm(v, axis=1).max()
        assert entry["displacement_change_with_rigid_motion"] == pytest.approx(plain, rel=1e-12)
        change = compare(a["node_coordinates"], flat(u), b["node_coordinates"], flat(v), b["triangles"], same=same)
        assert entry["displacement_change"] == pytest.approx(change.deformation, rel=1e-12)
        judged += [plain, change.deformation]
    if kind == "crack":
        j = [r.summary()["crack_tip"]["j_integral"]["values"][0] for r in (on, twice)]
        assert entry["not_judged"]["crack_tip_change"]["j_integral"][0] == pytest.approx(abs(j[0] - j[1]) / j[1], rel=1e-12)
    assert bool(warned(on)) == (max(judged) > CHANGE_LIMIT) == ("next_step" in entry)
    assert "mesh check: " + entry["statement"] in "\n".join(on.log if hasattr(on, "log") else on._log)


def test_the_verdicts_and_their_words():
    coarse = check(elastic((2, 1), **SHEAR))
    assert coarse["verdict"] == "too_coarse" and "too coarse to judge" in coarse["statement"]
    assert "good enough" not in coarse["statement"] and coarse["next_step"]["cells"] == [4, 2]
    result = solved(elastic((16, 16), **SHEAR))
    unsure = result.summary()["mesh_check"]
    assert unsure["verdict"] == "not_shown" and CHANGE_LIMIT < unsure["displacement_change"] <= UNSURE_LIMIT
    assert "16 x 16 grid is not shown to be right, and the change is mostly its own error" in unsure["statement"]
    assert "next, try mesh.subdivision_count [32, 32]" in unsure["statement"]
    assert unsure["statement"].startswith(warned(result)[0]["message"]) and warned(result)[0]["path"] == "mesh.subdivision_count"
    fine = check(KINDS["thermoelastic"])
    assert fine["verdict"] in ("speaks_for_temperature_and_displacement", "not_shown")
    assert {"heat_flux_peak", "von_mises_stress_peak"} <= set(fine) and "stresses are not judged" not in fine["statement"]
    warm = check(heat((8, 8), prescribed_temperature={"left": "300 K"}, heat_source_density="100 W/m^3"))
    assert warm["verdict"] == "speaks_for_temperature" and "speaks for the temperature on the 8 x 8 grid" in warm["statement"]
    assert "fixed by the loads" in warm["not_judged"]["note"]                      # the heat of one held side is the source's


def test_a_field_that_is_rounding_is_not_compared():
    even = solved(heat((8, 8), prescribed_temperature={"left": "350 K"}, convection={
        "right": {"heat_transfer_coefficient": "5 W/(m^2 K)", "ambient_temperature": "350 K"}}))
    assert even.summary()["mesh_check"]["verdict"] == "rounding" and not warned(even)
    assert "no temperature difference to compare" in even.summary()["mesh_check"]["statement"]
    all_round = {side: {"x": "0 m", "y": "0 m"} for side in ("left", "right", "bottom", "top")}
    still = solved(thermoelastic((8, 8), prescribed_displacement=all_round, prescribed_temperature={"left": "400 K"},
                                 inward_heat_flux=None))
    entry = still.summary()["mesh_check"]                                          # held all round and heated evenly
    assert entry["verdict"] == "rounding" and not warned(still) and "displacement_change" not in entry
    assert "no displacement to compare" in entry["statement"]


# ----------------------------------------------------------------------------- G13, G14

def test_g13_the_second_grid():
    from simcase.rectangle_mesh_check import second_grid
    source = dict(prescribed_temperature={"left": "300 K"}, heat_source_density="1 W/m^3")

    def grid(d):
        doc = Document.from_dict(copy.deepcopy(d))
        doc.validate()
        return second_grid(doc)
    assert (grid(heat((158, 158), **source)).cells, grid(heat((158, 158), **source)).half) == ((316, 316), False)
    large = grid(heat((160, 160), **source))
    assert large.cells == (80, 80) and large.half and "200000 triangles" in large.reason
    for cells, why in (((161, 160), "odd count"), ((60000, 2), "too few")):
        with pytest.raises(DocumentError, match=f"no second grid.*{why}") as err:
            grid(heat(cells, **source))
        assert err.value.path == "results.mesh_check" and err.value.code == "E-DOMAIN"
    crack = copy.deepcopy(KINDS["crack"])
    crack["mesh"]["subdivision_count"] = [200, 200]
    assert grid(crack).cells == (100, 100)
    crack["physics"]["body"]["edge_crack"]["length"] = "0.255 m"                    # 51 cells: no whole number of the half grid
    with pytest.raises(DocumentError, match="no second grid.*does not take 100 x 100 cells.*whole number of grid spacings"):
        grid(crack)


def test_the_half_grid_and_a_crack_on_it():
    d = copy.deepcopy(KINDS["crack"])
    d["mesh"]["subdivision_count"] = [160, 160]
    entry = check(d)
    assert entry["second_grid"] == "half" and entry["second_cells"] == [80, 80]
    assert "whose own error is most" not in entry["statement"] and "its own error" not in entry["statement"]
    assert 0 < entry["displacement_change_with_rigid_motion"] < CHANGE_LIMIT


@pytest.mark.parametrize("name", ["transient_thermal_boundary", "joule_rectangle", "fiber", "multiphysics_heated_slab"])
def test_g14_other_documents_refuse_the_key(name):
    d = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    d["results"] = {**d.get("results", {}), "mesh_check": True}
    with pytest.raises(DocumentError, match="mesh_check"):
        Document.from_dict(d).validate()


def test_studio_refuses_the_key_on_heat_documents():
    from fastapi.testclient import TestClient
    from simcase.studio import app
    with TestClient(app) as client:
        for route in ("validate", "run"):
            reply = client.post(f"/api/thermal/{route}", json={"doc": KINDS["heat"], "client_revision": 0, "request_seq": 0}).json()
            assert not reply["ok"] and reply["error"]["path"] == "results.mesh_check"
            assert "does not show the mesh check of a heat document yet" in reply["error"]["message"]


@pytest.mark.parametrize("make", [partial(heat, prescribed_temperature={"left": "300 K"}, heat_source_density="1 W/m^3"),
                                  partial(elastic, **SHEAR), thermoelastic], ids=["heat", "elastic", "thermoelastic"])
def test_a_second_solve_that_fails_keeps_the_result(monkeypatch, make):
    plain = solved(make([4, 4], check=False))

    second = rectangle_mesh_check._second

    def fails(*_a):
        raise MemoryError("8 GB")
    monkeypatch.setattr(rectangle_mesh_check, "_second", lambda _solve, *args: second(fails, *args))
    result = solved(make([4, 4]))
    entry, (warning,) = result.summary()["mesh_check"], [d for d in result.doc.diagnostics if d.code == "W-MESH-CHANGE"]
    assert entry == {"checked": False, "verdict": "not_compared", "statement": warning.message}
    assert warning.path == "mesh.subdivision_count"
    assert warning.message == "the mesh was not checked: the second solve failed: not enough memory (8 GB)"
    assert all(np.array_equal(value, fields(result)[key]) for key, value in fields(plain).items())


@pytest.mark.parametrize("fault", [NotImplementedError("later"), RecursionError(), KeyError("x")])
def test_a_fault_in_the_program_is_no_failed_solve(monkeypatch, fault):
    """Neither is an error of the comparison itself, which comes after both solves."""
    def fails(*_a, **_k):
        raise fault
    with pytest.raises(type(fault)):
        rectangle_mesh_check._second(fails)
    monkeypatch.setattr(rectangle_mesh_check, "compare", lambda *a, **k: fails() if isinstance(fault, KeyError) else int("no number"))
    with pytest.raises(KeyError if isinstance(fault, KeyError) else ValueError):
        solved(elastic((4, 4), **SHEAR))
