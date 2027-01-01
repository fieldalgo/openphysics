# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The CAD natural frequency corpus (cad_modes_cases.json) checked on its own: the file is what its builder
(cad_modes_values.py) writes, every reference is recomputed from the oracle (cad_modes_oracle.py), the oracle
is checked against independent computations (the bar's equation for equal materials, numerical integrals of
the effective mass, the beam's slender limit and its convergence), the stored scikit-fem record is the one its
generator wrote, and the gates are contract version 17 section 8's. No implementation of version 17 is
involved; which cases are wired (run by test_cad_modes_runner.py) is the builder's WIRED."""
import hashlib
import json
import math
from pathlib import Path

import cad_modes_oracle as O
import cad_modes_values as V
import numpy as np
import pytest
from scipy import integrate, optimize

HERE = Path(__file__).parent
CORPUS = json.loads((HERE / "cad_modes_cases.json").read_text(encoding="utf-8"))
CASES = {c["id"]: c for c in CORPUS["cases"]}
RECORD = json.loads((HERE / "reference_values" / "skfem" / "cad_modes_cantilever3d.json").read_text(encoding="utf-8"))
STEEL, S0, AL = (CORPUS["materials"][k] for k in ("steel", "steel_nu0", "aluminium_nu0"))


def step(cid, op, label=None):
    found = [s for s in CASES[cid]["steps"] if s["op"] == op and (label is None or s.get("label") == label)]
    assert found, (cid, op, label)
    return found


def test_corpus_is_what_its_builder_writes():
    assert json.dumps(V.build(), indent=1, ensure_ascii=False) + "\n" == (HERE / "cad_modes_cases.json").read_text(
        encoding="utf-8")


def test_corpus_shape():
    assert CORPUS["format"] == "openphysics-cad-modes-cases"
    assert [c["id"] for c in CORPUS["cases"]] == [f"MO{i}" for i in range(1, 13)]
    assert all(c in CORPUS["registered_against"] for c in ("51534d69b8", "0bd25c05bd", "96c97c3c27"))
    for c in CORPUS["cases"]:
        if c["id"] in V.WIRED:
            assert c["status"] == "wired" and c["runner"] == V.RUNNER.format(c["id"]), c["id"]
        else:
            assert c["status"] == "registered" and "runner" not in c, c["id"]
        assert set(c["criteria"]) <= {int(k) for k in CORPUS["criteria"]}, c["id"]
        start = c["start"]
        if start.startswith("step:"):
            assert (HERE / "data" / "cad_step" / start[5:]).is_file()
        else:
            assert start in CORPUS["fixtures"], c["id"]
        assert {s["op"] for s in c["steps"]} <= set(CORPUS["steps"]), c["id"]
        for s in c["steps"]:
            if s["op"] == "start":
                assert s["fixture"] in CORPUS["fixtures"]
    wired = [c["id"] for c in CORPUS["cases"] if c["status"] == "wired"]
    registered = [c["id"] for c in CORPUS["cases"] if c["status"] == "registered"]
    print(f"\nCAD natural frequency corpus: {len(wired)} wired, {len(registered)} registered")


def test_fixtures_have_the_stated_measures():
    """The sketch dimensions and depths of each fixture are the ones the cases' texts give (mm)."""
    def dims(doc):
        out = []
        for c in doc["commands"]:
            if c["op"] == "sketch":
                k = {x["id"].removeprefix("r-"): x.get("value") for x in c["constraints"]}
                out.append([k["width"], k["height"]])
            if c["op"] == "extrude":
                out[-1].append(c["depth"])
        return out
    f = CORPUS["fixtures"]
    assert dims(f["bar"]) == [[10, 10, 100]]
    assert dims(f["bar_pair"]) == [[10, 10, 60], [10, 10, 40]]
    assert dims(f["cantilever"]) == [[200, 10, 5]]
    assert dims(f["cantilever_square"]) == [[200, 10, 10]]
    assert dims(f["cantilever_half"]) == [[200, 5, 5]]
    assert dims(f["cube_1mm"]) == [[1, 1, 1]]
    assert dims(f["block30"]) == [[30, 30, 30]]


def test_mo1_references_are_the_closed_forms():
    c = wave_speed = math.sqrt(S0["young_modulus"] / S0["density"])
    converge = step("MO1", "converge_modes")
    ff = [(2 * n - 1) * c / (4 * 0.1) for n in (1, 2, 3)]
    hh = [n * c / (2 * 0.1) for n in (1, 2, 3)]
    assert wave_speed == pytest.approx(5047.5, rel=1e-4)
    for s, ref in zip(converge, (ff, ff, hh, hh)):
        assert s["reference_hz"] == pytest.approx(ref, rel=1e-14)
        assert s["expect_mass_kg"]["value"] == pytest.approx(S0["density"] * 1e-5, rel=1e-14)
    assert [s["order_min"] for s in converge] == [1.7, 3.4, 1.7, 3.4]
    assert [s["h_mm"] for s in converge] == [[10, 5, 2.5], [20, 10, 5]] * 2
    assert [s.get("finest_error_rel_max") for s in converge] == [None, 1e-4, None, 1e-4]
    for s in converge:      # section 8: each mode on its own, at sizes where rounding does not reach it
        assert s["error_falls_at_every_size"] is True
        assert s["order_on"]["mesh"] == "even_divisions" and s["order_on"]["divisions"] == 2
        assert s["order_on"]["of_h_mm"] == s["h_mm"][0]
        assert s["order_on"]["solver"] == "simcase.solve_structural_modes3d"
        assert s["order_on_modes"] == [1, 2, 3]
        assert s["rounding_floor"] == {"factor": 100, "of": "relative_rounding", "must_hold_on_modes": [3]}


def test_mo1_axial_modes_are_the_lowest():
    """Every non-axial mode of the bar held by symmetry on its sides lies above the third axial mode of either
    support, and above the third of MO4's series bar (the premise of comparing by rank)."""
    floor = O.non_axial_floor_hz(0.01, S0["young_modulus"], S0["poisson_ratio"], S0["density"])
    assert max(step("MO1", "converge_modes")[2]["reference_hz"]) < floor / 2
    al_floor = O.non_axial_floor_hz(0.01, AL["young_modulus"], AL["poisson_ratio"], AL["density"])
    series = [m["frequency_hz"]["value"] for m in step("MO4", "run")[0]["expect"]["modes_by_rank"]]
    assert max(series) < min(floor, al_floor) / 2


def test_series_bar_root_meets_its_equation_and_mo1():
    """MO4's frequencies solve Z1 cos a cos b = Z2 sin a sin b, and equal materials give MO1's held-free bar."""
    series = [m["frequency_hz"]["value"] for m in step("MO4", "run")[0]["expect"]["modes_by_rank"]]
    c1 = math.sqrt(S0["young_modulus"] / S0["density"])
    c2 = math.sqrt(AL["young_modulus"] / AL["density"])
    z1, z2 = math.sqrt(S0["young_modulus"] * S0["density"]), math.sqrt(AL["young_modulus"] * AL["density"])
    for f in series:
        w = 2 * math.pi * f
        a, b = w * 0.06 / c1, w * 0.04 / c2
        assert abs(z1 * math.cos(a) * math.cos(b) - z2 * math.sin(a) * math.sin(b)) < 1e-9 * z1
    assert series == pytest.approx([16369.277179675451, 35519.541500551706, 63197.39151030235], rel=1e-12)
    same = O.series_bar_hz((0.06, S0["young_modulus"], S0["density"]), (0.04, S0["young_modulus"], S0["density"]), 3)
    assert same == pytest.approx(O.bar_axial_hz(0.1, S0["young_modulus"], S0["density"], 3, "held-free"), rel=1e-13)
    assert step("MO4", "run")[0]["expect"]["bodies"]["body3"]["mass_kg"]["value"] == pytest.approx(7850 * 6e-6)
    assert step("MO4", "run")[0]["expect"]["bodies"]["body7"]["mass_kg"]["value"] == pytest.approx(2700 * 4e-6)


def test_mo6_effective_masses_are_integrals_of_the_modes():
    """(int rho A phi)^2 / int rho A phi^2 over rho A L for phi = sin((2n - 1) pi z / 2L), by quadrature."""
    shares = [e["value"] for e in step("MO6", "run")[0]["expect"]["effective_mass_share"]]
    for n, share in zip((1, 2, 3), shares):
        k = (2 * n - 1) * math.pi / 2
        num = integrate.quad(lambda z, k=k: math.sin(k * z), 0, 1, epsabs=1e-15)[0] ** 2
        den = integrate.quad(lambda z, k=k: math.sin(k * z) ** 2, 0, 1, epsabs=1e-15)[0]
        assert share == pytest.approx(num / den, rel=1e-12)
    assert sum(O.bar_effective_mass_fraction(n) for n in range(1, 100001)) == pytest.approx(1.0, abs=1e-5)


def test_timoshenko_beam_is_converged_and_meets_its_limit():
    """The 1D element solve agrees with itself at 200, 400 and 1600 elements within 3e-7 (its rounding floor, far
    below MO2's 1 %); the beam is below Euler-Bernoulli and approaches it as the beam gets slender (L / t from 40 to
    1000)."""
    a, i_z, _ = O.rectangle(0.01, 0.005)
    args = (STEEL["young_modulus"], STEEL["poisson_ratio"], STEEL["density"], a, i_z, 2)
    f800 = O.timoshenko_cantilever_fe_hz(0.2, *args)
    for n in (200, 400, 1600):
        assert O.timoshenko_cantilever_fe_hz(0.2, *args, elements=n) == pytest.approx(f800, rel=3e-7)
    eb = O.euler_bernoulli_cantilever_hz(0.2, STEEL["young_modulus"], STEEL["density"], a, i_z, 2)
    assert all(t < e for t, e in zip(O.timoshenko_cantilever_hz(0.2, *args), eb))
    long = O.timoshenko_cantilever_hz(5.0, *args)
    eb_long = O.euler_bernoulli_cantilever_hz(5.0, STEEL["young_modulus"], STEEL["density"], a, i_z, 2)
    assert long == pytest.approx(eb_long, rel=2e-5)
    assert O.cowper_kappa(0.3) == pytest.approx(10 * 1.3 / 15.3)


def _det4(m):
    """The determinant of a 4 x 4 list of floats, expanded along the first row (scalar arithmetic, no BLAS)."""
    def det3(a):
        return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
                + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))
    return sum((-1) ** j * m[0][j] * det3([row[:j] + row[j + 1:] for row in m[1:]]) for j in range(4))


def _timoshenko_boundary_root(length, young, poisson, density, area, inertia, lo, hi):
    """A root of the clamped-free Timoshenko beam's 4 x 4 boundary determinant, derived here on its own: with
    w = W e^(l x), psi = P e^(l x), kappa G A (w'' - psi') + rho A omega^2 w = 0 and E I psi'' + kappa G A (w' - psi)
    + rho I omega^2 psi = 0 give kGA EI m^2 + m (kGA rho I omega^2 + rho A omega^2 EI) + rho A omega^2 (rho I omega^2
    - kGA) = 0 for m = l^2, one root a^2 > 0 and one -b^2 < 0 below the second spectrum. Then w = C1 cosh ax + C2 sinh ax
    + C3 cos bx + C4 sin bx and psi = k1 (C1 sinh ax + C2 cosh ax) + k2 (C3 sin bx - C4 cos bx), and the rows are
    w(0) = 0, psi(0) = 0, psi'(L) = 0 and w'(L) - psi(L) = 0 (moment and shear free), each with a hyperbolic term
    divided by cosh(a L)."""
    kappa = O.cowper_kappa(poisson)
    kga, ei = kappa * young / (2 * (1 + poisson)) * area, young * inertia

    def boundary(hz):
        w2 = (2 * math.pi * hz) ** 2
        qa, qb = kga * ei, kga * density * inertia * w2 + density * area * w2 * ei
        qc = density * area * w2 * (density * inertia * w2 - kga)
        disc = math.sqrt(qb * qb - 4 * qa * qc)
        a, b = math.sqrt((disc - qb) / (2 * qa)), math.sqrt((disc + qb) / (2 * qa))
        k1, k2 = (kga * a * a + density * area * w2) / (kga * a), (density * area * w2 - kga * b * b) / (kga * b)
        th, ch, c, s = math.tanh(a * length), math.cosh(a * length), math.cos(b * length), math.sin(b * length)
        return _det4([[1.0, 0.0, 1.0, 0.0], [0.0, k1, 0.0, -k2],
                      [k1 * a, k1 * a * th, k2 * b * c / ch, k2 * b * s / ch],
                      [(a - k1) * th, a - k1, -(b + k2) * s / ch, (b + k2) * c / ch]])
    return optimize.brentq(boundary, lo, hi, xtol=1e-14 * hi, rtol=4 * np.finfo(float).eps, maxiter=200)


def test_timoshenko_closed_form_meets_an_own_determinant_and_the_element_solve():
    """The closed frequency equation (cad_modes_oracle.timoshenko_cantilever_hz, the corpus's reference) against the boundary
    determinant derived above, within 1e-12 on the corpus's three beams (7.7e-14 measured; both agree with a
    50-digit solve of the same determinant within 2e-16), and against the quadratic element solve at 200, 400 and
    800 elements within 3e-7 (8.8e-8 measured on OpenBLAS's SkylakeX, Haswell and Sandybridge kernels; the element
    solve's shift-invert rounding grows with the element count, to 3.1e-7 at 1600)."""
    e, nu, rho = STEEL["young_modulus"], STEEL["poisson_ratio"], STEEL["density"]
    for width, depth in ((0.01, 0.005), (0.005, 0.01), (0.01, 0.01)):
        a, i = width * depth, width * depth ** 3 / 12
        closed = O.timoshenko_cantilever_hz(0.2, e, nu, rho, a, i, 2)
        euler = O.euler_bernoulli_cantilever_hz(0.2, e, rho, a, i, 2)
        own = [_timoshenko_boundary_root(0.2, e, nu, rho, a, i, 0.85 * f, f) for f in euler]
        assert own == pytest.approx(closed, rel=1e-12)
        for n in (200, 400, 800):
            assert O.timoshenko_cantilever_fe_hz(0.2, e, nu, rho, a, i, 2, elements=n) == pytest.approx(closed,
                                                                                         rel=3e-7)


def test_mo2_mo3_references_are_timoshenko():
    a, i_z, i_y = O.rectangle(0.01, 0.005)
    e, nu, rho = STEEL["young_modulus"], STEEL["poisson_ratio"], STEEL["density"]
    tz = O.timoshenko_cantilever_hz(0.2, e, nu, rho, a, i_z, 2)
    ty = O.timoshenko_cantilever_hz(0.2, e, nu, rho, a, i_y, 2)
    modes = step("MO2", "run")[0]["expect"]["modes"]
    assert [m["axis"] for m in modes] == ["z", "y", "z", "y"]
    assert [m["frequency_hz"]["value"] for m in modes] == pytest.approx([tz[0], ty[0], tz[1], ty[1]], rel=1e-12)
    assert all(m["frequency_hz"]["tol"] == {"rel": 0.01} for m in modes)
    a3, i3, _ = O.rectangle(0.01, 0.01)
    reported = step("MO3", "run", "mo3")[0]["expect"]["reported"]["timoshenko_hz"]
    assert reported == pytest.approx(O.timoshenko_cantilever_hz(0.2, e, nu, rho, a3, i3, 2), rel=1e-12)


def _digest(arrays):
    d = hashlib.sha256()
    for name, array in sorted(arrays.items()):
        for part in (name, array.dtype.str, repr(array.shape)):
            d.update(part.encode("utf-8") + b"\0")
        d.update(array.tobytes(order="C"))
    return d.hexdigest()


def test_stored_record_is_its_generators_and_leaves_room_in_mo2():
    """The record's values digest is its arrays', its generator's digest is the corpus's (tools/tests checks the
    generator's file against it in the checkout), its beam is the oracle's, and the three-dimensional gap to the beam
    leaves at least half of MO2's 1 % to the route."""
    arrays = {v["name"]: np.asarray(v["data"], dtype=v["dtype"]).reshape(v["shape"]) for v in RECORD["values"]}
    assert _digest(arrays) == RECORD["values_sha256"] == CORPUS["tools"]["values_sha256"]
    assert RECORD["generator"]["sha256"] == CORPUS["tools"]["generator_sha256"]
    assert RECORD["references"][0]["tool"] == "scikit-fem" and RECORD["references"][0]["version"] == "12.0.2"
    a, i_z, i_y = O.rectangle(0.01, 0.005)
    e, nu, rho = STEEL["young_modulus"], STEEL["poisson_ratio"], STEEL["density"]
    tz = O.timoshenko_cantilever_hz(0.2, e, nu, rho, a, i_z, 2)
    ty = O.timoshenko_cantilever_hz(0.2, e, nu, rho, a, i_y, 2)
    assert arrays["timoshenko_hz"] == pytest.approx([tz[0], ty[0], tz[1], ty[1]], rel=1e-9)
    assert np.all(arrays["gap_to_timoshenko"] > 0) and np.all(arrays["gap_to_timoshenko"] < 0.005)
    coarse = arrays["frequency_hz"][0][arrays["bending_modes"]] / arrays["timoshenko_hz"] - 1
    assert np.all(coarse < 0.01)
    assert list(arrays["axis"][:4]) == [2, 1, 2, 1]
    assert np.max(np.abs(arrays["near_mo5_error_rel"])) < 1e-3 / 2
    assert all(m["sha256"] and m["nodes"] > 0 for m in RECORD["inputs"]["meshes"])


def test_gates_are_section_8s():
    assert step("MO3", "run", "mo3")[0]["expect"]["pairs"] == [
        {"modes": [1, 2], "split_rel_max": 1e-3}, {"modes": [3, 4], "split_rel_max": 1e-3}]
    assert step("MO3", "repeat")[0]["expect"] == {"frequencies": "bit_for_bit"}
    assert all(m["frequency_hz"]["tol"] == {"rel": 1e-3} for m in step("MO4", "run")[0]["expect"]["modes_by_rank"])
    assert step("MO5", "run", "half")[0]["expect"]["each_in"] == {"label": "whole", "rel_max": 1e-3}
    assert all(e["tol"] == {"rel": 1e-3} for e in step("MO6", "run")[0]["expect"]["effective_mass_share"])
    unloaded = step("MO7", "run", "unloaded")[0]["expect"]
    assert unloaded["frequencies_equal"] == {"label": "loaded", "bit_for_bit": True}
    assert step("MO8", "same_mesh_reference")[0]["expect"]["frequency_rel_max"] == 1e-6
    assert step("MO8", "same_mesh_reference")[0]["expect"]["if_mesh_not_whole"] == "not_compared"
    mo6 = step("MO6", "run")[0]["expect"]
    assert mo6["effective_mass_other_axes_max_kg"] == pytest.approx(1e-6 * S0["density"] * 1e-5, rel=1e-14)
    assert step("MO10", "sweep")[0]["expect"]["points_equal_single_runs"]["bit_for_bit"] is True


def test_mo9_refusals_name_the_contracts_codes():
    codes = {"CAD_SCHEMA", "CAD_RANGE", "CAD_MATERIAL_PROPERTY", "CAD_MATERIAL_RANGE", "CAD_STRUCTURE_ANCHOR",
             "CAD_STRUCTURE", "CAD_RESULT_LIMIT", "CAD_MESH_LIMIT"}
    refused = step("MO9", "refused")
    assert {r["code"] for r in refused} == codes
    for r in refused:
        assert ("path" in r) != ("params" in r), r["why"]
        if "path" in r:
            assert r["path"].startswith("/studies/0/")
    reasons = [r["params"].get("reason") for r in refused if r["code"] == "CAD_STRUCTURE"]
    assert reasons == ["modes_count", "modes_memory"]
    # section 6: the estimate before meshing refuses first at 200 MB; the blunt block reaches the count after meshing
    (early,) = [r for r in refused if r["code"] == "CAD_MESH_LIMIT"]
    assert early["params"]["reason"] == "memory" and early["params"]["limit"] == 200
    (late,) = [r for r in refused if r.get("params", {}).get("reason") == "modes_memory"]
    assert late["start"] == "block30" and late["params"]["limit_mb"] == 1650
    props = [r["params"]["property"] for r in refused if r["code"] == "CAD_MATERIAL_PROPERTY"]
    assert props == ["density", "poisson_ratio"]


def test_mo7_holds_with_a_displacement_support_and_counts_the_mass():
    unloaded = step("MO7", "run", "unloaded")[0]["expect"]
    assert unloaded["mass_kg"]["value"] == pytest.approx(STEEL["density"] * 1e-5, rel=1e-14)
    zero = [s for s in CASES["MO7"]["steps"] if s["op"] == "set_condition" and s["kind"] == "displacement"]
    assert [(s["dx"], s["dy"], s["dz"]) for s in zero] == [(0.0, 0.0, 0.0), (0.1, 0.0, 0.0)]
    assert step("MO7", "run", "displaced")[0]["expect"]["frequencies_equal"] == {
        "label": "zero_displacement", "bit_for_bit": True}


def test_mo11_is_the_two_bars_together():
    """Two separated bars, each held at one end: the union of their held-free closed forms, all below the
    non-axial floor of either bar."""
    ref = [m["frequency_hz"]["value"] for m in step("MO11", "run")[0]["expect"]["modes_by_rank"]]
    steel = [(2 * n - 1) * math.sqrt(S0["young_modulus"] / S0["density"]) / (4 * 0.06) for n in range(1, 5)]
    alu = [(2 * n - 1) * math.sqrt(AL["young_modulus"] / AL["density"]) / (4 * 0.04) for n in range(1, 5)]
    assert ref == pytest.approx(sorted(steel + alu)[:4], rel=1e-14)
    floor = min(O.non_axial_floor_hz(0.01, m["young_modulus"], m["poisson_ratio"], m["density"]) for m in (S0, AL))
    assert max(ref) < floor
    assert {"op": "set_interface", "bodies": ["body3", "body7"], "state": "separated"} in CASES["MO11"]["steps"]


def test_mo12_compares_with_mo2s_beam():
    above = step("MO12", "run")[0]["expect"]["first_frequency_above_hz"]
    assert above == step("MO2", "run")[0]["expect"]["modes"][0]["frequency_hz"]["value"]
    assert step("MO12", "run")[0]["study"]["element_order"] == 1
    assert step("MO12", "run")[0]["expect"]["warning_code"] == "W-P1-LOCKING"      # contract section 4, 96c97c3c27
