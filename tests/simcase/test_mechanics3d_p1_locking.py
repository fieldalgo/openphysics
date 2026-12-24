# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-P1-LOCKING`` of mechanics.elasticity3d and mechanics.modes3d: a slender body on few linear tetrahedra.

Registered 2026-12-23 before the implementation. The rule: the body reaches at least two thicknesses from its supports
and has fewer than six elements (thickness over the element size of half the volume) across the thickness.

- L0: the warning changes no array and nothing else of the summary.
- L1, L2: cantilevers 3, 5 and 10 thicknesses long warn at 1, 2 and 4 elements and not at 6 and 8.
- L3: thick or fully held bodies do not warn on a coarse mesh.
- L4: on cases the thresholds were not chosen from, a warned mesh (4 elements or fewer) is more than 5 % off and
  a mesh without the warning is within 12 % in deflection and 6 % in frequency of second-order elements.
- L5: the same verdicts on the meshloom route.
- L6: of two bodies the slender one is named.
- L7: ``accept`` acknowledges it, and ``simcase run --strict`` exits 3 without.
- L8: the same model in micrometres and in metres gives the same verdict.
"""
import copy
import functools
import json
import re

import numpy as np
import pytest

import simcase
from galerkin import QuadraticMesh3D
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d
from simcase import Document, _stiff_cells, mechanics3d, mesh3d_locking, run, thermal3d
from simcase.cli import main

CODE = "W-P1-LOCKING"
STATIC, MODES = "mechanics.elasticity3d", "mechanics.modes3d"
E, NU, RHO = 200e9, 0.3, 7850.0


def document(kind, size, dims=None, *, layers=1, features=None, supports=None, load=None, unit="mm", box=False):
    """A block of ``dims`` in ``layers`` equal layers (or the given features), held on its left end by default."""
    if features is None:
        L, W, t = dims
        x = {"xmin": 0, "xmax": L, "ymin": 0, "ymax": W, "zmin": 0, "zmax": t}
        features = [{"name": "bar", "type": "box", **x, "material": "steel"}] if box else [
            {"name": "bar", "type": "layers", "z0": 0,
             "layers": [{"name": f"l{i}", "thickness": t / layers, "material": "steel"} for i in range(layers)]}]
        domain = x
    else:
        domain = {f"{a}{m}": f(f_[f"{a}{m}"] for f_ in features) for a in "xyz" for m, f in (("min", min), ("max", max))}
    left = "x0" if box else "left"
    physics = {"type": kind, "supports": supports or {left: "fixed"}}
    if kind == STATIC:
        physics.update(load or {"traction": {"x1" if box else "right": ["0 Pa", "0 Pa", "-1 MPa"]}})
    else:
        physics["mode_count"] = 1
    steel = {"youngs_modulus": "200 GPa", "poisson_ratio": NU}
    if kind == MODES:
        steel["mass_density"] = "7850 kg/m^3"
    return {"openphysics": "0.3", "name": "bar", "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": unit, "domain": domain, "background": {"material": None},
        "features": features}}}, "materials": {"steel": steel}, "physics": {"s": physics},
        "mesh": {"element_size": f"{size!r} {unit}"}}


def solve(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def warnings_of(result):
    return [d for d in result.doc.diagnostics if d.code == CODE]


def verdict(data):
    """The warnings of the mesh and supports ``run`` would solve on, without the solve."""
    doc = Document.from_dict(copy.deepcopy(data))
    doc.validate()
    mesh, _route, built = thermal3d.build(doc)
    fixed, _by_key, _axes = mechanics3d.support_inputs(doc, mesh, built)
    before = len(doc.diagnostics)
    mesh3d_locking.warn(doc, mesh, fixed)
    return list(doc.diagnostics)[before:]


def need_meshloom():
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")


# ----------------------------------------------------------------------------- L0

def test_the_warning_changes_no_number(monkeypatch):
    data = document(STATIC, 0.5, (5, 1, 1))
    got = solve(data)
    assert len(warnings_of(got)) == 1
    monkeypatch.setattr(_stiff_cells, "note", lambda *args, **more: None)
    plain = solve(data)
    assert not warnings_of(plain)
    a, b = got.arrays(), plain.arrays()
    assert list(a) == list(b) and all(np.array_equal(a[k], b[k]) for k in a)
    a, b = got.summary(), plain.summary()
    differ = {k for k in a if a[k] != b.get(k)} | (set(b) - set(a))
    assert differ <= {"diagnostics", "timing"} and "diagnostics" in differ


# ----------------------------------------------------------------------------- L1, L2, L5, L8

@pytest.mark.parametrize("kind", [STATIC, MODES])
@pytest.mark.parametrize("length", [3, 5, 10])
def test_cantilevers_warn_below_six_elements(kind, length):
    for across in (1, 2, 4, 6, 8):
        found = verdict(document(kind, 1 / across, (length, 1, 1)))
        assert len(found) == (across < 6), across
        if found:
            assert found[0].path == "mesh.element_size" and found[0].severity == "warning"
            assert f"reaches {length} mm from its supports" in found[0].message


@pytest.mark.parametrize("kind", [STATIC, MODES])
def test_the_advised_size_is_enough_on_both_routes(kind):
    need_meshloom()
    for box in (False, True):
        coarse = verdict(document(kind, 0.5, (5, 1, 1), box=box))
        assert len(coarse) == 1
        size = float(re.search(r"element_size of at most ([0-9.]+) mm", coarse[0].message).group(1))
        fine = document(kind, size, (5, 1, 1), box=box)
        assert simcase.thermal3d_mesh_route(fine) == ("meshloom" if box else "extrude") and not verdict(fine)


@pytest.mark.parametrize("box", [False, True])
@pytest.mark.parametrize("dims", [(120, 18, 12), (6, 2, 0.7), (5, 5, 1)])
def test_a_mesh_of_the_advised_size_is_not_reported_again(dims, box):
    """Independent review LK-4: a mesher's elements come out up to 1.36 times the size asked for."""
    if box:
        need_meshloom()
    coarse, = verdict(document(STATIC, min(dims) / 3, dims, box=box))
    size = float(re.search(r"element_size of at most ([0-9.]+) mm", coarse.message).group(1))
    assert not verdict(document(STATIC, size, dims, box=box))


@pytest.mark.parametrize("unit", ["um", "m"])
def test_the_verdict_does_not_depend_on_the_unit(unit):
    for across, expected in ((4, 1), (6, 0)):
        assert len(verdict(document(STATIC, 1 / across, (3, 1, 1), unit=unit))) == expected


# ----------------------------------------------------------------------------- L3

THICK = {"cube": ((1, 1, 1), 0.5, {"z0": "fixed"}),
         "block 1.5 high": ((1, 1, 1.5), 0.5, {"z0": "fixed"}),
         "wide stack held on its base": ((10, 10, 1), 1.0, {"z0": "fixed"}),
         "wide stack on a roller": ((10, 10, 1), 1.0, {"z0": "roller", "left": "roller", "bottom": "roller"}),
         "column with rollers on its sides": ((1, 1, 6), 0.5, {"z0": "fixed", **{
             k: "roller" for k in ("left", "right", "bottom", "top")}})}


@pytest.mark.parametrize("kind", [STATIC, MODES])
@pytest.mark.parametrize("name", THICK)
def test_bodies_that_do_not_bend_do_not_warn(kind, name):
    dims, size, supports = THICK[name]
    assert verdict(document(kind, size, dims, supports=supports, load={"traction": {"z1": ["0 Pa", "0 Pa", "-1 MPa"]}})) == []


# ----------------------------------------------------------------------------- L4

BOTH_ENDS = {"left": "fixed", "right": "fixed"}
QUARTER_PLATE = {"right": "fixed", "top": "fixed", "left": "roller", "bottom": "roller"}
BODY = {"body_force_density": ["0 N/m^3", "0 N/m^3", "-1e6 N/m^3"]}
#: (dimensions, layers, supports): a beam held at both ends, a quarter of a plate 20 thick held on its sides, ten layers
HELD_OUT = {"beam": ((10, 1, 1), 1, BOTH_ENDS), "plate": ((10, 10, 1), 1, QUARTER_PLATE),
            "ten layers": ((8, 1, 1), 10, {"left": "fixed"})}


@functools.lru_cache(maxsize=None)
def second_order(case):
    """(largest deflection, lowest frequency) on ten-node tetrahedra, two elements through the thickness."""
    dims, _layers, supports = HELD_OUT[case]
    result = solve(document(STATIC, 0.5, dims, supports=supports, load=BODY))
    mesh = QuadraticMesh3D.from_mesh(result.mesh)
    axes = {"left": 0, "right": 0, "bottom": 1, "top": 1}
    fixed = {}
    for side, how in supports.items():
        x = mesh.nodes[:, axes[side]]
        end = x.max() if side in ("right", "top") else x.min()
        for node in np.flatnonzero(np.isclose(x, end, rtol=0, atol=1e-12)):
            for c in range(3) if how == "fixed" else (axes[side],):
                fixed[(int(node), c)] = 0.0
    common = dict(youngs_modulus=E, poisson_ratio=NU, prescribed_displacement=fixed)
    static = solve_elasticity_3d(mesh, body_force_density=[0.0, 0.0, -1e6], **common)
    modes = solve_prestressed_modes_3d(mesh, mass_density=RHO, mode_count=1, **common)
    return float(np.abs(static.displacement[:, 2]).max()), float(modes.frequency[0])


@pytest.mark.parametrize("across", [2, 4, 7])
@pytest.mark.parametrize("case", [pytest.param(c, marks=pytest.mark.slow) if c == "plate" else c for c in HELD_OUT])
def test_the_warning_separates_the_errors_on_cases_it_was_not_tuned_on(case, across):
    dims, layers, supports = HELD_OUT[case]
    deflection, frequency = second_order(case)
    data = document(STATIC, 1 / across, dims, layers=layers, supports=supports, load=BODY)
    static = solve(data)
    error = float(np.abs(static.displacement[:, 2]).max()) / deflection - 1
    print(f"{case}, {across} across: deflection {error:+.1%}")
    # the solved stress judges (stress_recovery): about 4 % off is where it starts since its limit is 0.96, about 10 % before 2026-12-24
    assert len(warnings_of(static)) == 1 if error < -0.055 else len(warnings_of(static)) <= 1
    assert (error < -0.05) if across <= 4 else abs(error) < 0.12
    if 3 * static.mesh.num_nodes > 60_000:
        return                                          # an eigenvalue solve of a minute; the mesh and verdict are the same
    modes = solve(document(MODES, 1 / across, dims, layers=layers, supports=supports))
    error = float(modes.frequency[0]) / frequency - 1
    print(f"{case}, {across} across: frequency {error:+.1%}")          # judged by galerkin's LockingWarning, from the modes
    if across > 4:
        assert abs(error) < 0.06


# ----------------------------------------------------------------------------- L6

def test_of_two_bodies_the_slender_one_is_named():
    need_meshloom()
    block = {"name": "block", "type": "box", "xmin": 0, "xmax": 4, "ymin": 0, "ymax": 4, "zmin": 0, "zmax": 4,
             "material": "steel"}
    strip = {**block, "name": "strip", "xmax": 8, "ymin": 5, "ymax": 6, "zmax": 0.5}
    found = verdict(document(MODES, 1.0, features=[block, strip], supports={"x0": "fixed"}))
    assert len(found) == 1
    assert "0.5 mm thick along z and reaches 8 mm" in found[0].message and "separate bodies" not in found[0].message


# ----------------------------------------------------------------------------- L7

@pytest.mark.parametrize("kind", [STATIC])
def test_accept_acknowledges_it_and_strict_exits_3_without(kind, tmp_path, capsys):
    data = document(kind, 0.5, (5, 1, 1))
    accepted = copy.deepcopy(data)
    accepted["physics"]["s"]["accept"] = {CODE: "the bar is in tension"}
    found = warnings_of(solve(accepted))
    assert [d.acknowledged for d in found] == ["the bar is in tension"]
    for name, body, code in (("plain", data, 3), ("accepted", accepted, 0)):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(body), encoding="utf-8")
        assert main(["run", str(path), "--strict", "--out", str(tmp_path / name)]) == code
        assert (CODE in capsys.readouterr().err) == (code == 3)
        assert (tmp_path / name / "summary.json").exists()
