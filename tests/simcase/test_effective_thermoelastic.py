# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""From one unit cell to the thermal stress of a part: expansion and conductivity of 3D stiffness cells.

Criteria HT1 to HT10, fixed on 2026-12-23 before the implementation (docs/packages/simcase/homogenization.md):
- HT1: a document without the thermal properties gives what it gave before (compared once with the release before; here:
  no new array or key, and the engine's own numbers).
- HT2: the new arrays are those of the engine's public functions, the stiffness is that of a run without them: SHA-256.
- HT3: a laminate's record holds the closed form's expansions, 1e-9.
- HT4: an expansion whose shear costs 0.99 % is taken, 1.01 % refused.
- HT5: a conductivity 0.99 % from isotropic is taken; at 1.01 % it alone is left out, with the reason.
- HT6: a stack drawn layer by layer and a block of the record, between rollers and heated by 100 K: displacement and
  reactions against each other and the closed form, 1e-9. All by the command line.
- HT7: a cell with a cube in it, held and heated: the reactions of the drawn octant and of the record, 1e-8, by hand nothing.
- HT8: a free laminate comes closer to the record's expansion with 2, 4 and 8 periods; 8 has at most 0.7 of 4's error.
- HT9: materials that do not all give a property, tables of temperature, a conductivity of zero: noted or refused.
HT10 (injected faults) was run once by hand.
"""
from __future__ import annotations

import copy
import hashlib
import json

import numpy as np
import pytest

from galerkin.anisotropic_material import orthotropic_elasticity_tensor
from galerkin.homogenization import homogenize_conductivity, homogenize_elasticity, homogenize_thermal_expansion
from galerkin.mesh3d import box_mesh

from simcase import Document, DocumentError, HomogenizedMaterialError, cli, homogenized_material, run
from simcase import effective_material as effective

VOIGT = ["xx", "yy", "zz", "yz", "xz", "xy"]
#: E, nu, alpha, k, fraction
LAYERS = {"stiff": (70e9, 0.2, 5e-6, 1.5, 0.3), "soft": (3.5e9, 0.4, 60e-6, 0.3, 0.7)}
PLY = orthotropic_elasticity_tensor(youngs_modulus=(140e9, 20e9, 9e9), poisson_ratio=(0.3, 0.25, 0.4),
                                    shear_modulus=(6e9, 4e9, 3e9))
RISE = 100.0


def materials(*without) -> dict:
    return {m: {k: v for k, v in (("youngs_modulus", f"{e!r} Pa"), ("poisson_ratio", nu),
                                  ("linear_expansion_coefficient", f"{a!r} 1/K"),
                                  ("thermal_conductivity", f"{k!r} W/(m K)")) if k not in without}
            for m, (e, nu, a, k, _f) in LAYERS.items()}


def box(size, features, entry, h, background=None, table=None) -> dict:
    return {"openphysics": "0.3", "name": "part", "geometry": {"version": 1, "components": {"body": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {f"{a}{end}": v for a, s in zip("xyz", size) for end, v in (("min", 0), ("max", s))},
                "background": {"material": background}, "features": features}}},
            "materials": materials() if table is None else table, "mesh": {"element_size": f"{h} mm"},
            "physics": {"p": entry}}


def stack(period, periods=1) -> list:
    return [{"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": f"{m}{i}", "thickness": round(period * v[4], 12), "material": m, "region": f"{m}{i}"}
        for i in range(periods) for m, v in LAYERS.items()]}]


def cell(**changes) -> dict:
    d = box((1, 1, 1), stack(1), {"type": "mechanics.homogenization3d", "cell": "whole"}, 0.5, table=materials())
    d.update(changes)
    return d


def heated(size, features, h, supports, **changes) -> dict:
    return box(size, features, {"type": "mechanics.thermoelastic3d", "stress_free_temperature": "293 K",
                                "prescribed_temperature": {"z0": f"{293 + RISE} K"},
                                "supports": {s: "roller" for s in supports}}, h, **changes)


def named(side) -> str:
    """The name of ``side`` where a feature, not a stack of layers, is drawn."""
    return dict(zip(("left", "right", "bottom", "top", "z0", "z1"), ("x0", "x1", "y0", "y1", "z0", "z1")))[side]


def solve(doc):
    return run(Document.from_dict(copy.deepcopy(doc)), verbose=False)


def sha(array) -> str:
    return hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


class Result:
    """The parts of a stiffness result ``homogenized_material`` reads, for given tensors."""

    kind = "mechanics.homogenization3d"

    def __init__(self, tensor, alpha=None, k=None, **changes):
        self.tensor = np.asarray(tensor, dtype=float)
        self._summary = {"name": "cell", "component_order": VOIGT, "cell_size": {"unit": "m", "values": [1e-3] * 3},
                         "elasticity_tensor": [{"values": row} for row in self.tensor.tolist()]}
        if alpha is not None:
            self.expansion = type("E", (), {"linear_expansion_coefficient": np.asarray(alpha, dtype=float)})
            self._summary["linear_expansion_coefficient"] = {"unit": "1/K", "values": list(map(float, alpha))}
        if k is not None:
            self.conductivity = type("K", (), {"thermal_conductivity": np.asarray(k, dtype=float)})
            self._summary.update(thermal_conductivity=[{"values": row} for row in np.asarray(k).tolist()],
                                 thermal_conductivity_component_order=["x", "y", "z"])
        self._summary.update(changes)

    def summary(self):
        return self._summary


# --------------------------------------------------------------------------- HT1, HT2: the document

NEW = {"linear_expansion_coefficient", "free_expansion_displacement", "free_expansion_stress", "thermal_conductivity"}


def test_ht1_without_the_properties_nothing_is_added():
    r = solve(cell(materials=materials("linear_expansion_coefficient", "thermal_conductivity")))
    s = r.summary()
    assert not NEW & set(r.arrays()) and not NEW & set(s) and "thermal_conductivity_component_order" not in s
    assert not NEW & set(s["field_units"]) and "expansion" not in "\n".join(r.log)
    assert homogenized_material(r).expansion_deviation is None


def test_ht2_the_engines_numbers(tmp_path):
    r = solve(cell())
    m, names = r.mesh, r.region_materials
    by = {key: {region: LAYERS[names[region]][i] for region in m.region_names} for i, key in enumerate(
        ("youngs_modulus", "poisson_ratio", "linear_expansion_coefficient", "thermal_conductivity"))}
    k = homogenize_conductivity(m, thermal_conductivity=by.pop("thermal_conductivity"))
    e = homogenize_thermal_expansion(m, **by)
    del by["linear_expansion_coefficient"]
    c = homogenize_elasticity(m, **by)
    r.save(tmp_path / "out")
    with np.load(tmp_path / "out" / "fields.npz") as saved:
        for arrays in (r.arrays(), saved):
            for key, value in {"linear_expansion_coefficient": e.linear_expansion_coefficient,
                               "free_expansion_displacement": e.displacement, "free_expansion_stress": e.stress,
                               "thermal_conductivity": k.thermal_conductivity, "elasticity_tensor": c.elasticity_tensor,
                               "displacement": c.displacement, "stress": c.stress}.items():
                assert sha(arrays[key]) == sha(value), key
    plain = solve(cell(materials=materials("linear_expansion_coefficient", "thermal_conductivity"))).arrays()
    assert {key: sha(v) for key, v in plain.items()} == {key: sha(v) for key, v in r.arrays().items() if key not in NEW}
    s = r.summary()
    assert s["linear_expansion_coefficient"] == {"unit": "1/K", "values": e.linear_expansion_coefficient.tolist()}
    assert [row["values"] for row in s["thermal_conductivity"]] == k.thermal_conductivity.tolist()
    assert (s["component_order"], s["thermal_conductivity_component_order"]) == (VOIGT, ["x", "y", "z"])
    assert {key: (s["field_units"][key], s["field_locations"][key], s["field_components"][key]) for key in NEW} == {
        "linear_expansion_coefficient": ("1/K", "cell", VOIGT), "thermal_conductivity": ("W/(m K)", "cell", list("xyz")),
        "free_expansion_displacement": ("m", "nodes", list("xyz")), "free_expansion_stress": ("Pa", "tetrahedra", VOIGT)}
    assert "I-UNUSED-PROPERTY" not in [d["code"] for d in s["diagnostics"]]


# --------------------------------------------------------------------------- HT3, HT4, HT5: the record

def laminate_expansion() -> tuple:
    """(in plane, normal): the layers share the in-plane strain and carry no normal stress."""
    e, nu, a, _k, f = np.array(list(LAYERS.values())).T
    plane = f @ (e * a / (1 - nu)) / (f @ (e / (1 - nu)))
    return plane, f @ (a - 2 * nu / (1 - nu) * (plane - a))


@pytest.mark.parametrize("axis", [0, 1, 2], ids=["x", "y", "z"])
def test_ht3_the_expansions_of_a_laminate(axis):
    counts = [2, 2, 2]
    counts[axis] = 10
    mesh = box_mesh(1.0, 1.0, 1.0, *counts)
    mesh.regions = (mesh.nodes[mesh.tets].mean(axis=1)[:, axis] > LAYERS["stiff"][4]).astype(int)
    mesh.region_names = list(LAYERS)
    r = homogenize_thermal_expansion(mesh, **{key: {m: v[i] for m, v in LAYERS.items()} for i, key in enumerate(
        ("youngs_modulus", "poisson_ratio", "linear_expansion_coefficient"))})
    found = homogenized_material(Result(r.elasticity_tensor, r.linear_expansion_coefficient))
    plane, normal = laminate_expansion()
    got = [float(v.split()[0]) for v in found.material["orthotropic"]["linear_expansion_coefficient"]]
    assert got == pytest.approx([normal if i == axis else plane for i in range(3)], rel=1e-9)
    assert found.expansion_deviation <= 1e-9 and found.omitted is None


@pytest.mark.parametrize("shear", [3, 4, 5])
def test_ht4_an_expansion_that_shears(shear):
    plain = np.array([1e-5, 2e-5, -3e-6, 0, 0, 0])
    size = np.sqrt(plain @ PLY @ plain / PLY[shear, shear])
    for share, taken in ((0.0099, True), (0.0101, False)):
        alpha = plain.copy()
        alpha[shear] = -size * share / np.sqrt(1 - share ** 2)
        if taken:
            found = homogenized_material(Result(PLY, alpha))
            assert found.expansion_deviation == pytest.approx(share, rel=1e-9)
            assert found.material["orthotropic"]["linear_expansion_coefficient"] == ["1e-05 1/K", "2e-05 1/K", "-3e-06 1/K"]
            assert "0.99 % from an expansion" in found.material["source"]
        else:
            with pytest.raises(HomogenizedMaterialError, match=f"in {VOIGT[shear]}, .* wrong by 1.01 %"):
                homogenized_material(Result(PLY, alpha))
    assert homogenized_material(Result(PLY, np.zeros(6))).expansion_deviation == 0


def test_ht5_a_conductivity_is_taken_or_left_out_alone():
    alpha = [1e-5, 2e-5, 3e-5, 0, 0, 0]
    taken, left = (homogenized_material(Result(PLY, alpha, 2.0 * np.diag([1 + s, 1 - s, 1.0]))) for s in (0.0099, 0.0101))
    assert float(taken.material["thermal_conductivity"].split()[0]) == pytest.approx(2, rel=1e-15) and taken.omitted is None
    assert "0.99 % from an isotropic conductivity" in taken.material["source"]
    assert "thermal_conductivity" not in left.material and left.material["orthotropic"] == taken.material["orthotropic"]
    for text in (left.omitted, left.material["source"]):
        assert "1.9798, 2, 2.0202 W/(m K), up to 1.01 % from their mean" in text


@pytest.mark.parametrize("changes, message", [
    ({"linear_expansion_coefficient": {"values": [1e-5] * 6}}, "same linear_expansion_coefficient"),
    ({"thermal_conductivity": [{"values": [1.0, 0, 0]}] * 3}, "same thermal_conductivity"),
    ({"thermal_conductivity_component_order": ["z", "y", "x"]}, "component order")])
def test_a_summary_that_says_otherwise(changes, message):
    with pytest.raises(HomogenizedMaterialError, match=message):
        homogenized_material(Result(PLY, [1e-5, 2e-5, 3e-5, 0, 0, 0], 2 * np.eye(3), **changes))
    with pytest.raises(HomogenizedMaterialError, match="same thermal properties"):
        homogenized_material(Result(PLY, linear_expansion_coefficient={"values": [0.0] * 6}))


# --------------------------------------------------------------------------- HT6, HT7, HT8: the record in use

def simcase(*arguments) -> None:
    assert cli.main([str(a) for a in arguments]) == 0


def material_of(cell_doc, model, tmp_path) -> dict:
    """The document ``model`` with the cell's material as ``board``, by the command line alone."""
    (tmp_path / "cell.json").write_text(json.dumps(cell_doc), encoding="utf-8")
    (tmp_path / "model.json").write_text(json.dumps(model), encoding="utf-8")
    simcase("run", tmp_path / "cell.json", "-o", tmp_path / "cell")
    simcase("material", tmp_path / "cell", "--into", tmp_path / "model.json", "--name", "board", "-o", tmp_path / "part.json")
    return json.loads((tmp_path / "part.json").read_text(encoding="utf-8"))


SIDES = ("left", "right", "bottom", "top")
BLOCK = [{"name": "stack", "type": "layers", "z0": 0, "layers": [
    {"name": "board", "thickness": 3, "material": "board", "region": "board"}]}]


def test_ht6_a_stack_and_its_material_heated(tmp_path, capsys):
    part = material_of(cell(), heated((2, 2, 3), BLOCK, 1, (*SIDES, "z0"), table={}), tmp_path)
    said = capsys.readouterr()
    assert "note: thermal_conductivity is left out" in said.err and "thermal_conductivity is left out" in said.out
    assert "thermal_conductivity" not in part["materials"]["board"]
    drawn = solve(heated((2, 2, 3), stack(1, 3), 1, (*SIDES, "z0")))
    results = [drawn]
    for k in ("1 W/(m K)", "10 W/(m K)"):                       # any: the temperature is the same everywhere
        part["materials"]["board"]["thermal_conductivity"] = k
        results.append(solve(part))
    e, nu, a, _k, f = np.array(list(LAYERS.values())).T
    lifted = 3e-3 * RISE * (f @ (a * (1 + nu) / (1 - nu)))
    pushed = 2e-3 * 3e-3 * RISE * (f @ (e * a / (1 - nu)))
    for r in results:
        z = r.mesh.nodes[:, 2]
        moved = np.asarray(r.displacement)[np.isclose(z, z.max()), 2]
        assert moved == pytest.approx(np.full(len(moved), lifted), rel=1e-9)
        for side, axis, sign in (("left", 0, 1), ("right", 0, -1), ("bottom", 1, 1), ("top", 1, -1)):
            assert r.reaction_force_by_support()[side][axis] == pytest.approx(sign * pushed, rel=1e-9)
    assert np.array_equal(results[1].displacement, results[2].displacement)


def test_ht7_a_cube_in_a_cell_with_nothing_by_hand(tmp_path):
    """The mid planes of a mirrored cell stay plane when it is held and heated, so its octant between rollers is the cell."""
    cube = [{"name": "cube", "type": "box", "material": "stiff",
             **{f"{a}{end}": v for a in "xyz" for end, v in (("min", 0.25), ("max", 0.5))}}]
    held = (*SIDES, "z0", "z1")
    size = (0.5, 0.5, 0.5)
    octant = box(size, cube, {"type": "mechanics.homogenization3d", "cell": "mirrored_octant"}, 0.125, background="soft")
    block = [{"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "board", "thickness": 0.5, "material": "board", "region": "board"}]}]
    part = material_of(octant, heated(size, block, 0.25, held, table={}), tmp_path)
    assert "thermal_conductivity" in part["materials"]["board"]
    drawn, record = solve(heated(size, cube, 0.125, map(named, held), background="soft")), solve(part)
    a, b = drawn.reaction_force_by_support(), record.reaction_force_by_support()
    for side, axis in (("left", 0), ("right", 0), ("bottom", 1), ("top", 1), ("z0", 2), ("z1", 2)):
        assert abs(a[named(side)][axis]) > 1 and b[side][axis] == pytest.approx(a[named(side)][axis], rel=1e-8)


def test_ht8_a_free_laminate_comes_to_its_material():
    plane, _normal = laminate_expansion()
    error = []
    for periods in (2, 4, 8):
        r = solve(heated((2, 2, 1), stack(1 / periods, periods), 0.25, ("left", "bottom", "z0")))
        x, y = r.mesh.nodes[:, 0], r.mesh.nodes[:, 1]
        u = np.asarray(r.displacement)
        grown = [u[np.isclose(c, c.max()), i].mean() / 2e-3 / RISE for i, c in ((0, x), (1, y))]
        error.append(float(np.abs(np.array(grown) / plane - 1).max()))
    print("HT8", error)
    assert error[0] > error[1] > error[2] and error[2] <= 0.7 * error[1]


# --------------------------------------------------------------------------- HT9: what is not computed, and why

def test_ht9_a_property_not_every_material_gives():
    for key, name in (("linear_expansion_coefficient", "soft"), ("thermal_conductivity", "stiff")):
        table = materials()
        del table[name][key]
        other = next(m for m in LAYERS if m != name)
        r = solve(cell(materials=table))
        found = [d for d in r.doc.diagnostics if d.code == "I-UNUSED-PROPERTY"]
        assert [d.path for d in found] == [f"materials.{other}.{key}"] and f"but {name} gives none" in found[0].message
        assert found[0].message in "\n".join(r.log)
        assert key not in r.arrays() and (NEW - {key}) & set(r.arrays())
        assert (homogenized_material(r).expansion_deviation is None) == (key == "linear_expansion_coefficient")


@pytest.mark.parametrize("key, unit", [("thermal_conductivity", "W/(m K)"), ("linear_expansion_coefficient", "1/K")])
def test_ht9_a_table_of_temperature(key, unit):
    """Refused by the reader, as before: a cell has no temperature."""
    table = materials()
    table["soft"][key] = {"model": "temperature_table", "temperature": {"unit": "K", "values": [200, 400]},
                          "values": {"unit": unit, "values": [0.3, 0.4]}}
    with pytest.raises(DocumentError) as refused:
        Document.from_dict(cell(materials=table)).validate()
    assert f"materials.soft.{key}" in str(refused.value)


@pytest.mark.parametrize("value", ["0 W/(m K)", "-1 W/(m K)"])
def test_ht9_a_conductivity_that_is_not_positive(value):
    table = materials()
    table["soft"]["thermal_conductivity"] = value
    with pytest.raises(DocumentError) as refused:
        Document.from_dict(cell(materials=table)).validate()
    assert "materials.soft.thermal_conductivity" in str(refused.value)
