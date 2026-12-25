# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A unit cell's conductivity as three values along the material axes.

Criteria HK1 to HK10, fixed on 2026-12-23 before the implementation (docs/packages/simcase/homogenization.md):
- HK1, HK2: a cell that conducts alike in every direction, or gives no conductivity, is exported as before (compared
  byte by byte once with the release before; here: one number, or none);
- HK3: the three values of a two-layer cell along x, y, z are the parallel and the series rule, 1e-9;
- HK4: a coupling 0.99 % from three values is taken, 1.01 % left out (stiffness) or refused (conductivity);
- HK5: a stack drawn layer by layer and a block of the cell's material carry the same heat along and across the layers,
  and the closed form's, 1e-9, with nothing by hand;
- HK6: a block of the material under a heat flux rises by the closed form's amount, 1e-9; HK6b: a stack of 2, 4, 8
  periods comes to it, the difference at 8 at most 0.7 of that at 4;
- HK7: values turned by material_axes give galerkin's result for the turned tensor bit for bit;
- HK8: a document of a type that reads one value gets none, with the reason, and keeps its own materials;
- HK9: the command line and Studio give the same (test_studio_homogenized_material.py, test_studio_homogenization3d.py;
  the MCP tool runs the command line).
"""
import copy
import json
from pathlib import Path

import numpy as np
import pytest
import test_effective_material as em
import test_effective_thermoelastic as et
import test_joule3d_extreme_inputs as joule
import test_moisture3d_anisotropic_documents as moisture

from galerkin.homogenization import homogenize_conductivity
from galerkin.mesh3d import box_mesh

from simcase import Document, DocumentError, HomogenizedMaterialError, cli, homogenized_material
from simcase import effective_material as effective
from simcase.slots import MATERIAL_LISTS, ORTHOTROPIC_PLY_TYPES, ORTHOTROPIC_SOLID_TYPES

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
ONE_THREE = MATERIAL_LISTS["thermal_conductivity"]["list_types"]
K, F = (np.array([v[i] for v in et.LAYERS.values()]) for i in (3, 4))
ALONG, ACROSS = float(F @ K), float(1 / (F @ (1 / K)))
ALPHA = [1e-5, 2e-5, 3e-5, 0, 0, 0]


def values(entry) -> list:
    given = entry["thermal_conductivity"]
    return [float(v.removesuffix(" W/(m K)")) for v in given] if isinstance(given, list) else float(given.split()[0])


@pytest.mark.parametrize("axis", [0, 1, 2], ids=["x", "y", "z"])
def test_hk3_the_values_of_a_laminate(axis):
    counts = [2, 2, 2]
    counts[axis] = 10
    mesh = box_mesh(1.0, 1.0, 1.0, *counts)
    mesh.regions = (mesh.nodes[mesh.tets].mean(axis=1)[:, axis] > F[0]).astype(int)
    mesh.region_names = list(et.LAYERS)
    k = homogenize_conductivity(mesh, thermal_conductivity=dict(zip(et.LAYERS, K))).thermal_conductivity
    expected = [ACROSS if i == axis else ALONG for i in range(3)]
    for result in (em.Result(k, em.CONDUCTIVITY), et.Result(et.PLY, ALPHA, k)):
        found = homogenized_material(result)
        assert values(found.material) == pytest.approx(expected, rel=1e-9) and found.omitted is None
        assert "from a conductivity along its x, y, z" in found.material["source"]


@pytest.mark.parametrize("row, column", [(0, 1), (0, 2), (1, 2)], ids=["xy", "xz", "yz"])
def test_hk4_a_coupling_of_two_axes(row, column):
    for share, taken in ((0.0099, True), (0.0101, False)):
        k = np.diag([4.0, 2.0, 1.0])
        k[row, column] = k[column, row] = -share * np.sqrt(k[row, row] * k[column, column])
        stiff, heat = et.Result(et.PLY, ALPHA, k), em.Result(k, em.CONDUCTIVITY)
        name = f"k({'xyz'[row]}, {'xyz'[column]}) = {k[row, column]:.6g} W/(m K)"
        if taken:
            assert values(homogenized_material(stiff).material) == values(homogenized_material(heat).material) == [4, 2, 1]
            assert homogenized_material(heat).deviation == pytest.approx(share, rel=1e-9)
            continue
        found = homogenized_material(stiff)
        assert "thermal_conductivity" not in found.material and "linear_expansion_coefficient" in found.material["orthotropic"]
        assert name in found.omitted and "wrong by up to 1.01 %" in found.omitted and found.omitted in found.material["source"]
        with pytest.raises(HomogenizedMaterialError) as refused:
            homogenized_material(heat)
        assert name in str(refused.value) and "wrong by up to 1.01 %" in str(refused.value)


def test_turned_axes_state_the_conductivity_along_them():
    from galerkin.anisotropic_material import principal_tensor, rotate_elasticity_tensor
    from scipy.spatial.transform import Rotation
    r = Rotation.from_euler("z", 30, degrees=True).as_matrix()
    c = rotate_elasticity_tensor(elasticity_tensor=et.PLY, orientation=r)
    for turn, share in ((r, "0 %"), (np.eye(3), None)):
        k = principal_tensor(principal_values=[4.0, 2.0, 1.0], orientation=turn)
        with pytest.raises(HomogenizedMaterialError, match="orthotropic along turned axes") as refused:
            homogenized_material(et.Result(c / 2 + c.T / 2, k=k / 2 + k.T / 2))
        said = str(refused.value).split("Along them three values of thermal_conductivity are ")[1]
        amount = float(said.split(" %")[0])
        assert amount <= 1e-9 if share else amount > 10


# --------------------------------------------------------------------------- HK5, HK6: from the cell to the part

def heat_cell(axis) -> dict:
    """The two layers of ``et.LAYERS`` along x (an octant, reflected) or along z (a whole cell)."""
    table = {m: {"thermal_conductivity": v["thermal_conductivity"]} for m, v in et.materials().items()}
    if axis == 2:
        return et.box((1, 1, 1), et.stack(1), {"type": "thermal.homogenization3d", "cell": "whole"}, 0.5, table=table)
    return et.box((0.5,) * 3, [slab("stiff", 0, F[0] / 2, 0.5)], {"type": "thermal.homogenization3d", "cell": "mirrored_octant"},
                  0.25, background="soft", table=table)


def slab(name, start, end, side) -> dict:
    return {"name": name, "type": "box", "material": "stiff", "xmin": start, "xmax": end, "ymin": 0, "ymax": side,
            "zmin": 0, "zmax": side}


def heat_part(features, faces, table, h, background=None) -> dict:
    return et.box((1, 1, 1), features, {"type": "thermal.steady3d", "prescribed_temperature": dict(
        zip(faces, ("300 K", "310 K")))}, h, background=background, table=table)


def heat_rate(doc, face) -> float:
    return et.solve(doc).heat_rates_by_boundary()[face]


@pytest.mark.parametrize("flow", [0, 2], ids=["flow along x", "flow along z"])
@pytest.mark.parametrize("axis", [0, 2], ids=["layers across x", "layers across z"])
def test_hk5_a_part_of_the_material_carries_the_heat_of_the_drawn_one(axis, flow, tmp_path):
    block = [{"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "board", "thickness": 1, "material": "board", "region": "board"}]}]
    sides = {0: ("left", "right"), 2: ("z0", "z1")}[flow]
    part = et.material_of(heat_cell(axis), heat_part(block, sides, {}, 0.5), tmp_path)
    assert isinstance(part["materials"]["board"]["thermal_conductivity"], list)
    table = heat_cell(axis)["materials"]
    if axis == 2:
        drawn = heat_part(et.stack(0.5, 2), sides, table, 0.5)
    else:                                               # two periods of the reflected cell: stiff at both ends and between
        half = F[0] / 4
        pieces = [slab("a", 0, half, 1), slab("b", 0.5 - half, 0.5 + half, 1), slab("c", 1 - half, 1, 1)]
        sides = tuple(et.named(s) for s in sides)
        drawn = heat_part(pieces, sides, table, 0.25, background="soft")
    high = {"left": "right", "z0": "z1", "x0": "x1"}
    exact = (ACROSS if axis == flow else ALONG) * 10 * 1e-3
    got = heat_rate(part, {0: "right", 2: "z1"}[flow]), heat_rate(drawn, high[sides[0]])
    print("HK5", axis, flow, [g / exact - 1 for g in got])
    assert got == pytest.approx((exact, exact), rel=1e-9) and got[0] == pytest.approx(got[1], rel=1e-9)


FLUX, HEIGHT = 4000.0, 1.0


def under_flux(features, h, **changes) -> dict:
    d = et.heated((0.5, 0.5, HEIGHT), features, h, (*et.SIDES, "z0"), **changes)
    d["physics"]["p"]["inward_heat_flux"] = {"z1": f"{FLUX} W/m^2"}
    return d


def top_displacement(doc) -> float:
    """The area mean of u_z over the top face."""
    r = et.solve(doc)
    x = r.mesh.nodes
    faces = np.concatenate([r.mesh.tets[:, list(c)] for c in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))])
    faces = faces[np.isclose(x[faces, 2], x[:, 2].max()).all(axis=1)]
    area = np.linalg.norm(np.cross(x[faces[:, 1]] - x[faces[:, 0]], x[faces[:, 2]] - x[faces[:, 0]]), axis=1)
    return float(area @ np.asarray(r.displacement)[faces, 2].mean(axis=1) / area.sum())


def test_hk6_a_heat_flux_lifts_the_block_as_the_closed_form_says(tmp_path, capsys):
    block = [{"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "board", "thickness": HEIGHT, "material": "board", "region": "board"}]}]
    part = et.material_of(et.cell(), under_flux(block, 0.25, table={}), tmp_path)
    assert capsys.readouterr().err == ""                            # nothing is left out, nothing is added by hand
    assert values(part["materials"]["board"]) == pytest.approx([ALONG, ALONG, ACROSS], rel=1e-9)
    _e, nu, a, _k, f = np.array(list(et.LAYERS.values())).T
    lifted = HEIGHT * 1e-3 * (f @ (a * (1 + nu) / (1 - nu))) * (et.RISE + FLUX * HEIGHT * 1e-3 / (2 * ACROSS))
    of_block = top_displacement(part)
    print("HK6", of_block / lifted - 1)
    assert of_block == pytest.approx(lifted, rel=1e-9)
    away = [abs(top_displacement(under_flux(et.stack(HEIGHT / n, n), 0.25)) / of_block - 1) for n in (2, 4, 8)]
    print("HK6b", away)
    assert away[0] > away[1] > away[2] and away[2] <= 0.7 * away[1]


# --------------------------------------------------------------------------- HK7

def test_hk7_turned_values_are_galerkins_turned_tensor():
    from galerkin.anisotropic_material import principal_tensor
    from galerkin.thermal3d import solve_steady_heat_3d
    from simcase import anisotropic3d
    from simcase.thermal3d import solver_inputs
    c, s = np.cos(np.radians(30)), np.sin(np.radians(30))
    doc = heat_part([{"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "board", "thickness": 1, "material": "board", "region": "board"}]}], ("left", "right"), {}, 0.25)
    k = homogenized_material(em.Result(np.diag([ALONG, ALONG / 2, ACROSS]), em.CONDUCTIVITY)).material
    doc["materials"]["board"] = k
    doc["physics"]["p"]["material_axes"] = {"board": {"axis_1": [c, s, 0], "axis_2": [-s, c, 0]}}
    r = et.solve(doc)
    axes = anisotropic3d.region_axes(r.doc, {"board": "board"}, ["board"])["board"]
    assert np.allclose(axes, [[c, -s, 0], [s, c, 0], [0, 0, 1]], atol=1e-15)
    inputs, _by_key = solver_inputs(r.doc, r.mesh, r.built)
    inputs["thermal_conductivity"] = {"board": principal_tensor(principal_values=values(k), orientation=axes)}
    direct = solve_steady_heat_3d(r.mesh, **inputs)
    assert et.sha(direct.temperature) == et.sha(r.temperature)
    assert et.sha(direct.reaction_heat_rate) == et.sha(r.reaction_heat_rate)
    # insulated sides turn the flow a little, so the rate lies between k_x - k_xy^2 / k_y (no flow across) and k_x
    kxx, kyy, kxy = (c * c * ALONG + s * s * ALONG / 2, s * s * ALONG + c * c * ALONG / 2, c * s * ALONG / 2)
    rate = r.heat_rates_by_boundary()["right"] / 10e-3
    assert kxx - kxy ** 2 / kyy < rate < kxx


# --------------------------------------------------------------------------- HK8

def other_documents() -> dict:
    """{type: an example} of the 3D types that do not read three values, one each."""
    out = {"joule.steady3d": joule._steady_base(), "joule.transient3d": joule._transient_base(False),
           "thermal.homogenization3d": heat_cell(2), "mechanics.elasticity3d": et.box(
               (1, 1, 1), et.stack(1), {"type": "mechanics.elasticity3d", "supports": {"z0": "fixed"},
                                        "gauge_pressure": {"z1": "1 MPa"}}, 0.5)}         # these have no example file
    for path in sorted(EXAMPLES.glob("*.json")):
        d = json.loads(path.read_text(encoding="utf-8"))
        types = {p.get("type") for p in (d.get("physics") or {}).values() if isinstance(p, dict)}
        if len(types) == 1 and d.get("openphysics") == "0.3" and next(iter(types)).endswith("3d") \
                and not types & set(ONE_THREE):
            out.setdefault(next(iter(types)), d)
    return out


OTHERS = other_documents()
#: the 3D types that read a material's thermal_conductivity, and one value of it
ONE_VALUE = {"acoustics.pressure3d", "em.induction_heating3d", "joule.steady3d", "joule.transient3d", "mechanics.homogenization3d", "thermal.homogenization3d",
             "mechanics.transient_thermoelastic3d", "thermoelectric.steady3d", "thermoelectric.transient3d"}


def test_hk8_every_type_that_reads_one_value_is_tried():
    assert ONE_VALUE | {"mechanics.shell3d", "mechanics.elasticity3d"} <= set(OTHERS)


@pytest.mark.parametrize("physics_type", sorted(OTHERS))
def test_hk8_a_document_that_reads_one_value(physics_type, tmp_path, capsys):
    k = np.diag([ALONG, ALONG, ACROSS])
    found = homogenized_material(et.Result(et.PLY, ALPHA, k))
    model = OTHERS[physics_type]
    if physics_type not in ORTHOTROPIC_SOLID_TYPES:     # refused as a whole, before anything is written
        with pytest.raises(HomogenizedMaterialError) as refused:
            effective.add_material(model, "board", found.material)
        assert str(refused.value) == (f"a document of {physics_type} does not read the cell's orthotropic stiffness, the "
                                      f"record of a 3D solid; it is read by {', '.join(ORTHOTROPIC_SOLID_TYPES)}")
        if physics_type not in ORTHOTROPIC_PLY_TYPES:                                             # as its reader would
            with pytest.raises(DocumentError, match="orthotropic is read by"):
                Document.from_dict({**model, "materials": {**model.get("materials", {}), "board": found.material}}).validate()
        check_one_value(model, physics_type, k)
        return
    doc, omitted = effective.add_material(model, "board", found.material)
    entry = doc["materials"].pop("board")
    assert doc == {**model, "materials": model.get("materials", {})}                # its own materials as they were
    assert "thermal_conductivity" not in entry and entry["orthotropic"] == found.material["orthotropic"]
    assert omitted in entry["source"] and entry["source"].startswith(found.material["source"])
    assert f"principal values are {ACROSS:.6g}, {ALONG:.6g}, {ALONG:.6g} W/(m K)" in omitted
    assert "and a material takes one number (the limit is 1 %); give it yourself where a document needs it" in omitted
    assert f"Along x, y, z they are {ALONG:.6g}, {ALONG:.6g}, {ACROSS:.6g}; {physics_type} does not read" in omitted
    Document.from_dict({**model, "materials": {**model.get("materials", {}), "board": entry}}).validate()
    check_one_value(model, physics_type, k)


def check_one_value(model, physics_type, k):
    """What a conductivity result alone gives the document ``model``: one value, and no three."""
    with pytest.raises(HomogenizedMaterialError, match=f"A document of {physics_type} takes one thermal_conductivity"):
        effective.add_material(model, "board", homogenized_material(em.Result(k, em.CONDUCTIVITY)).material)
    one = homogenized_material(em.Result(2 * np.eye(3), em.CONDUCTIVITY)).material
    assert effective.add_material(model, "board", one)[0]["materials"]["board"] == one


def test_the_record_is_taken_where_it_is_used():
    """Review of 2026-12-23: a plate or shell document took the entry and refused it once a layer named it, because a ply's
    record has two values. Here the record is the material of a region, or of a layer."""
    record = homogenized_material(et.Result(et.PLY, ALPHA, 2 * np.eye(3))).material
    block = [{"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "board", "thickness": 1, "material": "board", "region": "board"}]}]
    held = {s: "roller" for s in (*et.SIDES, "z0")}
    wet = moisture.laminate()
    used = {"mechanics.elasticity3d": et.box((1, 1, 1), block, {"type": "mechanics.elasticity3d", "supports": held,
                                                               "gauge_pressure": {"z1": "1 MPa"}}, 0.5, table={}),
            "mechanics.thermoelastic3d": et.heated((1, 1, 1), block, 0.5, (*et.SIDES, "z0"), table={}),
            "mechanics.hygrothermal3d": {**wet, "materials": {k: v for k, v in wet["materials"].items() if k != "board"}}}
    assert set(used) == set(ORTHOTROPIC_SOLID_TYPES)
    for name, doc in used.items():
        given = record if name != "mechanics.hygrothermal3d" else {
            **{k: v for k, v in wet["materials"]["board"].items() if k != "orthotropic"}, "orthotropic": record["orthotropic"]}
        doc, omitted = effective.add_material(doc, "board", given)
        Document.from_dict(doc).validate()
        assert omitted is None
    for physics_type in sorted(set(ORTHOTROPIC_PLY_TYPES) & set(OTHERS)):
        model = OTHERS[physics_type]
        if model.get("materials"):
            with pytest.raises(DocumentError, match="takes one poisson_ratio"):
                Document.from_dict({**model, "materials": dict.fromkeys(model["materials"], record)}).validate()


def test_a_heat_document_is_told_how_to_get_the_conductivity():
    entry = homogenized_material(et.Result(et.PLY, ALPHA, np.diag([ALONG, ALONG, ACROSS]))).material
    for physics_type in ("thermal.steady3d", "thermal.transient3d"):
        with pytest.raises(HomogenizedMaterialError, match="alone, homogenize the cell as thermal.homogenization3d"):
            effective.add_material({"openphysics": "0.3", "physics": {"p": {"type": physics_type}}}, "board", entry)


def test_hk8_the_command_line_says_so(tmp_path, capsys):
    et.solve(et.cell()).save(tmp_path / "cell")
    (tmp_path / "model.json").write_text(json.dumps(OTHERS["mechanics.elasticity3d"]), encoding="utf-8")
    et.simcase("material", tmp_path / "cell", "--into", tmp_path / "model.json", "--name", "board", "-o", tmp_path / "out.json")
    said = capsys.readouterr()
    assert "note: thermal_conductivity is left out: its principal values are" in said.err
    assert "thermal_conductivity is left out" in said.out
    assert "thermal_conductivity" not in json.loads((tmp_path / "out.json").read_text(encoding="utf-8"))["materials"]["board"]
    (tmp_path / "model.json").write_text(json.dumps(OTHERS["thermoelectric.steady3d"]), encoding="utf-8")
    assert cli.main(["material", str(tmp_path / "cell"), "--into", str(tmp_path / "model.json"), "--name", "board", "-o",
                     str(tmp_path / "none.json")]) == 2
    assert "does not read the cell's orthotropic stiffness" in capsys.readouterr().err
    assert not (tmp_path / "none.json").exists()
    et.simcase("material", tmp_path / "cell")
    said = capsys.readouterr()
    assert said.err == "" and isinstance(json.loads(said.out)["thermal_conductivity"], list)


@pytest.mark.parametrize("physics_type", ONE_THREE)
def test_the_listed_types_take_the_three_values(physics_type):
    k = np.diag([ALONG, ALONG, ACROSS])                                 # the heat types read no stiffness
    cell = et.Result(et.PLY, ALPHA, k) if physics_type in ORTHOTROPIC_SOLID_TYPES else em.Result(k, em.CONDUCTIVITY)
    entry = homogenized_material(cell).material
    tree = {"openphysics": "0.3", "physics": {"p": {"type": physics_type}}}
    assert effective.add_material(tree, "board", entry) == ({**tree, "materials": {"board": entry}}, None)
    mixed = copy.deepcopy(tree)
    mixed["physics"]["q"] = {"type": "thermoelectric.steady3d"}             # as the reader: one of its types reads them
    assert effective.add_material(mixed, "board", entry)[1] is None


def test_three_values_that_are_no_conductivities_are_refused():
    tree = {"openphysics": "0.3", "physics": {"p": {"type": "thermoelectric.steady3d"}}}
    for given in (["1", "x", "2"], [1, 2, 3], ["0 W/(m K)"] * 3, []):
        with pytest.raises(HomogenizedMaterialError):
            effective.add_material(tree, "board", {"thermal_conductivity": given})
    assert cli.main(["material", "nowhere"]) == 2
