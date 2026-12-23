# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.homogenized_material``: the result of a 3D homogenization document as a material of another document.

Criteria HM1 to HM11, fixed on 2026-12-23 before the implementation (docs/packages/simcase/homogenization.md):

- HM1: two isotropic layers along x, y and z: the nine constants against thickness averages written here, 1e-9.
- HM2: a cell of one material gives its E, nu and G = E / 2(1 + nu), 1e-10.
- HM3: a document's record gives back the part of the stiffness it can hold, 1e-12 of the largest entry.
- HM4: the deviation bounds the strain energy's error over 10,000 random strains and is reached by one, 1e-10.
- HM5: 0.99 % passes and 1.01 % is refused, for each of the twelve couplings alone. HM6: a coupling below 0.1 % of the
  largest entry between two soft shears is refused.
- HM7: a stack drawn layer by layer and one block of the record, pressed across the layers with held sides: the same
  displacement, and the closed form, 1e-9.
- HM8: the reactions of an octant with an inclusion, moved by galerkin's elastic solve and no periodic tie, are the
  record's stiffness, 1e-8 of the largest entry.
- HM9: a record turned by material_axes equals galerkin given the turned tensor, bit for bit.
- HM10: folder and run, command line and Python, --into and by hand give the same.
- HM11: a refusal says when turned axes would do, with the axes (1e-6 rad), and never says so otherwise.
"""
import copy
import io
import json
import re
import struct
import subprocess
import sys
import tracemalloc
import zipfile
from pathlib import Path

import numpy as np
import pytest

from galerkin.anisotropic_material import orthotropic_elasticity_tensor, rotate_elasticity_tensor
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.homogenization import homogenize_conductivity, homogenize_elasticity, mirror_octant_cell
from galerkin.mesh3d import Mesh3D, box_mesh

import simcase
from simcase import Document, HomogenizedMaterialError, homogenized_material, run
from simcase import effective_material as effective

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "simcase"
STIFFNESS, CONDUCTIVITY = "mechanics.homogenization3d", "thermal.homogenization3d"
ORDER = {STIFFNESS: ["xx", "yy", "zz", "yz", "xz", "xy"], CONDUCTIVITY: ["x", "y", "z"]}
COUPLINGS = [(i, j) for i in range(6) for j in range(max(i + 1, 3), 6)]
#: a stiffness with nine different constants, Pa
PLY = orthotropic_elasticity_tensor(youngs_modulus=(140e9, 20e9, 9e9), poisson_ratio=(0.3, 0.25, 0.4),
                                    shear_modulus=(6e9, 4e9, 3e9))


class Result:
    """The parts of a run result ``homogenized_material`` reads, for a given tensor."""

    def __init__(self, tensor, kind=STIFFNESS, **changes):
        self.kind, self.tensor = kind, np.asarray(tensor, dtype=float)
        key = "elasticity_tensor" if kind == STIFFNESS else "thermal_conductivity"
        self._summary = {"name": "cell", "physics_type": kind, "component_order": ORDER.get(kind),
                         "cell_size": {"unit": "m", "values": [1e-3, 1e-3, 1e-3]},
                         key: [{"unit": "", "values": row} for row in self.tensor.tolist()], **changes}

    def summary(self):
        return self._summary


def constants(material) -> dict:
    """The nine numbers of an entry, read as a document reads them."""
    doc = Document.from_dict(slab({"cell": material}, [("block", 1, "cell")]))
    doc.validate()
    return {k: np.asarray(v, dtype=float) for k, v in doc.si["materials"]["cell"]["orthotropic"].items()}


def slab(materials, layers, **physics) -> dict:
    """An elasticity3d document: a 2 x 2 mm stack of (name, thickness in mm, material), pressed at the top."""
    height = sum(t for _n, t, _m in layers)
    return {"openphysics": "0.3", "name": "slab", "geometry": {"version": 1, "components": {"body": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": height},
                "background": {"material": None}, "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
                    {"name": n, "thickness": t, "material": m, "region": n} for n, t, m in layers]}]}}},
            "materials": materials, "mesh": {"element_size": "1 mm"},
            "physics": {"load": {"type": "mechanics.elasticity3d", "traction": {"z1": ["0 MPa", "0 MPa", "-10 MPa"]},
                                 "supports": {"z0": "fixed"}, **physics}}}


LAYERS = {"stiff": (70e9, 0.2, 0.3), "soft": (3.5e9, 0.4, 0.7)}                 # E, nu, fraction


def stiffness(mesh, table):
    return homogenize_elasticity(mesh, youngs_modulus={k: v[0] for k, v in table.items()},
                                 poisson_ratio={k: v[1] for k, v in table.items()}).elasticity_tensor


def layered_cell(axis):
    counts = [2, 2, 2]
    counts[axis] = 10
    mesh = box_mesh(1.0, 1.0, 1.0, *counts)
    mesh.regions = (mesh.nodes[mesh.tets].mean(axis=1)[:, axis] > 0.3).astype(int)
    mesh.region_names = ["stiff", "soft"]
    return mesh


def layer_averages() -> dict:
    """Two in-plane directions t, the normal n: every layer shares the in-plane strain and the normal stress."""
    e, nu, f = np.array(list(LAYERS.values())).T
    direct, cross = f @ (e / (1 - nu ** 2)), f @ (e * nu / (1 - nu ** 2))
    contraction = f @ (nu / (1 - nu))
    nu_tt = cross / direct
    strain = -contraction / (f @ (e / (1 - nu)))                          # in plane, for a unit normal stress
    e_n = 1 / (f @ ((1 - 2 * nu ** 2 / (1 - nu)) / e) - 2 * contraction * strain)
    return {"Et": direct - cross ** 2 / direct, "En": e_n, "nu_tt": nu_tt, "nu_tn": contraction * (1 - nu_tt),
            "nu_nt": -strain * e_n, "Gtt": f @ (e / (2 * (1 + nu))), "Gtn": 1 / (f @ (2 * (1 + nu) / e))}


# --------------------------------------------------------------------------- HM1, HM2, HM3

@pytest.mark.parametrize("axis", [0, 1, 2], ids=["x", "y", "z"])
def test_hm1_the_constants_of_a_laminate(axis):
    found = homogenized_material(Result(stiffness(layered_cell(axis), LAYERS)))
    got, a = constants(found.material), layer_averages()
    normal = [i == axis for i in range(3)]
    pairs = ((0, 1), (0, 2), (1, 2))
    nu = {(False, False): "nu_tt", (False, True): "nu_tn", (True, False): "nu_nt"}
    assert got["youngs_modulus"] == pytest.approx([a["En" if n else "Et"] for n in normal], rel=1e-9)
    assert got["poisson_ratio"] == pytest.approx([a[nu[normal[i], normal[j]]] for i, j in pairs], rel=1e-9)
    assert got["shear_modulus"] == pytest.approx([a["Gtn" if normal[i] or normal[j] else "Gtt"] for i, j in pairs],
                                                 rel=1e-9)
    assert found.deviation <= 1e-9 and found.physics_type == STIFFNESS


def test_hm2_one_material():
    mesh = box_mesh(2.0, 1.25, 0.8, 4, 3, 2)
    mesh.regions, mesh.region_names = np.zeros(len(mesh.tets), int), ["m"]
    got = constants(homogenized_material(Result(stiffness(mesh, {"m": (70e9, 0.33)}))).material)
    assert got["youngs_modulus"] == pytest.approx([70e9] * 3, rel=1e-10)
    assert got["poisson_ratio"] == pytest.approx([0.33] * 3, rel=1e-10)
    assert got["shear_modulus"] == pytest.approx([70e9 / 2.66] * 3, rel=1e-10)


def octant(n=4):
    """A box octant with an inclusion of three different half sides in its far corner, the cell's centre."""
    mesh = box_mesh(1.0, 1.2, 0.8, n, n, n)
    far = mesh.nodes[mesh.tets].mean(axis=1) / [1.0, 1.2, 0.8]
    mesh.regions = np.all(far > [0.25, 0.5, 0.5], axis=1).astype(int)
    mesh.region_names = ["soft", "stiff"]
    return mesh


@pytest.mark.parametrize("which", ["ply", "inclusion", "nearly empty inclusion"])
def test_hm3_a_document_gives_back_the_stiffness(which):
    table = {"soft": LAYERS["soft"], "stiff": LAYERS["stiff"] if which == "inclusion" else (3.5e3, 0.4)}
    tensor = PLY if which == "ply" else stiffness(mirror_octant_cell(octant()), table)
    tensor = tensor / 2 + tensor.T / 2
    again = orthotropic_elasticity_tensor(**constants(homogenized_material(Result(tensor)).material))
    held = tensor.copy()
    for i, j in COUPLINGS:
        held[i, j] = held[j, i] = 0.0
    assert np.abs(again - held).max() <= 1e-12 * np.abs(tensor).max()


# --------------------------------------------------------------------------- HM4, HM5, HM6: the deviation

def coupled(i, j, size):
    """PLY with one coupling that makes the energy's largest error ``size``: |c| sqrt((C0^-1)_ii (C0^-1)_jj)."""
    inverse = np.linalg.inv(PLY)
    tensor = PLY.copy()
    tensor[i, j] = tensor[j, i] = size / np.sqrt(inverse[i, i] * inverse[j, j])
    return tensor


def test_there_are_twelve_couplings():
    assert len(COUPLINGS) == 12


@pytest.mark.parametrize("i, j", COUPLINGS)
def test_hm4_the_deviation_bounds_the_energy(i, j):
    tensor = coupled(i, j, 0.3)
    share = effective.deviation(tensor, effective.record_part(tensor))
    assert share == pytest.approx(0.3, rel=1e-10)
    strain = np.random.default_rng(6 * i + j).normal(size=(10_000, 6)) / np.sqrt(np.diag(PLY))
    held = np.einsum("ni,ij,nj->n", strain, PLY, strain)
    error = np.abs(np.einsum("ni,ij,nj->n", strain, tensor, strain) / held - 1)
    assert error.max() <= share * (1 + 1e-12) and error.max() > 0.5 * share
    values, vectors = np.linalg.eig(np.linalg.solve(PLY, tensor))
    worst = np.real(vectors[:, np.argmax(np.abs(values - 1))])
    assert abs(worst @ tensor @ worst / (worst @ PLY @ worst) - 1) == pytest.approx(share, rel=1e-10)


@pytest.mark.parametrize("i, j", COUPLINGS)
def test_hm5_the_limit(i, j):
    found = homogenized_material(Result(coupled(i, j, 0.0099)))
    assert found.deviation == pytest.approx(0.0099, rel=1e-9) and "0.99 %" in found.material["source"]
    with pytest.raises(HomogenizedMaterialError) as refused:
        homogenized_material(Result(coupled(i, j, 0.0101)))
    order = ORDER[STIFFNESS]
    assert "by up to 1.01 %" in str(refused.value) and f"C({order[i]}, {order[j]}) = " in str(refused.value)


def test_hm6_a_coupling_of_soft_shears_counts():
    tensor = np.diag([1000.0, 1000, 1000, 0.01, 0.01, 0.01]) * 1e9
    tensor[3, 4] = tensor[4, 3] = 0.005e9
    assert tensor[3, 4] < 1e-3 * tensor.max()
    with pytest.raises(HomogenizedMaterialError, match="by up to 50 %"):
        homogenized_material(Result(tensor))


# --------------------------------------------------------------------------- HM7, HM8, HM9: the record in use

def test_hm7_a_stack_and_its_material_move_alike():
    isotropic = {k: {"youngs_modulus": f"{e!r} Pa", "poisson_ratio": nu} for k, (e, nu, _f) in LAYERS.items()}
    sides = {"supports": {"z0": "roller", "left": "roller", "right": "roller", "bottom": "roller", "top": "roller"}}
    layers = [(f"{name}{i}", 10 * LAYERS[name][2], name) for i in range(3) for name in LAYERS]
    material = homogenized_material(Result(stiffness(layered_cell(2), LAYERS))).material
    top = []
    for doc in (slab(isotropic, layers, **sides), slab({"cell": material}, [("block", 30, "cell")], **sides)):
        r = run(Document.from_dict(doc), verbose=False)
        z = r.mesh.nodes[:, 2]
        moved = np.asarray(r.displacement)[np.isclose(z, z.max()), 2]
        assert np.ptp(moved) <= 1e-9 * abs(moved.mean())
        top.append(moved.mean())
    exact = -10e6 * 30e-3 * sum(f * (1 + nu) * (1 - 2 * nu) / (e * (1 - nu)) for e, nu, f in LAYERS.values())
    assert top == pytest.approx([exact, exact], rel=1e-9) and top[0] == pytest.approx(top[1], rel=1e-9)


def test_hm8_the_reactions_of_an_octant():
    mesh = octant()
    table = {k: LAYERS[k] for k in ("soft", "stiff")}
    size = mesh.nodes.max(axis=0)
    faces = [(axis, side, np.flatnonzero(np.isclose(mesh.nodes[:, axis], side * size[axis])))
             for axis in range(3) for side in (0, 1)]
    again = orthotropic_elasticity_tensor(**constants(homogenized_material(
        Result(stiffness(mirror_octant_cell(mesh), table))).material))
    columns = np.zeros((3, 3))
    for pulled in range(3):
        held = {(int(n), axis): size[axis] * (side == 1 and axis == pulled) for axis, side, nodes in faces for n in nodes}
        r = solve_elasticity_3d(mesh, youngs_modulus={k: v[0] for k, v in table.items()},
                                poisson_ratio={k: v[1] for k, v in table.items()}, prescribed_displacement=held)
        columns[:, pulled] = [r.reaction_force[nodes, axis].sum() * size[axis] / size.prod()
                              for axis, side, nodes in faces if side == 1]
    assert np.abs(columns - again[:3, :3]).max() <= 1e-8 * np.abs(again).max()


def test_hm9_a_turned_record_is_galerkins_turned_tensor():
    material = homogenized_material(Result(stiffness(layered_cell(0), LAYERS))).material
    doc = slab({"cell": material}, [("block", 3, "cell")],
               material_axes={"block": {"axis_1": [3, 4, 0], "axis_2": [-4, 3, 0]}})
    r = run(Document.from_dict(doc), verbose=False)
    turned = rotate_elasticity_tensor(elasticity_tensor=orthotropic_elasticity_tensor(**constants(material)),
                                      orientation=np.array([[0.6, -0.8, 0], [0.8, 0.6, 0], [0, 0, 1.0]]))
    base = np.flatnonzero(np.isclose(r.mesh.nodes[:, 2], 0))
    direct = solve_elasticity_3d(r.mesh, elasticity_tensor=turned, traction={"z1": (0.0, 0.0, -10e6)},
                                 prescribed_displacement={(int(n), c): 0.0 for n in base for c in range(3)})
    assert np.array_equal(r.displacement, direct.displacement) and np.array_equal(r.stress, direct.stress)
    plain = run(Document.from_dict(slab({"cell": material}, [("block", 3, "cell")])), verbose=False)
    assert not np.allclose(plain.displacement, r.displacement, rtol=1e-3)              # the axes matter here


# --------------------------------------------------------------------------- HM10: every way to the same entry

@pytest.fixture(scope="module")
def saved(tmp_path_factory):
    result = run(Document.load(EXAMPLES / "homogenization_layer_stack.json"), verbose=False)
    folder = tmp_path_factory.mktemp("cell") / "result"
    result.save(folder)
    return result, folder


def command(*arguments):
    done = subprocess.run([sys.executable, "-m", "simcase", "material", *map(str, arguments)], capture_output=True,
                          text=True, encoding="utf-8", cwd=ROOT)
    return done.returncode, done.stdout, done.stderr


def test_hm10_every_way_gives_the_same(saved, tmp_path):
    result, folder = saved
    found = homogenized_material(result)
    assert homogenized_material(folder) == homogenized_material(str(folder)) == found
    code, out, err = command(folder)
    assert (code, err) == (0, "") and json.loads(out) == found.material
    assert str(folder) not in out                                                    # the entry names no path
    target = slab({"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}},
                  [("base", 1, "steel"), ("board", 1, "board")])
    model, new = tmp_path / "model.json", tmp_path / "new.json"
    model.write_text(json.dumps(target), encoding="utf-8")
    before = model.read_bytes()
    code, out, err = command(folder, "--into", model, "--name", "board", "-o", new)
    assert code == 0 and "materials.board" in out, err
    by_hand = copy.deepcopy(target)
    by_hand["materials"]["board"] = found.material
    assert json.loads(new.read_text(encoding="utf-8")) == by_hand and model.read_bytes() == before
    Document.load(new).validate()
    code, _out, err = command(folder, "--into", model, "--name", "board", "-o", new)
    assert code == 2 and "exists" in err


# --------------------------------------------------------------------------- HM11: turned axes

def rotation(rng):
    q, r = np.linalg.qr(rng.normal(size=(3, 3)))
    q = q * np.sign(np.diag(r))
    return q * np.linalg.det(q)


def refusal(tensor) -> str:
    with pytest.raises(HomogenizedMaterialError) as refused:
        homogenized_material(Result(tensor))
    return str(refused.value)


def test_hm11_turned_axes_are_found_and_named():
    entry = homogenized_material(Result(PLY)).material
    rng = np.random.default_rng(23)
    for _ in range(100):
        r = rotation(rng)
        turned = rotate_elasticity_tensor(elasticity_tensor=PLY, orientation=r)
        axes, share = effective.turned_axes(turned)
        assert share <= 1e-9 and np.linalg.det(axes) == pytest.approx(1, abs=1e-12)
        match = np.abs(axes.T @ r)                                    # the same three lines, in some order
        assert np.sin(np.arccos(np.clip(match.max(axis=0), 0, 1))).max() <= 1e-6
        text = refusal(turned)
        assert "It is orthotropic along turned axes" in text
        one, two = (json.loads(v) for v in re.findall(r"axis_\d (\[[^]]*\])", text))
        assert np.array_equal(np.column_stack([one, two]), axes[:, :2])
        Document.from_dict(slab({"cell": entry}, [("block", 1, "cell")],                # a document takes them as printed
                                material_axes={"block": {"axis_1": one, "axis_2": two}})).validate()


def test_hm11_no_axes_and_equal_principal_values():
    rng = np.random.default_rng(5)
    other = rotate_elasticity_tensor(elasticity_tensor=PLY, orientation=rotation(rng))
    text = refusal(PLY + other)
    assert "No turned axes were found" in text and "It is orthotropic" not in text
    tetragonal = orthotropic_elasticity_tensor(youngs_modulus=(50e9, 50e9, 9e9), poisson_ratio=(0.1, 0.3, 0.3),
                                               shear_modulus=(3e9, 4e9, 4e9))
    c, s = np.cos(np.pi / 6), np.sin(np.pi / 6)
    text = refusal(rotate_elasticity_tensor(elasticity_tensor=tetragonal,
                                            orientation=np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]])))
    assert "It is orthotropic along turned axes (15 degrees" in text     # its mirror planes are 45 degrees apart


@pytest.mark.parametrize("name", ["ply", "nearly tetragonal", "nearly cubic"])
def test_a_small_coupling_does_not_hide_the_turned_axes(name):
    """Review of 2026-12-23: the contractions' axes turn by coupling / eigenvalue gap, so a cell a little off an
    orthotropic one, and turned, was refused as having no axes. The axes it was made with are within the limit."""
    base = {"ply": PLY, "nearly tetragonal": orthotropic_elasticity_tensor(
                youngs_modulus=(50e9, 50.9e9, 9e9), poisson_ratio=(0.1, 0.3, 0.3), shear_modulus=(3e9, 4e9, 4.1e9)),
            "nearly cubic": orthotropic_elasticity_tensor(
                youngs_modulus=(50e9,) * 3, poisson_ratio=(0.3,) * 3, shear_modulus=(22e9, 20e9, 21e9))}[name]
    rng = np.random.default_rng(7)
    scale = np.sqrt(np.outer(np.diag(base), np.diag(base)))
    for share in (0.003, 0.0099):
        for _ in range(15):
            coupling = np.zeros((6, 6))
            for i, j in COUPLINGS:
                coupling[i, j] = coupling[j, i] = rng.normal() * scale[i, j]
            cell = base + coupling * share / effective.deviation(base + 1e-6 * coupling, base) * 1e-6
            assert effective.deviation(cell, effective.record_part(cell)) == pytest.approx(share, rel=1e-6)
            turned = rotate_elasticity_tensor(elasticity_tensor=cell, orientation=rotation(rng))
            axes, found = effective.turned_axes(turned / 2 + turned.T / 2)
            assert found <= effective.DEVIATION_LIMIT and np.allclose(axes.T @ axes, np.eye(3), atol=1e-13)


# --------------------------------------------------------------------------- conductivity, refusals

def test_a_conductivity_is_one_number_or_refused():
    table = {"soft": 0.3, "stiff": 30.0}
    mesh = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    mesh.regions = np.all(mesh.nodes[mesh.tets].mean(axis=1) > 0.5, axis=1).astype(int)
    mesh.region_names = ["soft", "stiff"]
    cubic = homogenize_conductivity(mirror_octant_cell(mesh), thermal_conductivity=table).thermal_conductivity
    found = homogenized_material(Result(cubic, CONDUCTIVITY))
    assert found.material["thermal_conductivity"] == f"{float(np.trace(cubic / 2 + cubic.T / 2)) / 3!r} W/(m K)"
    assert set(found.material) == {"thermal_conductivity", "source"} and found.deviation <= 1e-3
    for share, taken in ((0.0099, True), (0.0101, False)):
        tensor = 2.0 * np.diag([1 + share, 1 - share, 1.0])
        if taken:
            assert homogenized_material(Result(tensor, CONDUCTIVITY)).deviation == pytest.approx(share, rel=1e-9)
        else:
            with pytest.raises(HomogenizedMaterialError, match="one thermal_conductivity per material"):
                homogenized_material(Result(tensor, CONDUCTIVITY))


def lopsided():
    tensor = PLY.copy()
    tensor[0, 1] *= 1.01
    return tensor


@pytest.mark.parametrize("result, message", [
    (Result(np.eye(3), "mechanics.homogenization2d"), "extrude it by one layer"),
    (Result(np.eye(3), "thermal.steady3d"), "a result of thermal.steady3d"),
    (object(), "a result of object"),
    (Result(np.eye(3)), r"not a finite \(6, 6\) tensor"),
    (Result(PLY * np.nan), r"not a finite \(6, 6\) tensor"),
    (Result(PLY, component_order=["xx", "yy", "zz", "xy", "yz", "xz"]), "component order"),
    (Result(PLY, elasticity_tensor=[{"values": row} for row in (2 * PLY).tolist()]), "do not hold the same"),
    (Result(lopsided()), "not symmetric"),
    (Result(np.diag([1.0, 1, 1, 1, 1, -1])), "not positive definite"),
], ids=["2d", "other kind", "no result", "shape", "nan", "order", "summary", "symmetry", "definite"])
def test_refusals(result, message):
    with pytest.raises(HomogenizedMaterialError, match=message):
        homogenized_material(result)


def test_folders_and_documents_refused(saved, tmp_path):
    _result, folder = saved
    with pytest.raises(HomogenizedMaterialError, match="no readable summary.json"):
        homogenized_material(tmp_path)
    (tmp_path / "bare").mkdir()
    (tmp_path / "bare" / "summary.json").write_bytes((folder / "summary.json").read_bytes())
    with pytest.raises(HomogenizedMaterialError, match="results.save_fields true"):
        homogenized_material(tmp_path / "bare")
    entry = homogenized_material(folder).material
    tree = slab({"cell": entry}, [("block", 1, "cell")])
    for broken, name, message in ((tree, "cell", "has a material of that name"), (tree, "", "give the material a name"),
                                  ({"openphysics": "0.2"}, "a", "format 0.3"), ({**tree, "materials": []}, "a", "expected")):
        with pytest.raises(HomogenizedMaterialError, match=message):
            effective.add_material(broken, name, entry)
    model = tmp_path / "model.json"
    model.write_text(json.dumps(tree), encoding="utf-8")
    code, out, err = command(folder, "--into", model, "--name", "b", "-o", model)
    assert (code, out) == (2, "") and "exists" in err
    code, out, err = command(folder, "--name", "b")
    assert (code, out) == (2, "") and "go together" in err


@pytest.mark.parametrize("damage", ["empty", "cut", "no archive"])
def test_a_damaged_fields_file_is_refused(saved, tmp_path, damage):
    _result, folder = saved
    whole = (folder / "fields.npz").read_bytes()
    (tmp_path / "summary.json").write_bytes((folder / "summary.json").read_bytes())
    for cut in {"empty": [0], "cut": [len(whole) // 4, len(whole) // 2, len(whole) - 30], "no archive": [None]}[damage]:
        (tmp_path / "fields.npz").write_bytes(b"nothing of the kind" if cut is None else whole[:cut])
        with pytest.raises(HomogenizedMaterialError, match="no elasticity_tensor in fields.npz"):
            homogenized_material(tmp_path)


def test_a_fields_file_that_lies_about_its_size_is_not_unpacked(saved, tmp_path):
    """300 MB of zeros in 300 kB, and an array file that claims 8 TB: refused, and neither unpacked nor allocated."""
    _result, folder = saved
    (tmp_path / "summary.json").write_bytes((folder / "summary.json").read_bytes())
    data, claim = io.BytesIO(), io.BytesIO()
    with zipfile.ZipFile(data, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr("elasticity_tensor.npy", bytes(300 * 2 ** 20))
    honest = data.getvalue()
    lying = bytearray(honest)
    struct.pack_into("<L", lying, lying.rfind(b"PK\1\2") + 24, 416)                    # the directory says 416 bytes
    np.lib.format.write_array_header_1_0(claim, {"descr": "<f8", "fortran_order": False, "shape": (10 ** 6, 10 ** 6)})
    data = io.BytesIO()
    with zipfile.ZipFile(data, "w") as archive:
        archive.writestr("elasticity_tensor.npy", claim.getvalue())
    for content in (honest, bytes(lying), data.getvalue()):
        (tmp_path / "fields.npz").write_bytes(content)
        tracemalloc.start()
        try:
            with pytest.raises(HomogenizedMaterialError, match="no elasticity_tensor in fields.npz"):
                homogenized_material(tmp_path)
            assert tracemalloc.get_traced_memory()[1] < 20 * 2 ** 20
        finally:
            tracemalloc.stop()


def npy(header, body=b"", version=b"\1\0"):
    """An array file with ``header`` as it stands, padded as numpy pads it."""
    text = header.encode("latin1")
    text += b" " * (-(len(text) + 11) % 64) + b"\n"
    size = len(text).to_bytes(2 if version[0] == 1 else 4, "little")
    return b"\x93NUMPY" + version + size + text + body


SIX = "{'descr': %s, 'fortran_order': False, 'shape': %s, }"
#: headers that numpy reads as arrays, or whose reading ends in another error than ValueError; none is a float64 (6, 6)
FOREIGN_ARRAYS = {
    "800 million elements of no size": npy(SIX % ("[('a', '<f8', (0,))]", "(800000000,)")),
    "text": npy(SIX % ("'|S8'", "(6, 6)"), b"1.0".ljust(8) * 36),
    "text of no size": npy(SIX % ("'<U0'", "(800000000,)")),
    "a boolean in the shape": npy(SIX % ("'<f8'", "(True, 36)"), bytes(288)),
    "a deep type": npy(SIX % ("(" * 3000, "(6, 6)"), bytes(288)),
    "complex": npy(SIX % ("'<c16'", "(6, 6)"), bytes(576)),
    "integers": npy(SIX % ("'<i8'", "(6, 6)"), bytes(288)),
    "another shape": npy(SIX % ("'<f8'", "(3, 12)"), bytes(288)),
    "another shape of its size": npy(SIX % ("'<f8'", "(36,)"), bytes(288)),
    "a short body": npy(SIX % ("'<f8'", "(6, 6)"), bytes(280)),
    "a long body": npy(SIX % ("'<f8'", "(6, 6)"), bytes(296)),
    "a broken body": npy(SIX % ("'<f8'", "(6, 6)"), bytes(285)),
    "a header past the end": b"\x93NUMPY\1\0\xff\xff{'descr': '<f8'",
    "version 3": npy(SIX % ("'<f8'", "(6, 6)"), bytes(288), b"\3\0"),
    "nothing": b"",
}


def with_array(folder, target, key, content):
    """A copy of the results ``folder`` whose ``fields.npz`` holds ``content`` as the array file ``key``."""
    (target / "summary.json").write_bytes((folder / "summary.json").read_bytes())
    with zipfile.ZipFile(folder / "fields.npz") as old, zipfile.ZipFile(target / "fields.npz", "w") as new:
        for name in old.namelist():
            new.writestr(name, content if name == f"{key}.npy" else old.read(name))


@pytest.mark.parametrize("name", FOREIGN_ARRAYS)
def test_an_array_of_another_kind_is_refused_before_it_is_made(name, saved, tmp_path):
    """The first took 6.3 GB from a request of 848 bytes; the others ended in another error than the refusal, or lost
    their imaginary part."""
    _result, folder = saved
    with_array(folder, tmp_path, "elasticity_tensor", FOREIGN_ARRAYS[name])
    tracemalloc.start()
    try:
        with pytest.raises(HomogenizedMaterialError, match="no elasticity_tensor in fields.npz"):
            homogenized_material(tmp_path)
        assert tracemalloc.get_traced_memory()[1] < 20 * 2 ** 20
    finally:
        tracemalloc.stop()


@pytest.mark.parametrize("key", ["linear_expansion_coefficient", "thermal_conductivity"])
@pytest.mark.parametrize("name", ["text", "800 million elements of no size", "another shape"])
def test_a_thermal_array_of_another_kind_is_refused(key, name, saved, tmp_path):
    _result, folder = saved
    with zipfile.ZipFile(folder / "fields.npz") as archive:
        if f"{key}.npy" not in archive.namelist():
            (tmp_path / "more").mkdir()
            source = tmp_path / "more"
            (source / "summary.json").write_bytes((folder / "summary.json").read_bytes())
            with zipfile.ZipFile(source / "fields.npz", "w") as new:
                for member in archive.namelist():
                    new.writestr(member, archive.read(member))
                new.writestr(f"{key}.npy", b"")
            folder = source
    with_array(folder, tmp_path, key, FOREIGN_ARRAYS[name])
    with pytest.raises(HomogenizedMaterialError, match="in fields.npz"):
        homogenized_material(tmp_path)


def test_both_orders_and_both_byte_orders_are_read(saved, tmp_path):
    """numpy states a transposed array as fortran_order True; a big-endian machine writes >f8."""
    result, folder = saved
    c = np.asarray(result.tensor)
    for i, (array, order) in enumerate(((c, "C"), (c, "F"), (c.astype(">f8"), "C"))):
        content = io.BytesIO()
        np.save(content, np.array(array, order=order))
        assert (b"True" in content.getvalue()) == (order == "F")
        (tmp_path / str(i)).mkdir()
        with_array(folder, tmp_path / str(i), "elasticity_tensor", content.getvalue())
        assert homogenized_material(tmp_path / str(i)).material == homogenized_material(folder).material


@pytest.mark.parametrize("change", [
    {"name": "half \ud800 of a pair"}, {"physics_type": "\ud800"}, {"cell_size": {"values": [10 ** 400, 1, 1]}},
    {"elasticity_tensor": [{"values": [10 ** 400] * 6}] * 6}], ids=["name", "type", "size", "tensor"])
def test_a_summary_that_cannot_be_shown_or_counted_is_refused(change, saved, tmp_path):
    _result, folder = saved
    summary = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
    (tmp_path / "summary.json").write_text(json.dumps({**summary, **change}), encoding="utf-8")
    (tmp_path / "fields.npz").write_bytes((folder / "fields.npz").read_bytes())
    with pytest.raises(HomogenizedMaterialError) as caught:
        homogenized_material(tmp_path)
    str(caught.value).encode()


@pytest.mark.parametrize("key", ["name", "cell_size"])
def test_a_summary_without_its_cell_is_refused(saved, tmp_path, key):
    _result, folder = saved
    summary = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
    del summary[key]
    (tmp_path / "summary.json").write_text(json.dumps(summary), encoding="utf-8")
    (tmp_path / "fields.npz").write_bytes((folder / "fields.npz").read_bytes())
    with pytest.raises(HomogenizedMaterialError, match="the cell's name and cell_size"):
        homogenized_material(tmp_path)


def test_the_public_names():
    assert simcase.homogenized_material is effective.homogenized_material
    assert simcase.HomogenizedMaterial is effective.HomogenizedMaterial
    assert simcase.add_material is effective.add_material and simcase.material_of_files is effective.material_of_files
    assert {"add_material", "material_of_files"} <= set(simcase.__all__)
