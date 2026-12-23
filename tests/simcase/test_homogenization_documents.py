# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Homogenization documents (``mechanics.`` and ``thermal.homogenization2d`` / ``3d``).

Registered before the implementation (2026-12-23), never loosened:
- C1: every array of a run, and of the fields.npz the command line writes, has the SHA-256 of the engine called by the
  test on the saved mesh with SI numbers the test writes itself. Every example.
- C2: twice in one process and once in a new process: bit-identical.
- C3: the refusals, by code and path, before any solve.
- H1: layers (fractions 0.2, 0.5, 0.3) along x and along y against the exact laminate, <= 1e-10.
- H2: circle f = 0.3, k 10:1, mirrored_quarter, h/L = 0.04, 0.02, 0.01 against Rayleigh's solution: finest <= 1e-3,
  decreasing, log-log slope in [1.6, 2.4].
- H3: the cell's origin does not matter: a centred circle and the cell shifted by half a period agree within the sum
  of their two errors against Rayleigh + 1e-12.
- H4: equal shear moduli (Hill): the deviatoric part <= 1e-10, the bulk part <= 1e-3 at h/L = 0.01.
- H5: 3d layers along z against the exact laminate, <= 1e-10.
- H6: symmetric <= 1e-12, mean stress (flux) = energy tensor <= 1e-10, inside the Voigt-Reuss (Wiener) bounds.
H7 (scikit-fem) is test_crosscheck_skfem_homogenization_documents.py.
"""

from __future__ import annotations

import copy
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from refsol import homogenization as ref
from simcase import Document, run
from simcase import homogenization as kind
from simcase.diagnostics import DocumentError

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "simcase"
FRACTIONS = (0.2, 0.5, 0.3)
E_LAYERS, NU_LAYERS, K_LAYERS = (1e9, 10e9, 3e9), (0.30, 0.25, 0.40), (1.0, 10.0, 3.0)
RADIUS = float(np.sqrt(0.3 / np.pi))


def example(name) -> dict:
    return json.loads((EXAMPLES / f"homogenization_{name}.json").read_text(encoding="utf-8"))


def cell2d(kind_, features, materials, h, *, cell="whole", side=1.0, plane=None, background="m0") -> dict:
    entry = {"type": kind_, "cell": cell}
    if plane:
        entry["plane"] = plane
    return {"openphysics": "0.3", "name": "cell",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "2d", "length_unit": "mm", "depth": None,
                "domain": {"xmin": 0, "xmax": side, "ymin": 0, "ymax": side},
                "background": {"material": background}, "features": features}}},
            "materials": materials, "physics": {"p": entry}, "mesh": {"element_size": f"{h} mm"}}


def elastic(e, nu) -> dict:
    return {f"m{i}": {"youngs_modulus": f"{a!r} Pa", "poisson_ratio": b} for i, (a, b) in enumerate(zip(e, nu))}


def heat(k) -> dict:
    return {f"m{i}": {"thermal_conductivity": f"{a!r} W/(m K)"} for i, a in enumerate(k)}


def layers(axis) -> list:
    """Three slabs filling the unit cell, stacked along ``axis`` (the last two drawn over the background)."""
    out, start = [], FRACTIONS[0]
    for i, f in enumerate(FRACTIONS[1:], 1):
        box = {"x": start, "y": 0, "w": f, "h": 1} if axis == 0 else {"x": 0, "y": start, "w": 1, "h": f}
        out.append({"name": f"s{i}", "type": "rect", **box, "material": f"m{i}"})
        start = round(start + f, 12)
    return out


def circle(cx, cy, r=RADIUS, name="f"):
    return {"name": name, "type": "circle", "cx": cx, "cy": cy, "r": r, "material": "m1"}


def solve(d):
    return run(Document.from_dict(copy.deepcopy(d)), verbose=False)


def rel(a, b) -> float:
    return float(np.linalg.norm(np.asarray(a) - np.asarray(b)) / np.linalg.norm(b))


def shas(arrays) -> dict:
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in arrays.items()}


# ----------------------------------------------------------------------------- C1, C2

#: what each example's materials are in SI, written here and not read from the run
SI = {"fiber_composite": {"youngs_modulus": {"epoxy": 3e9, "glass": 70e9},
                          "poisson_ratio": {"epoxy": 0.35, "glass": 0.22}},
      "via_sheet": {"thermal_conductivity": {"glass": 1.1, "copper": 390.0}},
      "layer_stack": {"youngs_modulus": {"copper": 120e9, "polymer": 4e9},
                      "poisson_ratio": {"copper": 0.34, "polymer": 0.38}}}


def direct(name, saved, region_names, region_material) -> dict:
    from galerkin.homogenization import homogenize_conductivity, homogenize_elasticity
    from galerkin.mesh import Mesh
    from galerkin.mesh3d import Mesh3D
    nodes = saved["node_coordinates"]
    if "triangles" in saved:
        mesh = Mesh(nodes, saved["triangles"], {}, {}, saved["triangle_regions"], list(region_names))
    else:
        mesh = Mesh3D(nodes, saved["tetrahedra"], {}, regions=saved["tetrahedron_regions"],
                      region_names=list(region_names))
    kwargs = {key: {r: table[region_material[r]] for r in region_names} for key, table in SI[name].items()}
    if name == "fiber_composite":
        kwargs["plane"] = "strain"
    if "thermal_conductivity" in kwargs:
        s = homogenize_conductivity(mesh, **kwargs)
        return {"thermal_conductivity": s.thermal_conductivity, "temperature": s.temperature, "heat_flux": s.heat_flux}
    s = homogenize_elasticity(mesh, **kwargs)
    return {"elasticity_tensor": s.elasticity_tensor, "displacement": s.displacement, "stress": s.stress}


@pytest.mark.parametrize("name", sorted(SI))
def test_c1_c2_run_command_line_and_engine_have_one_sha(name, tmp_path):
    first, again = solve(example(name)), solve(example(name))
    arrays = first.arrays()
    assert shas(arrays) == shas(again.arrays())
    out = tmp_path / "out"
    subprocess.run([sys.executable, "-m", "simcase", "run", str(EXAMPLES / f"homogenization_{name}.json"), "-o",
                    str(out)], check=True, capture_output=True, cwd=ROOT)
    with np.load(out / "fields.npz") as f:
        saved = {k: f[k] for k in f.files if k not in ("result_format", "field_layout", "metadata_json")}
    assert shas(saved) == shas(arrays)
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    table = {r: v["material"] for r, v in summary["regions"].items()}
    engine = direct(name, saved, summary["region_names"], table)
    assert shas(engine) == {k: v for k, v in shas(arrays).items() if k in engine}
    assert len(arrays) == len(engine) + 3                                    # the rest is the mesh
    key = "thermal_conductivity" if "thermal_conductivity" in engine else "elasticity_tensor"
    assert np.array_equal([row["values"] for row in summary[key]], engine[key])


def test_example_files_are_the_examples_python_lists():
    from simcase.examples import EXAMPLES as listed
    for name in SI:
        assert listed[f"homogenization_{name}"] == example(name)


# ----------------------------------------------------------------------------- H1, H5, H6

def check_h6(result):
    s, measures = result.solution, result._measures()
    w = measures / measures.sum()
    c = np.asarray(result.tensor)
    scale = np.abs(c).max()
    assert result.asymmetry() <= 1e-12
    if result.elastic:
        mean = np.einsum("t,itj->ji", w, s.stress)
    else:
        mean = -np.einsum("t,itj->ji", w, s.heat_flux)
    assert np.abs(mean - c).max() <= 1e-10 * scale
    # Voigt-Reuss or Wiener with the meshed fractions
    dim = 2 if hasattr(result.mesh, "triangles") else 3
    mats = result.doc.si["materials"]
    phases = []
    for i, r in enumerate(result.mesh.region_names):
        m = mats[result.region_materials[r]]
        if not result.elastic:
            d = float(m["thermal_conductivity"]) * np.eye(dim)
        elif dim == 3:
            d = ref.isotropic_stiffness_3d(youngs_modulus=m["youngs_modulus"], poisson_ratio=m["poisson_ratio"])
        else:
            d = ref.plane_constitutive(youngs_modulus=m["youngs_modulus"], poisson_ratio=m["poisson_ratio"],
                                       plane=result.doc.si["physics"]["p"]["plane"])
        phases.append((w[result.mesh.regions == i].sum(), d))
    upper = sum(f * d for f, d in phases)
    lower = np.linalg.inv(sum(f * np.linalg.inv(d) for f, d in phases))
    sym = (c + c.T) / 2
    assert np.linalg.eigvalsh(upper - sym).min() >= -1e-12 * scale
    assert np.linalg.eigvalsh(sym - lower).min() >= -1e-12 * scale


@pytest.mark.parametrize("axis", [0, 1])
@pytest.mark.parametrize("plane", ["strain", "stress", None])
def test_h1_layers_are_the_exact_laminate(axis, plane):
    if plane is None:
        r = solve(cell2d(kind.HEAT_2D, layers(axis), heat(K_LAYERS), 0.1))
        exact = ref.laminate_conductivity(thermal_conductivity=K_LAYERS, thickness=FRACTIONS)
        order = [1, 0]
    else:
        r = solve(cell2d(kind.ELASTIC_2D, layers(axis), elastic(E_LAYERS, NU_LAYERS), 0.1, plane=plane))
        exact = ref.laminate_plane_stiffness(youngs_modulus=E_LAYERS, poisson_ratio=NU_LAYERS, thickness=FRACTIONS,
                                             plane=plane)
        order = [1, 0, 2]
    if axis == 1:
        exact = exact[np.ix_(order, order)]
    assert rel(r.tensor, exact) <= 1e-10
    check_h6(r)


def stack3d(kind_, materials) -> dict:
    slabs = [{"name": f"s{i}", "thickness": f, "material": f"m{i}"} for i, f in enumerate(FRACTIONS)]
    return {"openphysics": "0.3", "name": "stack",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1},
                "background": {"material": None},
                "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": slabs}]}}},
            "materials": materials, "physics": {"p": {"type": kind_, "cell": "whole"}},
            "mesh": {"element_size": "0.25 mm"}}


@pytest.mark.parametrize("cell", ["whole", "mirrored_octant"])
@pytest.mark.parametrize("kind_", [kind.ELASTIC_3D, kind.HEAT_3D])
def test_h5_layers_along_z_are_the_exact_laminate(kind_, cell):
    d = stack3d(kind_, elastic(E_LAYERS, NU_LAYERS) if kind_ == kind.ELASTIC_3D else heat(K_LAYERS))
    d["physics"]["p"]["cell"] = cell
    r = solve(d)
    # refsol stacks along x: x -> z, y -> x, z -> y takes [xx, yy, zz, yz, xz, xy] to [zz, xx, yy, xy, yz, xz]
    if kind_ == kind.ELASTIC_3D:
        exact, at = ref.laminate_stiffness_3d(youngs_modulus=E_LAYERS, poisson_ratio=NU_LAYERS,
                                              thickness=FRACTIONS), [2, 0, 1, 5, 3, 4]
    else:
        exact, at = ref.laminate_conductivity_3d(thermal_conductivity=K_LAYERS, thickness=FRACTIONS), [2, 0, 1]
    turned = np.zeros_like(exact)
    turned[np.ix_(at, at)] = exact
    assert rel(r.tensor, turned) <= 1e-10
    size = r.summary()["cell_size"]["values"]
    assert np.allclose(size, 1e-3 if cell == "whole" else 2e-3, rtol=1e-12)
    check_h6(r)


# ----------------------------------------------------------------------------- H2, H3, H4

KM, KI = 1.0, 10.0
RAYLEIGH = ref.rayleigh_square_array_conductivity(thermal_conductivity=(KM, KI), radius=RADIUS, length=1.0)


def heat_error(d) -> tuple:
    r = solve(d)
    check_h6(r)
    return rel(r.tensor, RAYLEIGH * np.eye(2)), np.asarray(r.tensor)


def test_h2_circles_converge_to_rayleighs_solution():
    h = np.array([0.04, 0.02, 0.01])
    errors = [heat_error(cell2d(kind.HEAT_2D, [circle(0.5, 0.5)], heat((KM, KI)), float(v), side=0.5,
                                cell="mirrored_quarter"))[0] for v in h]
    slope = np.polyfit(np.log(h), np.log(errors), 1)[0]
    print("H2 errors", errors, "slope", slope)
    assert errors[0] > errors[1] > errors[2]
    assert errors[2] <= 1e-3
    assert 1.6 <= slope <= 2.4


def test_h3_the_origin_of_the_cell_does_not_matter():
    # the registration named no size; at h/L = 0.02, tried first, the shifted cell's sides do not pair up and the run
    # is refused (post hoc: 0.04, where both cells pair)
    e1, a = heat_error(cell2d(kind.HEAT_2D, [circle(0.5, 0.5)], heat((KM, KI)), 0.04))
    corners = [circle(x, y, name=f"f{x}{y}") for x in (0, 1) for y in (0, 1)]
    e2, b = heat_error(cell2d(kind.HEAT_2D, corners, heat((KM, KI)), 0.04))
    print("H3 errors", e1, e2, "difference", rel(a, b))
    assert np.linalg.norm(a - b) / np.linalg.norm(RAYLEIGH * np.eye(2)) <= e1 + e2 + 1e-12


@pytest.mark.parametrize("plane", ["strain", "stress"])
def test_h4_equal_shear_moduli_give_hills_stiffness(plane):
    mu, lam = 1e9, np.array([1e9, 10e9])
    e, nu = [float(v) for v in mu * (3 * lam + 2 * mu) / (lam + mu)], [float(v) for v in lam / (2 * (lam + mu))]
    r = solve(cell2d(kind.ELASTIC_2D, [circle(0.5, 0.5)], elastic(e, nu), 0.01, side=0.5, cell="mirrored_quarter",
                     plane=plane))
    exact = ref.equal_shear_plane_stiffness(youngs_modulus=e, poisson_ratio=nu, radius=RADIUS, length=1.0, plane=plane)
    c = np.asarray(r.tensor)
    dev = [abs((c[0, 0] - c[0, 1]) / (exact[0, 0] - exact[0, 1]) - 1), abs((c[1, 1] - c[0, 1]) / (2 * mu) - 1),
           abs(c[2, 2] / mu - 1)]
    bulk = abs((c[0, 0] + c[0, 1]) / (exact[0, 0] + exact[0, 1]) - 1)
    print("H4", plane, "deviatoric", dev, "bulk", bulk)
    assert max(dev) <= 1e-10
    assert bulk <= 1e-3
    check_h6(r)


# ----------------------------------------------------------------- the summary's labels, a far cell (after a review)

LABELS = {
    "fiber_composite": (["xx", "yy", "xy"], "mirrored_quarter", {
        "elasticity_tensor": ("Pa", "cell", ["xx", "yy", "xy"]),
        "displacement": ("m", "unit_strains_nodes", ["x", "y"]),
        "stress": ("Pa", "unit_strains_triangles", ["xx", "yy", "xy"])}),
    "via_sheet": (["x", "y"], "whole", {
        "thermal_conductivity": ("W/(m K)", "cell", ["x", "y"]),
        "temperature": ("K", "unit_gradients_nodes", None),
        "heat_flux": ("W/m^2", "unit_gradients_triangles", ["x", "y"])}),
    "layer_stack": (["xx", "yy", "zz", "yz", "xz", "xy"], "whole", {
        "elasticity_tensor": ("Pa", "cell", ["xx", "yy", "zz", "yz", "xz", "xy"]),
        "displacement": ("m", "unit_strains_nodes", ["x", "y", "z"]),
        "stress": ("Pa", "unit_strains_tetrahedra", ["xx", "yy", "zz", "yz", "xz", "xy"])}),
}


@pytest.mark.parametrize("name", LABELS)
def test_the_summary_names_the_components_the_cell_and_the_units(name):
    order, cell, fields = LABELS[name]
    s = solve(example(name)).summary()
    assert (s["component_order"], s["cell"]) == (order, cell)
    for key, (unit, location, components) in fields.items():
        assert s["field_units"][key] == unit, key
        assert s["field_locations"][key] == location, key
        assert s["field_components"].get(key) == components, key


def test_the_labels_are_the_components_the_numbers_belong_to():
    """Layers along x: the soft direction is x, and the shear stiffnesses that contain it are the series ones."""
    s = solve(cell2d(kind.HEAT_2D, layers(0), heat(K_LAYERS), 0.1)).summary()
    k = {c: s["thermal_conductivity"][i]["values"][i] for i, c in enumerate(s["component_order"])}
    series, parallel = 1 / sum(f / v for f, v in zip(FRACTIONS, K_LAYERS)), sum(f * v for f, v in
                                                                               zip(FRACTIONS, K_LAYERS))
    assert k == {"x": pytest.approx(series, rel=1e-10), "y": pytest.approx(parallel, rel=1e-10)}
    s = solve(stack3d(kind.ELASTIC_3D, elastic(E_LAYERS, NU_LAYERS))).summary()                    # along z
    c = {n: s["elasticity_tensor"][i]["values"][i] for i, n in enumerate(s["component_order"])}
    mu = [e / (2 * (1 + nu)) for e, nu in zip(E_LAYERS, NU_LAYERS)]
    series, parallel = 1 / sum(f / v for f, v in zip(FRACTIONS, mu)), sum(f * v for f, v in zip(FRACTIONS, mu))
    assert (c["yz"], c["xz"], c["xy"]) == (pytest.approx(series, rel=1e-10), pytest.approx(series, rel=1e-10),
                                           pytest.approx(parallel, rel=1e-10))


def test_region_fractions_are_areas_not_triangle_counts():
    half = {"name": "s1", "type": "rect", "x": 0, "y": 0, "w": 0.25, "h": 0.5, "material": "m1",
            "element_size": "0.03 mm"}
    regions = solve(cell2d(kind.HEAT_2D, [half], heat(K_LAYERS[:2]), 0.1, side=0.5, cell="mirrored_quarter")).summary()[
        "regions"]
    count = {r: v["triangles"] for r, v in regions.items()}
    assert count["s1"] / sum(count.values()) > 0.6                               # the finer region has more triangles
    assert regions["s1"]["fraction"] == pytest.approx(0.5, rel=1e-12)
    assert regions["s1"]["area"]["value"] == pytest.approx(0.5e-6, rel=1e-12)


def test_a_document_drawn_far_from_the_origin():
    """The via sheet drawn 100 mm away (1,000 cells): its tensor is that of its own mesh moved back to the origin. The
    drawing at the origin is not compared: the mesher gives it a slightly different mesh (4e-6 in the tensor)."""
    from galerkin.homogenization import homogenize_conductivity
    from galerkin.mesh import Mesh
    d = example("via_sheet")
    c = d["geometry"]["components"]["cell"]
    c["domain"] = {"xmin": 100000, "xmax": 100100, "ymin": -100000, "ymax": -99900}
    c["features"][0].update(cx=100050, cy=-99950)
    r = solve(d)
    m = r.mesh
    k = {n: SI["via_sheet"]["thermal_conductivity"][r.region_materials[n]] for n in m.region_names}
    back = homogenize_conductivity(Mesh(m.nodes - [0.1, -0.1], m.triangles, {}, {}, m.regions, m.region_names),
                                   thermal_conductivity=k)
    print("moved document", rel(r.tensor, back.thermal_conductivity))
    assert rel(r.tensor, back.thermal_conductivity) <= 1e-9


# ----------------------------------------------------------------------------- C3

def _set(d, path, value):
    at = d
    for key in path[:-1]:
        at = at[key]
    if value is KeyError:
        del at[path[-1]]
    else:
        at[path[-1]] = value
    return d


BASE = {"e2": lambda: cell2d(kind.ELASTIC_2D, [circle(0.5, 0.5)], elastic((3e9, 70e9), (0.35, 0.22)), 0.1,
                             plane="strain"),
        "h2": lambda: cell2d(kind.HEAT_2D, [circle(0.5, 0.5)], heat((1.0, 10.0)), 0.1),
        "e3": lambda: stack3d(kind.ELASTIC_3D, elastic(E_LAYERS, NU_LAYERS)),
        "h3": lambda: stack3d(kind.HEAT_3D, heat(K_LAYERS))}
P, C = ("physics", "p"), ("geometry", "components", "c")
TABLE = {"model": "temperature_table", "temperature": {"unit": "K", "values": [300, 400]},
         "values": {"unit": "W/(m K)", "values": [1, 2]}}
REFUSALS = {
    "no cell": ("e2", (*P, "cell"), KeyError, "E-KEY-MISSING", "physics.p.cell"),
    "octant in 2d": ("h2", (*P, "cell"), "mirrored_octant", "E-CONTRACT", "physics.p.cell"),
    "quarter in 3d": ("e3", (*P, "cell"), "mirrored_quarter", "E-CONTRACT", "physics.p.cell"),
    "no plane": ("e2", (*P, "plane"), KeyError, "E-KEY-MISSING", "physics.p.plane"),
    "plane in 3d": ("e3", (*P, "plane"), "strain", "E-CONTRACT", "physics.p.plane"),
    "plane in heat": ("h2", (*P, "plane"), "strain", "E-CONTRACT", "physics.p.plane"),
    "support": ("e3", (*P, "supports"), {"left": "fixed"}, "E-CONTRACT", "physics.p.supports"),
    "displacement": ("e2", (*P, "prescribed_displacement"), {"left": {"x": "0 m"}}, "E-CONTRACT",
                     "physics.p.prescribed_displacement"),
    "traction": ("e2", (*P, "traction"), {"left": ["1 Pa", "0 Pa"]}, "E-CONTRACT", "physics.p.traction"),
    "temperature": ("h2", (*P, "prescribed_temperature"), {"left": "300 K"}, "E-CONTRACT",
                    "physics.p.prescribed_temperature"),
    "constant on the entry": ("h2", (*P, "thermal_conductivity"), "1 W/(m K)", "E-CONTRACT",
                              "physics.p.thermal_conductivity"),
    "missing constant": ("e2", ("materials", "m1", "poisson_ratio"), KeyError, "E-PROPERTY-MISSING",
                         "materials.m1.poisson_ratio"),
    "missing constant 3d": ("h3", ("materials", "m2"), {"poisson_ratio": 0.3}, "E-PROPERTY-MISSING",
                            "materials.m2.thermal_conductivity"),
    "conductivity table": ("h2", ("materials", "m1", "thermal_conductivity"), TABLE, "E-CONTRACT",
                           "materials.m1.thermal_conductivity"),
    "a void": ("e2", (*C, "features", 0, "material"), None, "E-CONTRACT", "geometry.components.c.features"),
    "an unfilled cell": ("e3", (*C, "domain", "zmax"), 1.5, "E-DOMAIN", "geometry.components.c"),
    "no element size": ("e2", ("mesh", "element_size"), KeyError, "E-KEY-MISSING", "mesh.element_size"),
    "no element size 3d": ("e3", ("mesh", "element_size"), KeyError, "E-KEY-MISSING", "mesh.element_size"),
    "too many unknowns": ("e3", ("mesh", "element_size"), "0.03 mm", "E-MESH-COUNT", "mesh.element_size"),
    "2d component for a 3d type": ("e2", (*P, "type"), kind.HEAT_3D, "E-CONTRACT",
                                   "geometry.components.c.dimension"),
    "plots": ("e2", ("results",), {"plots": True}, "E-CONTRACT", "results.plots"),
    "format 0.2": ("e2", ("openphysics",), "0.2", None, None),
}


@pytest.mark.parametrize("name", REFUSALS)
def test_c3_refusals_come_before_any_solve(name, monkeypatch):
    import galerkin.homogenization as engine

    def solved(*_a, **_k):
        raise AssertionError("the engine was called")
    monkeypatch.setattr(engine, "homogenize_elasticity", solved)
    monkeypatch.setattr(engine, "homogenize_conductivity", solved)
    base, path, value, code, where = REFUSALS[name]
    with pytest.raises((DocumentError, ValueError)) as caught:
        solve(_set(BASE[base](), path, value))
    if code is not None:
        assert (caught.value.code, caught.value.path) == (code, where), str(caught.value)


def test_c3_study_sweep_is_refused():
    d = BASE["e2"]()
    d["study"] = {"type": "sweep", "parameter": "x", "values": [1, 2]}
    with pytest.raises((DocumentError, ValueError)):
        solve(d)


def test_unpaired_nodes_refusal_names_the_mirrored_quarter(monkeypatch):
    """Until the mesher could pair the sides (test_periodic_cells.py), one corner circle drawn as a whole cell was
    refused. The refusal is left for a cell that the mesher cannot mesh with paired sides either."""
    import galerkin.homogenization as engine
    import meshine
    generate = meshine.generate

    def no_pairs(*args, periodic=None, **kwargs):
        if periodic is not None:
            raise meshine.MeshingError("refinement did not converge in 80 rounds")
        return generate(*args, **kwargs)
    monkeypatch.setattr(meshine, "generate", no_pairs)
    monkeypatch.setattr(engine, "homogenize_conductivity", lambda *_a, **_k: pytest.fail("the engine was called"))
    d = _set(BASE["h2"](), (*C, "features"), [circle(1, 1)])
    with pytest.raises(DocumentError, match=r"unpaired nodes .*\"mirrored_quarter\".*paired could not be made either: "
                                            "refinement did not converge") as caught:
        solve(d)
    assert (caught.value.code, caught.value.path) == ("E-CONTRACT", "physics.p.cell")


def test_a_sphere_cell_is_refused_whole_and_solved_mirrored():
    """Not registered (added after the first 3d meshes were seen): a meshloom cell with a sphere does not pair up as it
    is; reflected, the same drawing is 2 x 2 x 2 cells of the same lattice. With equal shear moduli every shear
    stiffness is mu exactly, whatever the geometry (Hill)."""
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    mu, lam = 1e9, np.array([1e9, 10e9])
    d = stack3d(kind.ELASTIC_3D, elastic([float(v) for v in mu * (3 * lam + 2 * mu) / (lam + mu)],
                                         [float(v) for v in lam / (2 * (lam + mu))]))
    c = d["geometry"]["components"]["c"]
    c["background"] = {"material": "m0"}
    c["features"] = [{"name": "ball", "type": "sphere", "cx": 0.5, "cy": 0.5, "cz": 0.5, "r": 0.3, "material": "m1"}]
    d["mesh"]["element_size"] = "0.2 mm"
    with pytest.raises(DocumentError, match="unpaired nodes") as caught:
        solve(d)
    assert caught.value.path == "physics.p.cell"
    d["physics"]["p"]["cell"] = "mirrored_octant"
    r = solve(d)
    s = np.asarray(r.tensor)
    assert np.abs(np.diag(s)[3:] / mu - 1).max() <= 1e-10
    assert max(abs((s[i, i] - s[i, j]) / (2 * mu) - 1) for i in range(3) for j in range(3) if i != j) <= 1e-10
    check_h6(r)


def test_unpaired_boundary_triangles_are_counted():
    """Both diagonals of a unit cube's opposite faces: the nodes pair up, the triangles do not."""
    from galerkin.homogenization import periodic_node_map
    from galerkin.mesh3d import Mesh3D, box_mesh
    assert kind.unpaired_triangles(box_mesh(1.0, 1.0, 1.0, 1, 1, 1)) == [0, 0, 0]      # the Kuhn cube matches
    # five tetrahedra: opposite faces of a cube carry opposite diagonals
    v = np.array([[x, y, z] for z in (0, 1) for y in (0, 1) for x in (0, 1)], dtype=float)
    five = np.array([[0, 1, 2, 4], [3, 2, 1, 7], [5, 4, 7, 1], [6, 7, 4, 2], [1, 2, 4, 7]])
    vol = np.einsum("ij,ij->i", np.cross(v[five[:, 1]] - v[five[:, 0]], v[five[:, 2]] - v[five[:, 0]]),
                    v[five[:, 3]] - v[five[:, 0]])
    five[vol < 0] = five[vol < 0][:, [1, 0, 2, 3]]
    cube = Mesh3D(v, five, {}, regions=np.zeros(5, dtype=int), region_names=["a"])
    periodic_node_map(cube)                                                # does not raise
    assert kind.unpaired_triangles(cube) == [4, 4, 4]
    d = stack3d(kind.HEAT_3D, heat(K_LAYERS))
    d["geometry"]["components"]["c"]["length_unit"] = "m"                  # the same unit cube
    doc = Document.from_dict(d)
    doc.validate()
    with pytest.raises(DocumentError, match="12 boundary triangles do not") as caught:
        kind.cell_mesh(doc, cube)
    assert (caught.value.code, caught.value.path) == ("E-CONTRACT", "physics.p.cell")
