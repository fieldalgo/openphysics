# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""flow.mhd_duct2d and flow.mhd2d: refusals, summaries and the registered checks D1 to D15 through documents."""
import copy
import importlib
import json
import os
import re
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

import simcase
from galerkin.mhd import solve_mhd_flow
from galerkin.mhd_duct import solve_mhd_duct
from refsol.mhd_duct import hartmann_channel, mhd_duct, mhd_duct_with_thick_walls
from simcase import Document, examples, mhd2d
from simcase.diagnostics import DocumentError

ROOT = Path(__file__).resolve().parents[2]
MU, SIGMA, RHO = 4.5e-4, 3e6, 500.0
UNIT_FIELD = np.sqrt(MU/SIGMA)                     # T m: the field that makes the Hartmann number 1 on a length of 1 m

HUNT, THICK, BRAKE, PUMP = (examples.EXAMPLES[n] for n in (
    "mhd_duct_lithium_hunt", "mhd_duct_thick_walls", "mhd_channel_brake2d", "mhd_pump2d"))
FLOW, LITHIUM = "physics.flow.", "materials.lithium."


def changed(tree, changes):
    """A copy of ``tree`` with each dotted path of ``changes`` set (None deletes the key)."""
    out = copy.deepcopy(tree)
    for path, value in changes.items():
        *parents, last = path.split(".")
        node = out
        for key in parents:
            node = node.setdefault(key, {})
        if value is None:
            del node[last]
        else:
            node[last] = value
    return out


# -- D8: refusals -------------------------------------------------------------------------------------------------

REFUSED = [
    (HUNT, {FLOW+"pressure_gradient": "1 Pa/m"}, "E-CONTRACT", FLOW+"volumetric_flow_rate"),
    (HUNT, {FLOW+"volumetric_flow_rate": None}, "E-KEY-MISSING", FLOW+"pressure_gradient"),
    (HUNT, {FLOW+"magnetic_flux_density": ["0 T", "0 T", "1 T"]}, "E-VALUE-FORM", FLOW+"magnetic_flux_density"),
    (HUNT, {FLOW+"floating_electrodes": [["top"]]}, "E-CONTRACT", FLOW+"floating_electrodes[0][0]"),
    (HUNT, {FLOW+"floating_electrodes": [[]]}, "E-CONTRACT", FLOW+"floating_electrodes[0]"),
    (HUNT, {FLOW+"wall_sheet_conductance": {"lid": "1 S"}}, "E-SELECTION-UNKNOWN", FLOW+"wall_sheet_conductance.lid"),
    (HUNT, {FLOW+"wall_sheet_conductance": {"top": "-1 S"}}, "E-DOMAIN", FLOW+"wall_sheet_conductance.top"),
    (HUNT, {FLOW+"velocity_symmetry": ["top"]}, "E-CONTRACT", FLOW+"velocity_symmetry[0]"),
    (HUNT, {FLOW+"solid_regions": ["shell"]}, "E-SELECTION-UNKNOWN", FLOW+"solid_regions[0]"),
    (HUNT, {FLOW+"solid_regions": ["background"]}, "E-CONTRACT", FLOW+"solid_regions"),
    (HUNT, {LITHIUM+"electrical_conductivity": None}, "E-PROPERTY-MISSING", LITHIUM+"electrical_conductivity"),
    (THICK, {FLOW+"solid_regions": ["lower_wall"]}, "E-PROPERTY-MISSING", "materials.wall_metal.dynamic_viscosity"),
    (THICK, {"materials.wall_metal.dynamic_viscosity": "1 Pa s"}, "E-CONTRACT",
     "materials.wall_metal.dynamic_viscosity"),
    (THICK, {FLOW+"velocity_symmetry": ["bottom"]}, "E-CONTRACT", FLOW+"velocity_symmetry[0]"),
    (BRAKE, {FLOW+"inertia": None}, "E-KEY-MISSING", FLOW+"inertia"),
    (BRAKE, {FLOW+"inertia": False}, "E-CONTRACT", LITHIUM+"mass_density"),
    (BRAKE, {LITHIUM+"mass_density": None}, "E-PROPERTY-MISSING", LITHIUM+"mass_density"),
    (BRAKE, {FLOW+"magnetic_flux_density": ["0 T", "1 T", "1 T"]}, "E-CONTRACT", FLOW+"magnetic_flux_density"),
    (BRAKE, {FLOW+"floating_electrodes": [["top"]]}, "E-CONTRACT", FLOW+"floating_electrodes"),
    (BRAKE, {FLOW+"traction.top": ["0 Pa", "0 Pa"]}, "E-CONTRACT", FLOW+"traction.top"),
    (PUMP, {FLOW+"spanwise_electric_field": "1 V/m"}, "E-CONTRACT", FLOW+"spanwise_electric_field"),
]


@pytest.mark.parametrize("tree, changes, code, path", REFUSED, ids=[f"{c}-{p}-{i}" for i, (_t, _c, c, p) in
                                                                   enumerate(REFUSED)])
def test_d8_refusals_name_their_code_and_path_before_the_solve(tree, changes, code, path):
    with pytest.raises(DocumentError) as error:
        mhd2d.mhd2d_mesh(changed(tree, changes))
    errors = [(d.code, d.path) for d in error.value.diagnostics if d.severity == "error"]
    assert (code, path) in errors


def test_a_symmetry_side_may_run_through_liquid_and_wall():
    mesh, _materials = mhd2d.mhd2d_mesh(changed(THICK, {FLOW+"velocity_symmetry": ["left"]}))
    assert "left" in mesh.boundary_edges


@pytest.mark.parametrize("tree", [HUNT, THICK, BRAKE, PUMP])
def test_the_summary_names_the_field_and_the_walls(tree):
    text = mhd2d.summary_text(Document.from_dict(copy.deepcopy(tree)))
    assert tree["physics"]["flow"]["type"] in text and "not changed by the currents" in text
    for name in tree["physics"]["flow"].get("solid_regions", []):
        assert name in text


def test_the_control_for_an_interface_grades_the_mesh_there():
    bare = changed(THICK, {"mesh.controls": None})
    entry = mhd2d.layer_control(Document.from_dict(bare), "hartmann", mhd2d.INTERFACE+"lower_wall", 2.4e-3)
    assert entry["select"] == {"between": ["lower_wall", "background"]} and entry["near"] == "1.2 mm"
    graded, _ = mhd2d.mhd2d_mesh(changed(bare, {"mesh.controls": [entry]}))
    assert len(graded.triangles) > 1.2*len(mhd2d.mhd2d_mesh(bare)[0].triangles)


# -- the solved gates ---------------------------------------------------------------------------------------------

def run(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


@pytest.fixture(scope="module")
def solved():
    return {name: run(examples.EXAMPLES[name]) for name in (
        "mhd_duct_lithium_hunt", "mhd_duct_thick_walls", "mhd_channel_brake2d", "mhd_pump2d")}


def grade(select, near, far, distance):
    return {"select": select, "near": near, "far": far, "refinement_distance": distance}


INSULATED = changed(THICK, {                       # the liquid of the thick-wall example alone, Ha 20
    "geometry.components.duct.features": None, "geometry.components.duct.domain": {
        "xmin": -50, "xmax": 50, "ymin": -50, "ymax": 50},
    "materials.wall_metal": None, FLOW+"solid_regions": None, "mesh.controls": [
        *(grade(side, "1.2 mm", "5 mm", "12 mm") for side in ("bottom", "top")),
        *(grade(side, "2.5 mm", "5 mm", "8 mm") for side in ("left", "right"))]})
TWO_LIQUIDS = changed(PUMP, {
    "geometry.components.channel.features": [
        {"name": "layer", "type": "rect", "x": 0, "y": -10, "w": 80, "h": 6, "material": "heavy"}],
    "materials.heavy": {"dynamic_viscosity": "9e-4 Pa s", "electrical_conductivity": "1e6 S/m",
                        "source": "document value"}})


def same(result, engine, names):
    for name in names:
        assert np.array_equal(getattr(result.solved, name), getattr(engine, name)), name


def test_d1_the_ducts_equal_hand_written_engine_calls(solved):
    hunt = solved["mhd_duct_lithium_hunt"]
    # by region, as the document: the engine's mean of a single number differs in the last digits
    engine = solve_mhd_duct(hunt.mesh, dynamic_viscosity={"background": MU}, mass_density=RHO,
                            electrical_conductivity={"background": SIGMA},
                            magnetic_flux_density=(0.0, 0.024495), volumetric_flow_rate=5e-5,
                            wall_sheet_conductance={"bottom": 7500.0, "top": 7500.0})
    names = ("axial_velocity", "electric_potential", "current_density", "wall_sheet_current_density")
    same(hunt, engine, names)
    summary = hunt.summary()
    assert summary["pressure_gradient"]["value"] == engine.pressure_gradient
    assert np.array_equal(hunt.arrays()["electric_potential"], engine.electric_potential)
    assert summary["reynolds_number"] == engine.reynolds_number()
    thick = solved["mhd_duct_thick_walls"]
    engine = solve_mhd_duct(thick.mesh, dynamic_viscosity={"background": MU}, mass_density=RHO,
                            electrical_conductivity={"background": SIGMA, "lower_wall": 1.5e6, "upper_wall": 1.5e6},
                            magnetic_flux_density=(0.0, 0.004899), pressure_gradient=0.01,
                            solid_regions=("lower_wall", "upper_wall"))
    same(thick, engine, names)


def test_d1_the_plane_flows_equal_hand_written_engine_calls(solved):
    names = ("velocity", "pressure", "current_density", "electric_potential")
    brake = solved["mhd_channel_brake2d"]

    def wall(x, y):                                                      # the inlet, written first, keeps the corners
        return np.stack([np.where(x == 0, 0.009, 0.0), 0*y], axis=-1)
    engine = solve_mhd_flow(brake.mesh, mass_density=RHO, dynamic_viscosity=MU, electrical_conductivity=SIGMA,
                            magnetic_flux_density=(0.0, 0.024495, 0.0), traction={"right": (0.0, 0.0)},
                            prescribed_velocity={"left": (0.009, 0.0), "bottom": wall, "top": wall})
    same(brake, engine, names)
    assert brake.summary()["spanwise_electric_field"]["value"] == engine.spanwise_electric_field
    two = run(TWO_LIQUIDS)
    engine = solve_mhd_flow(two.mesh, mass_density=0.0, dynamic_viscosity={"background": MU, "layer": 9e-4},
                            electrical_conductivity={"background": SIGMA, "layer": 1e6},
                            magnetic_flux_density=(0.0, 0.0, 0.02),
                            traction={"left": (0.0, 0.0), "right": (-0.02, 0.0)},
                            prescribed_velocity={"bottom": (0.0, 0.0), "top": (0.0, 0.0)},
                            prescribed_electric_potential={"bottom": 1e-5, "top": 0.0})
    same(two, engine, names)
    assert two.summary()["reaction_current_per_depth"]["bottom"]["value"] == engine.reaction_current_per_depth["bottom"]
    assert two.solved.reaction_current_per_depth["bottom"] > 0           # from the higher potential into the liquid


def at(result, points, values):
    """A quadratic field at the ``points`` of the section."""
    mesh = result.mesh
    corner = mesh.nodes[mesh.triangles]
    inverse = np.linalg.inv(np.swapaxes(corner[:, 1:]-corner[:, :1], 1, 2))
    place = {tuple(e): len(mesh.nodes)+k for k, e in enumerate(np.sort(result.solved.edges, axis=1).tolist())}
    out = []
    for point in points:
        local = np.einsum("tij,tj->ti", inverse, point-corner[:, 0])
        bary = np.column_stack([1-local.sum(axis=1), local])
        k = int(np.argmax(bary.min(axis=1)))
        b, t = bary[k], mesh.triangles[k].tolist()
        out.append(sum(b[i]*(2*b[i]-1)*values[t[i]] for i in range(3)) + sum(
            4*b[i]*b[j]*values[place[tuple(sorted((t[i], t[j])))]] for i, j in ((0, 1), (1, 2), (2, 0))))
    return np.array(out)


LIQUID = dict(length=(0.1, 0.1), dynamic_viscosity=MU, electrical_conductivity=SIGMA, pressure_gradient=1.0)


def test_d2_the_hunt_duct_against_the_series(solved):
    hunt, line = solved["mhd_duct_lithium_hunt"], np.linspace(-0.0499, 0.0499, 101)
    points = np.concatenate([np.column_stack([line, 0*line]), np.column_stack([0*line, line])])
    exact = mhd_duct(points, magnetic_flux_density=0.024495, wall_sheet_conductance=(7500.0, 0.0), **LIQUID)
    gradient = hunt.solved.pressure_gradient
    assert abs(5e-5/gradient/exact.volumetric_flow_rate-1) <= 1e-3
    error = np.abs(at(hunt, points, hunt.solved.axial_velocity)-gradient*exact.axial_velocity).max()
    assert error <= 5e-3*gradient*exact.axial_velocity.max()


def test_d3_the_insulating_duct_and_a_given_flow_rate():
    given = run(changed(INSULATED, {FLOW+"pressure_gradient": None, FLOW+"volumetric_flow_rate": "1e-5 m^3/s"}))
    exact = mhd_duct([(0.0, 0.0)], magnetic_flux_density=0.004899, wall_sheet_conductance=(0.0, 0.0), **LIQUID)
    assert given.solved.pressure_gradient == pytest.approx(1e-5/exact.volumetric_flow_rate, rel=1e-3)


def test_d4_the_thick_walls_against_the_exact_series(solved):
    exact = mhd_duct_with_thick_walls([(0.0, 0.0)], thickness=0.01, magnetic_flux_density=0.004899, **{
        **LIQUID, "electrical_conductivity": (SIGMA, 1.5e6), "pressure_gradient": 0.01})
    flow = solved["mhd_duct_thick_walls"].solved.volumetric_flow_rate
    assert flow == pytest.approx(exact.volumetric_flow_rate, rel=1e-3)


def channel_ends(result):
    """The pressure gradient of the downstream half, from the nodes in the middle of the channel."""
    nodes = np.asarray(result.mesh.nodes)
    pick = (nodes[:, 0] >= 0.04) & (np.abs(nodes[:, 1]) <= 0.005)
    return -np.polyfit(nodes[pick, 0], result.solved.pressure[pick], 1)[0]


SLOW_BRAKE = changed(BRAKE, {FLOW+"inertia": False, LITHIUM+"mass_density": None})


def test_d5_the_channel_against_hartmanns_flow():
    result = run(SLOW_BRAKE)
    exact = hartmann_channel(position=[0.0], length=0.02, dynamic_viscosity=MU, electrical_conductivity=SIGMA,
                             magnetic_flux_density=0.024495, pressure_gradient=1.0, wall_sheet_conductance=0.0)
    y = np.polynomial.legendre.leggauss(80)
    mean = hartmann_channel(position=0.01*y[0], length=0.02, dynamic_viscosity=MU, electrical_conductivity=SIGMA,
                            magnetic_flux_density=0.024495, pressure_gradient=1.0,
                            wall_sheet_conductance=0.0).axial_velocity@y[1]/2
    assert exact.axial_velocity[0] > mean
    assert channel_ends(result) == pytest.approx(0.009/mean, rel=1e-2)
    assert result.solved.spanwise_electric_field == pytest.approx(-0.009*0.024495, rel=1e-2)


@pytest.mark.parametrize("inertia, kind", [(True, "flow.navier_stokes2d"), (False, "flow.stokes2d")])
def test_d6_without_a_field_it_is_the_ordinary_flow(inertia, kind):
    here = changed(BRAKE if inertia else SLOW_BRAKE, {
        FLOW+"magnetic_flux_density": ["0 T", "0 T", "0 T"], "mesh": {"element_size": "3 mm"}})
    there = changed(here, {FLOW+"magnetic_flux_density": None, FLOW+"inertia": None, FLOW+"type": kind,
                           LITHIUM+"electrical_conductivity": None})
    ours, theirs = run(here).arrays(), run(there).arrays()
    for name in ("velocity", "pressure"):
        assert np.abs(ours[name]-theirs[name]).max() <= 1e-9*np.abs(theirs[name]).max()


def test_d7_units_do_not_matter(solved):
    other = run(changed(THICK, {
        FLOW+"magnetic_flux_density": ["0 mT", "0.004899 T"],
        "materials.wall_metal.electrical_conductivity": "1.5e4 S/cm", LITHIUM+"electrical_conductivity": "3e4 S/cm",
        LITHIUM+"mass_density": "0.5 g/cm^3", "mesh.element_size": "0.5 cm"}))
    one = solved["mhd_duct_thick_walls"]
    assert np.array_equal(one.mesh.nodes, other.mesh.nodes)
    assert np.abs(one.solved.axial_velocity-other.solved.axial_velocity).max() <= 1e-12*one.solved.axial_velocity.max()


def warned(result):
    return {d.code: d.message for d in result.doc.diagnostics if d.code.startswith("W-MHD")}


def pasted(tree):
    """The document with every control that its layer warnings write out."""
    found = [d.message for d in run(tree).doc.diagnostics if d.code in mhd2d.LAYER_CODES.values()]
    controls = [json.loads(re.search(r"add to mesh.controls: (.*)$", m).group(1)) for m in found]
    return found, changed(tree, {"mesh.controls": controls})


@pytest.mark.parametrize("tree", [
    changed(HUNT, {"mesh.controls": None}), changed(THICK, {"mesh": {"element_size": "16 mm"}}),
    changed(SLOW_BRAKE, {"mesh.controls": None, "mesh.element_size": "3 mm"})])
def test_d9_the_control_in_the_warning_silences_it(tree):
    found, better = pasted(tree)
    assert found
    assert warned(run(better)) == {}


def test_the_velocity_recovery_share_of_known_fields():
    """0 for a quadratic velocity. For u = x^4 on equal cells of size h the slopes of neighbours differ by h^3, so it falls as h^6."""
    from galerkin.mesh import rectangle_mesh

    def share(cells, velocity):
        mesh = rectangle_mesh(1.0, 1.0, cells, cells)
        edges = np.unique(np.sort(np.concatenate([mesh.triangles[:, k] for k in ([0, 1], [1, 2], [2, 0])]), axis=1), axis=0)
        points = np.concatenate([mesh.nodes, mesh.nodes[edges].mean(axis=1)])
        everywhere = np.ones(len(mesh.triangles), dtype=bool)
        shuffled = np.random.default_rng(1).permutation(len(edges))               # the order of the edges is the caller's
        points[len(mesh.nodes):] = points[len(mesh.nodes):][shuffled]
        return mhd2d.velocity_recovery_share(mesh, edges[shuffled][:, ::-1], velocity(*points.T), everywhere)
    assert share(4, lambda x, y: 3*x**2-x*y+2*y) < 1e-28
    assert share(4, lambda x, y: np.stack([x*y, y**2], axis=1)) < 1e-28
    assert share(4, lambda x, y: 0*x) == 0.0
    coarse, fine = share(16, lambda x, y: x**4), share(32, lambda x, y: x**4)
    assert 50 < coarse/fine < 80


def test_a_layer_with_few_cells_is_told_only_where_the_velocity_is_coarse():
    """THICK has a third of a cell across its Hartmann layers at 8 mm, and yet a flow rate within 1 %; at 16 mm it is 4 % off."""
    fine = run(THICK).solved
    for size, told, off in (("8 mm", False, (0.0, 0.01)), ("16 mm", True, (0.03, 0.05))):
        result = run(changed(THICK, {"mesh": {"element_size": size}}))
        assert min(result.solved.hartmann_layer_cells.values()) < 0.5
        assert off[0] < abs(result.solved.volumetric_flow_rate/fine.volumetric_flow_rate-1) < off[1]
        share = result.summary()["velocity_recovery_share"]
        assert (share > mhd2d.RECOVERY_LIMIT) is told
        assert ("W-MHD-HARTMANN-LAYER" in warned(result)) is told


def test_d10_a_saved_result_loads_and_repeats(tmp_path, solved):
    result = solved["mhd_duct_thick_walls"]
    out = result.save(tmp_path/"first")
    with np.load(out/"fields.npz") as fields:
        for name, array in result.arrays().items():
            assert np.array_equal(fields[name], array)
    with pytest.raises(FileExistsError, match="fresh output directory"):
        result.save(tmp_path/"first")
    run(THICK).save(tmp_path/"second")
    code = ("import sys, simcase; from simcase import Document, examples; simcase.run(Document.from_dict("
            "examples.EXAMPLES['mhd_duct_thick_walls']), verbose=False).save(sys.argv[1])")
    subprocess.run([sys.executable, "-c", code, str(tmp_path/"third")], cwd=ROOT, env=dict(os.environ), check=True)

    def read(name):
        summary = json.loads((tmp_path/name/"summary.json").read_text(encoding="utf-8"))
        return {k: v for k, v in summary.items() if "timing" not in k}
    first = read("first")
    assert {k: v for k, v in read("second").items() if v != first[k]} == {}
    assert {k: v for k, v in read("third").items() if v != first[k]} == {}
    with np.load(tmp_path/"third"/"fields.npz") as fields:
        assert all(np.array_equal(fields[name], array) for name, array in result.arrays().items())


def test_d11_the_power_balance_of_every_example(solved):
    for name, result in solved.items():
        assert result.power_imbalance() <= 1e-8 and result.summary()["relative_power_imbalance"] <= 1e-8, name
        assert warned(result) == {}, name


@pytest.mark.parametrize("ha, limit", [(0.0, 2000.0), (4.0, 2000.0), (40.0, 8000.0)])
def test_d13_the_caution_about_turbulence(ha, limit):
    def codes(reynolds):
        field = float(ha*UNIT_FIELD/0.1)                                      # on the hydraulic diameter, 0.1 m
        flow = reynolds*MU/(RHO*0.1)*0.01
        return warned(run(changed(INSULATED, {
            FLOW+"pressure_gradient": None, FLOW+"volumetric_flow_rate": f"{flow!r} m^3/s",
            FLOW+"magnetic_flux_density": ["0 T", f"{field!r} T"], "mesh": {"element_size": "10 mm"}})))
    assert mhd2d.TURBULENT not in codes(0.99*limit)
    message = codes(1.01*limit)[mhd2d.TURBULENT]
    assert "not certain" in message and ("Smolentsev" in message) == (ha == 40.0)
    if ha == 4.0:
        assert mhd2d.TURBULENT not in codes(1500.0)


def test_d14_a_quarter_section_stands_for_the_full_one():
    full = run(INSULATED)
    quarter = run(changed(INSULATED, {
        "geometry.components.duct.domain": {"xmin": 0, "xmax": 50, "ymin": 0, "ymax": 50},
        FLOW+"velocity_symmetry": ["left", "bottom"], FLOW+"prescribed_electric_potential": {"left": "0 V"},
        "mesh.controls": [grade("top", "1.2 mm", "5 mm", "12 mm"), grade("right", "2.5 mm", "5 mm", "8 mm")]}))
    assert quarter.hartmann_number() == pytest.approx(full.hartmann_number(), rel=1e-12)
    a, b = full.solved, quarter.solved
    assert b.hydraulic_diameter == pytest.approx(a.hydraulic_diameter, rel=1e-12)
    assert 4*b.volumetric_flow_rate == pytest.approx(a.volumetric_flow_rate, rel=1e-3)
    assert b.reynolds_number() == pytest.approx(a.reynolds_number(), rel=1e-3)
    assert b.friction_factor() == pytest.approx(a.friction_factor(), rel=1e-3)
    assert b.axial_velocity.max() == pytest.approx(a.axial_velocity.max(), rel=1e-3)


COARSE = {"mesh": {"element_size": "10 mm"}}


def test_the_potential_of_a_symmetry_side_need_not_be_written():
    half = {**COARSE, "geometry.components.duct.domain": {"xmin": 0, "xmax": 50, "ymin": -50, "ymax": 50},
            FLOW+"velocity_symmetry": ["left"]}
    given = run(changed(INSULATED, {**half, FLOW+"prescribed_electric_potential": {"left": "0 V"}}))
    found = run(changed(INSULATED, half))
    assert np.array_equal(given.solved.axial_velocity, found.solved.axial_velocity)


def test_d15_thick_walls_do_not_change_the_numbers_of_the_liquid(solved):
    thin = run(changed(INSULATED, {FLOW+"wall_sheet_conductance": {"bottom": "15000 S", "top": "15000 S"}}))
    thick = solved["mhd_duct_thick_walls"]
    assert thick.hartmann_number() == pytest.approx(thin.hartmann_number(), rel=1e-12)
    assert thick.solved.hydraulic_diameter == pytest.approx(thin.solved.hydraulic_diameter, rel=1e-12)


# -- D8: refusals that need the mesh or the solve -----------------------------------------------------------------

@pytest.mark.parametrize("tree, changes, code, path, message", [
    (INSULATED, {**COARSE, FLOW+"prescribed_electric_potential": {"top": "1 V", "left": "0 V"}}, "E-CONTRACT",
     "physics.flow", "touches another electrode"),
    (INSULATED, {**COARSE, FLOW+"velocity_symmetry": ["bottom", "top", "left", "right"]}, "E-CONTRACT",
     "physics.flow", "no wall"),
    (INSULATED, {**COARSE, FLOW+"velocity_symmetry": ["bottom"],
                 FLOW+"prescribed_electric_potential": {"bottom": "0 V"}}, "E-CONTRACT", "physics.flow",
     "'bottom', which the field crosses"),
    (INSULATED, {**COARSE, FLOW+"magnetic_flux_density": ["1 mT", "20 mT"], FLOW+"velocity_symmetry": ["left"]},
     "E-CONTRACT", "physics.flow", "part through and a part along"),
    (INSULATED, {**COARSE, FLOW+"wall_sheet_conductance": {"top": "1 S", "lid": "2 S"},
                 "geometry.components.duct.selections": {"lid": {"boundary": "top"}}}, "E-CONTRACT",
     FLOW+"wall_sheet_conductance.lid", "share an edge"),
    (BRAKE, {"mesh": {"element_size": "5 mm"}, FLOW+"prescribed_velocity.left": ["900 m/s", "0 m/s"]}, "E-DOMAIN",
     "physics.flow", "steps"),
])
def test_d8_refusals_that_need_the_mesh_or_the_solve(tree, changes, code, path, message):
    with pytest.raises(DocumentError, match=message) as error:
        run(changed(tree, changes))
    assert [(d.code, d.path) for d in error.value.diagnostics if d.severity == "error"] == [(code, path)]


def test_an_inlet_beside_a_wall_carries_its_flow_or_says_so():
    still = ["0 m/s", "0 m/s"]
    for size, share, paths in (("5 mm", 1.0, []), ("50 mm", 2/3, [FLOW+"prescribed_velocity.left"])):
        result = run(changed(BRAKE, {"mesh": {"element_size": size}, FLOW+"prescribed_velocity": {
            "bottom": still, "top": still, "left": ["9 mm/s", "0 m/s"]}}))              # the walls keep the corners
        assert result.solved.volumetric_flow_rate_per_depth["left"] == pytest.approx(-share*9e-3*20e-3, rel=1e-9)
        assert [d.path for d in result.doc.diagnostics if d.code == "W-PRESCRIBED-FLOW"] == paths


# -- every engine warning reaches the document --------------------------------------------------------------------

def test_a_wall_that_conducts_too_well_is_a_diagnostic(recwarn):
    result = run(changed(PUMP, {**COARSE, FLOW+"prescribed_electric_potential": None,
                                FLOW+"wall_sheet_conductance": {"bottom": "1e14 S"},
                                FLOW+"floating_electrodes": [["left"], ["right"]]}))
    found = [d for d in result.doc.diagnostics if d.code == mhd2d.WALL]
    assert [d.path for d in found] == ["physics.flow.wall_sheet_conductance.bottom"]
    assert "rounding spoils its current" in found[0].message
    assert any(line.startswith(mhd2d.WALL) for line in result.log)
    assert not len(recwarn)


@pytest.mark.parametrize("tree, module, name", [
    (HUNT, "galerkin.mhd_duct", "solve_mhd_duct"), (PUMP, "galerkin.mhd", "solve_mhd_flow")])
def test_any_other_engine_warning_is_a_diagnostic(monkeypatch, tree, module, name):
    engine = importlib.import_module(module)
    solve = getattr(engine, name)

    def noisy(*args, **kwargs):
        warnings.warn("a new kind of trouble", RuntimeWarning, stacklevel=2)
        warnings.warn("an old name", DeprecationWarning, stacklevel=2)
        return solve(*args, **kwargs)
    monkeypatch.setattr(engine, name, noisy)
    with pytest.warns(DeprecationWarning, match="an old name"):
        result = run(changed(tree, COARSE))
    assert ("a new kind of trouble", "physics.flow") in [
        (d.message, d.path) for d in result.doc.diagnostics if d.code == mhd2d.ENGINE]


def test_a_failed_solve_keeps_its_warnings():
    doc = Document.from_dict(changed(BRAKE, {"mesh": {"element_size": "5 mm"},
                                             FLOW+"prescribed_velocity.left": ["900 m/s", "0 m/s"]}))
    with pytest.raises(DocumentError):
        simcase.run(doc, verbose=False)
    assert "W-MHD-HARTMANN-LAYER" in {d.code for d in doc.diagnostics}
