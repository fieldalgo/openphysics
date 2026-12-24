# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.mhd3d``: the document against the engine, the duct solver and itself. The names K1 to K14 are the registered
checks; those against the finite volume reference (K2, K3), the quarter against the full duct (K4) and the memory (K11)
take minutes and were run by hand (docs/packages/simcase/mhd3d.md#validation)."""
import copy
import json
import os
import subprocess
import sys
import warnings
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

import simcase
from galerkin import mhd3d as engine
from simcase import examples, mhd3d
from simcase import mhd3d_grid as grids
from simcase.schema import Document, DocumentError

ROOT = Path(__file__).resolve().parents[2]
MU, SIGMA, RHO = 4.5e-4, 3e6, 500.0
EXIT, ENTRY = examples.EXAMPLES["mhd_magnet_exit3d"], examples.EXAMPLES["mhd_magnet_entry3d"]
FLOW, LITHIUM, DOMAIN = "physics.flow.", "materials.lithium.", "geometry.components.duct.domain"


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


#: a full 100 mm duct in a uniform field of Ha 8, 4 x 4 x 5 boxes: a second
SMALL = changed(EXIT, {
    DOMAIN: {"xmin": -150, "xmax": 150, "ymin": -50, "ymax": 50, "zmin": -50, "zmax": 50},
    FLOW+"magnet_end": None, FLOW+"velocity_symmetry": None, FLOW+"magnetic_flux_density": ["0 T", "1.96 mT", "0 T"],
    FLOW+"volumetric_flow_rate": "5e-6 m^3/s", FLOW+"wall_sheet_conductance": {"top": "9000 S", "z1": "4000 S"}})
#: the same duct as a quarter that leaves a magnet
FRINGE = changed(EXIT, {FLOW+"magnet_end.upstream": "1.96 mT", FLOW+"magnet_end.downstream": "0 T"})


def run(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


@pytest.fixture(scope="module")
def solved():
    """The example that leaves a magnet and the two small ducts."""
    return {"exit": run(EXIT), "small": run(SMALL), "fringe": run(FRINGE)}


def codes(result):
    return {d.code: d.message for d in result.doc.diagnostics if d.code.startswith("W-MHD")}


# -- the grid and the field ---------------------------------------------------------------------------------------

def duct_of(tree):
    doc = Document.from_dict(copy.deepcopy(tree))
    return mhd3d._duct(doc, doc.si["physics"]["flow"], "physics.flow")


def test_the_grid_follows_the_registered_rules():
    for ha, across, along in ((20, 7, 5), (50, 10, 6), (100, 12, 7), (200, 14, 8)):
        duct = grids.Duct(0, np.array([-4.0, 0, 0]), np.array([4.0, 1, 1]), ("bottom", "z0"),
                          grids.MagnetEnd(1, 1.0, 0.0, 1/0.45, 0.0))
        field = duct.largest_field()
        x, y, z = grids.lines(duct, field**2, ha**2)                              # H/Ha = 1/ha
        assert (len(y)-1, len(z)-1) == (across, along)
        assert y[-1]-y[-2] <= 1/ha*(1+1e-12) and z[-1]-z[-2] <= 0.5/np.sqrt(ha)*(1+1e-12)
        assert np.allclose(np.diff(y)[:-1]/np.diff(y)[1:], 1.4, rtol=1e-9)
        assert {-4.0, -3.0, 0.0, 3.0, 4.0} <= set(x.tolist())
        middle = int(np.flatnonzero(x == 0.0)[0])
        assert 0.18 <= x[middle+1]-x[middle] <= 0.22 and np.all(np.diff(x)[middle+1:-4] <= 1.1001*np.diff(x)[middle:-5])


@pytest.mark.parametrize("flow, axis", [(0, 1), (1, 0), (2, 1)])
def test_the_field_of_a_magnets_end_is_free_of_divergence_and_curl(flow, axis):
    """With one sign wrong in the part along the flow, or the height taken from a wall, this fails; K2 need not."""
    low, high = np.full(3, -1.0), np.full(3, 1.0)
    low[flow], high[flow] = -4, 4
    low[axis] = 0.0
    duct = grids.Duct(flow, low, high, (grids.SIDES[axis][0],), grids.MagnetEnd(axis, 1.0, 0.2, 1.25, 0.3))
    points = np.random.default_rng(1).uniform(low, high, (40, 3))
    step = 1e-5
    slope = np.stack([(duct.field_at(points+step*e)-duct.field_at(points-step*e))/(2*step) for e in np.eye(3)], axis=1)
    assert np.abs(slope).max() > 0.1
    assert np.abs(np.trace(slope, axis1=1, axis2=2)).max() <= 1e-9
    assert np.abs(slope-np.swapaxes(slope, 1, 2)).max() <= 1e-9
    middle = points.copy()
    middle[:, axis] = 0.0                                                         # the symmetry side: no part along it
    assert np.array_equal(duct.field_at(middle)[:, flow], np.zeros(40))
    assert np.allclose(duct.field_at(middle)[:, axis], 0.6-0.4*np.tanh((middle[:, flow]-0.3)/1.25), rtol=1e-14)


def test_the_estimate_of_the_unknowns_is_the_engines_count(solved):
    for result in solved.values():
        mesh, s = result.mesh, result.solved
        faces = 2*len(mesh.tets)+sum(len(f) for f in mesh.tagged_faces.values())/2
        count = 3*len(s.velocity)+len(s.pressure)+3*faces
        # a split corner adds a vertex, four edges and six faces: 3 x 5 velocities, a pressure, 3 x 6 currents
        assert result.unknowns == count-34*result.case.split


# -- K1: the document is an engine call ---------------------------------------------------------------------------

def test_k1_the_example_equals_a_hand_written_engine_call(solved):
    from galerkin import QuadraticMesh3D
    from galerkin.mhd_duct import MhdLayerWarning, solve_mhd_duct
    result = solved["exit"]
    mesh, section = result.mesh, result.case.section.mesh
    quadratic = QuadraticMesh3D(mesh)

    def field(p):
        w = (p[:, 0]+1j*p[:, 1])/0.08
        b = (0.00012247+0.012247)/2+(0.00012247-0.012247)/2*np.tanh(w)
        return np.column_stack([b.imag, b.real, 0*b.real])

    def end(side, place):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", MhdLayerWarning)
            flow = solve_mhd_duct(section, dynamic_viscosity=MU, electrical_conductivity=SIGMA,
                                  volumetric_flow_rate=1.25e-5, velocity_symmetry=("bottom", "z0"),
                                  wall_sheet_conductance={"top": 7500.0, "z1": 7500.0},
                                  magnetic_flux_density=(float(field(np.array([[place, 0.0, 0.0]]))[0, 1]), 0.0))
        speed = {(round(y, 9), round(z, 9)): u for (y, z), u in zip(section.nodes.tolist(), flow.axial_velocity)}

        def profile(p):
            u = [speed[round(y, 9), round(z, 9)] for _x, y, z in p.tolist()]
            return np.column_stack([u, np.zeros((len(p), 2))])
        ratio = 1.25e-5/grids.face_flow(quadratic, side, profile, 0)
        return lambda p: np.column_stack([ratio*np.array(profile(p)[:, 0]), np.zeros((len(p), 2))])
    still = (0.0, 0.0, 0.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", engine.MhdLayerWarning)
        hand = engine.solve_mhd_flow_3d(
            mesh, mass_density=0.0, dynamic_viscosity=MU, electrical_conductivity=SIGMA, magnetic_flux_density=field,
            prescribed_velocity={"left": end("left", -0.35), "right": end("right", 0.2), "top": still, "z1": still},
            wall_sheet_conductance={"top": 7500.0, "z1": 7500.0}, velocity_symmetry=("bottom", "z0"))
    for name in ("velocity", "pressure", "current_density", "electric_potential"):
        assert np.array_equal(getattr(result.solved, name), getattr(hand, name)), name


# -- K5 to K9, K13 ------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("ha", [20, 50])
def test_k5_a_uniform_field_gives_the_gradient_of_the_duct_document(ha):
    field = float(ha*np.sqrt(MU/SIGMA)/0.05)
    result = run(changed(EXIT, {
        DOMAIN+".xmin": -100, DOMAIN+".xmax": 100, FLOW+"grid_refinement": None, FLOW+"magnet_end": None,
        FLOW+"magnetic_flux_density": ["0 T", f"{field!r} T", "0 T"]}))
    fine, coarse = f"{0.05/ha!r} m", "5 mm"
    control = {"far": coarse, "refinement_distance": "15 mm"}
    section = simcase.run(Document.from_dict({
        "openphysics": "0.3", "name": "the same section", "geometry": {"version": 1, "components": {"duct": {
            "dimension": "2d", "length_unit": "mm", "depth": "1 m", "background": {"material": "lithium"},
            "domain": {"xmin": 0, "xmax": 50, "ymin": 0, "ymax": 50}}}},
        "materials": copy.deepcopy(EXIT["materials"]), "study": {"type": "single"},
        "results": {"save_fields": False, "plots": False},
        "mesh": {"element_size": coarse, "controls": [{"select": "top", "near": fine, **control},
                                                     {"select": "right", "near": "1.5 mm", **control}]},
        "physics": {"flow": {"type": "flow.mhd_duct2d", "magnetic_flux_density": ["0 T", f"{field!r} T"],
                             "volumetric_flow_rate": "1.25e-5 m^3/s", "velocity_symmetry": ["left", "bottom"],
                             "wall_sheet_conductance": {"top": "7500 S", "right": "7500 S"}}}}), verbose=False)
    gradient = section.solved.pressure_gradient
    assert result.pressure_drop/0.1 == pytest.approx(gradient, rel=3e-3)
    assert result.developed_pressure_drop/0.1 == pytest.approx(gradient, rel=3e-3)
    assert result.numbers()["hartmann_number"] == pytest.approx(ha, rel=1e-12)
    assert mhd3d.FACTORIZATION not in codes(result)


def turned(tree, axes):
    """``tree`` with x, y, z renamed to ``axes``."""
    name = dict(zip("xyz", axes, strict=True))
    sides = {old: new for a, b in name.items()
             for old, new in zip(grids.SIDES["xyz".index(a)], grids.SIDES["xyz".index(b)], strict=True)}
    out = copy.deepcopy(tree)
    flow, comp = out["physics"]["flow"], out["geometry"]["components"]["duct"]
    comp["domain"] = {name[k[0]]+k[1:]: v for k, v in comp["domain"].items()}
    flow["flow_axis"] = name["x"]
    flow["magnetic_flux_density"] = [flow["magnetic_flux_density"]["xyz".index(a)] for a in
                                     ("xyz"[axes.index(b)] for b in "xyz")]
    flow["wall_sheet_conductance"] = {sides[k]: v for k, v in flow["wall_sheet_conductance"].items()}
    return out


def signature(result):
    s = result.solved
    return np.array([result.pressure_drop, result.developed_pressure_drop, s.viscous_dissipation, s.joule_power,
                     s.wall_joule_power, np.abs(s.velocity).max(), np.linalg.norm(s.current_density, axis=1).max()])


@pytest.mark.parametrize("axes", ["xzy", "yxz", "yzx", "zxy", "zyx"])
def test_k7_a_turned_duct_gives_the_same_numbers(solved, axes):
    one, other = signature(solved["small"]), signature(run(turned(SMALL, axes)))
    assert np.abs(other/one-1).max() <= 1e-9


def test_k8_the_flow_turned_round(solved):
    one, back = solved["fringe"], run(changed(FRINGE, {FLOW+"volumetric_flow_rate": "-1.25e-5 m^3/s"}))
    sign = np.array([-1, -1, 1, 1, 1, 1, 1])
    assert np.abs(signature(back)/signature(one)-sign).max() <= 1e-9
    for name in ("velocity", "current_density", "electric_potential"):
        a, b = np.asarray(getattr(one.solved, name)), np.asarray(getattr(back.solved, name))
        assert np.abs(a+b).max() <= 1e-9*np.abs(a).max(), name
    assert back.pressure_drop_beyond == pytest.approx(one.pressure_drop_beyond, rel=1e-6)       # a size, not a sign


def test_k9_units_do_not_matter(solved):
    other = run(changed(FRINGE, {
        "geometry.components.duct.length_unit": "cm",
        DOMAIN: {"xmin": -35, "xmax": 20, "ymin": 0, "ymax": 5, "zmin": 0, "zmax": 5},
        FLOW+"magnet_end.upstream": "0.00196 T", FLOW+"magnet_end.downstream": "0 mT",
        FLOW+"magnet_end.transition_length": "0.08 m", FLOW+"magnet_end.center": "0 um",
        LITHIUM+"electrical_conductivity": "3e4 S/cm"}))
    assert np.abs(signature(other)/signature(solved["fringe"])-1).max() <= 1e-12


def balanced(result):
    s = result.solved
    assert s.charge_imbalance <= 1e-10 and s.power_imbalance <= 1e-8


def test_k13_the_balances(solved):
    for result in solved.values():
        balanced(result)
        summary = result.summary()
        assert summary["relative_charge_imbalance"] <= 1e-10 and summary["relative_power_imbalance"] <= 1e-8


def test_inertia_opens_the_downstream_end():
    result = run(changed(SMALL, {
        DOMAIN+".ymin": 0, DOMAIN+".zmin": 0, FLOW+"velocity_symmetry": ["bottom", "z0"], FLOW+"inertia": True,
        LITHIUM+"mass_density": "500 kg/m^3", FLOW+"volumetric_flow_rate": "-1.25e-6 m^3/s"}))
    balanced(result)
    prescribed = result.solver_arguments["prescribed_velocity"]
    assert "right" in prescribed and "left" not in prescribed                      # the flow goes towards -x
    numbers = result.numbers()
    assert numbers["reynolds_number"] == pytest.approx(RHO*5e-4*0.1/MU, rel=1e-12)
    assert numbers["interaction_number"] == pytest.approx(SIGMA*1.96e-3**2*0.05/(RHO*5e-4), rel=1e-12)
    assert result.pressure_drop == pytest.approx(result.developed_pressure_drop, rel=0.05)


def test_the_full_duct_beside_the_modelled_part(solved):
    summary = solved["exit"].summary()
    part, full = summary["modelled_part"], summary["full_duct"]
    assert full["times_modelled"] == 4
    for key in ("volumetric_flow_rate", "joule_power", "wall_joule_power", "viscous_dissipation"):
        assert full[key]["value"] == pytest.approx(4*part[key]["value"], rel=1e-15)
    assert solved["small"].full_factor() == 1
    drop = summary["pressure_drop"]
    parts = drop["developed"]["value"]+drop["three_dimensional"]["value"]
    assert drop["total"]["value"] == pytest.approx(parts, rel=1e-12)
    assert 0.15 < drop["three_dimensional"]["value"]/drop["total"]["value"] < 0.2


def test_the_current_of_a_wall_electrode_counts_its_own_mirror_images_only():
    """Half a duct with electrodes on the walls along the field: the wall's current doubles in the full duct."""
    half = changed(SMALL, {DOMAIN+".ymin": 0, FLOW+"velocity_symmetry": ["bottom"], FLOW+"wall_sheet_conductance": None,
                           FLOW+"prescribed_electric_potential": {"z0": "0 V", "z1": "20 uV"}})
    summary = run(half).summary()
    part, full = (summary[key]["reaction_current"] for key in ("modelled_part", "full_duct"))
    assert abs(part["z0"]["value"]) > 1.0
    for side in ("z0", "z1"):
        assert full[side]["value"] == pytest.approx(2*part[side]["value"], rel=1e-15)
    assert any("electrode covers a whole side" in note for note in summary["notes"])


@pytest.mark.parametrize("low, plane", [("20 uV", "20 uV"), ("0 V", "10 uV"), ("-20 uV", "0 V")])
def test_the_potential_of_a_symmetry_side_is_the_mean_of_the_two_halves(low, plane):
    """An electrode at V beside a side at V0 stands for 2 V0 - V on the other half."""
    full = changed(SMALL, {FLOW+"wall_sheet_conductance": None,
                           FLOW+"prescribed_electric_potential": {"z0": low, "z1": "20 uV"}})
    half = changed(full, {DOMAIN+".zmin": 0, FLOW+"velocity_symmetry": ["z0"],
                          FLOW+"volumetric_flow_rate": "2.5e-6 m^3/s", FLOW+"prescribed_electric_potential.z0": plane})
    a, b = run(full), run(half)
    assert b.solved.reaction_current["z1"] == pytest.approx(a.solved.reaction_current["z1"], rel=1e-9)
    assert b.pressure_drop == pytest.approx(a.pressure_drop, rel=5e-5)


# -- K6 and K10: refusals and warnings ----------------------------------------------------------------------------

REFUSED = [
    # a wrong electric condition on a symmetry side: the field crosses "bottom" and lies along "z0"
    (EXIT, {FLOW+"wall_sheet_conductance": {"bottom": "1 S"}}, "E-CONTRACT", FLOW+"velocity_symmetry[0]"),
    (EXIT, {FLOW+"wall_sheet_conductance": {"z0": "1 S"}}, "E-CONTRACT", FLOW+"velocity_symmetry[1]"),
    (EXIT, {FLOW+"prescribed_electric_potential": {"bottom": "0 V", "z0": "0 V"}}, "E-CONTRACT",
     FLOW+"prescribed_electric_potential.bottom"),
    (EXIT, {FLOW+"floating_electrodes": [["bottom"]]}, "E-CONTRACT", FLOW+"floating_electrodes[0][0]"),
    (EXIT, {FLOW+"wall_sheet_conductance": None, FLOW+"prescribed_electric_potential": {"z1": "1 V"}},
     "E-KEY-MISSING", FLOW+"velocity_symmetry[1]"),
    (EXIT, {FLOW+"magnet_end": None, FLOW+"magnetic_flux_density": ["0 T", "1 mT", "1 mT"]}, "E-CONTRACT",
     FLOW+"velocity_symmetry[0]"),
    # the shape and the mesh
    (SMALL, {"geometry.components.duct.features": [{"name": "rod", "type": "box", "x": 0, "y": 0, "z": 0, "w": 1,
                                                    "h": 1, "d": 1, "material": "lithium"}]}, "E-CONTRACT",
     "geometry.components.duct.features"),
    (SMALL, {"geometry.components.duct.dimension": "2d"}, "E-CONTRACT", "geometry.components.duct.dimension"),
    (SMALL, {"mesh": {"element_size": "5 mm"}}, "E-CONTRACT", "mesh.element_size"),
    (SMALL, {DOMAIN+".xmax": 0}, "E-CONTRACT", DOMAIN),
    # the field
    (SMALL, {FLOW+"magnetic_flux_density": ["1 mT", "1 mT", "0 T"]}, "E-CONTRACT", FLOW+"magnetic_flux_density"),
    (SMALL, {FLOW+"magnetic_flux_density": ["0 T", "0 T", "0 T"]}, "E-DOMAIN", FLOW+"magnetic_flux_density"),
    (SMALL, {FLOW+"magnetic_flux_density": None}, "E-KEY-MISSING", FLOW+"magnetic_flux_density"),
    (EXIT, {FLOW+"magnetic_flux_density": ["0 T", "1 mT", "0 T"]}, "E-CONTRACT", FLOW+"magnet_end"),
    (EXIT, {FLOW+"magnet_end.direction": "x"}, "E-CONTRACT", FLOW+"magnet_end.direction"),
    (EXIT, {FLOW+"magnet_end.downstream": "12.247 mT"}, "E-CONTRACT", FLOW+"magnet_end.downstream"),
    (EXIT, {FLOW+"magnet_end.transition_length": "49 mm"}, "E-CONTRACT", FLOW+"magnet_end.transition_length"),
    (EXIT, {FLOW+"magnet_end.center": "150 mm"}, "E-CONTRACT", FLOW+"magnet_end.center"),
    (EXIT, {FLOW+"magnet_end.center": None}, "E-KEY-MISSING", FLOW+"magnet_end.center"),
    # the sides
    (SMALL, {FLOW+"wall_sheet_conductance": {"lid": "1 S"}}, "E-SELECTION-UNKNOWN", FLOW+"wall_sheet_conductance.lid"),
    (SMALL, {FLOW+"wall_sheet_conductance": {"left": "1 S"}}, "E-CONTRACT", FLOW+"wall_sheet_conductance.left"),
    (SMALL, {FLOW+"wall_sheet_conductance": {"top": "-1 S"}}, "E-DOMAIN", FLOW+"wall_sheet_conductance.top"),
    (SMALL, {FLOW+"wall_sheet_conductance": {"top": {"from": "0 m", "to": "1 mm"}}}, "E-CONTRACT",
     FLOW+"wall_sheet_conductance.top"),
    (SMALL, {FLOW+"prescribed_electric_potential": {"top": "0 V"}}, "E-CONTRACT",
     FLOW+"prescribed_electric_potential.top"),
    (SMALL, {FLOW+"floating_electrodes": [[]]}, "E-CONTRACT", FLOW+"floating_electrodes[0]"),
    (SMALL, {FLOW+"velocity_symmetry": ["bottom", "top"], FLOW+"wall_sheet_conductance": None}, "E-CONTRACT",
     FLOW+"velocity_symmetry[1]"),
    (SMALL, {FLOW+"velocity_symmetry": ["bottom", "bottom"]}, "E-CONTRACT", FLOW+"velocity_symmetry[1]"),
    (SMALL, {FLOW+"velocity_symmetry": ["left"]}, "E-CONTRACT", FLOW+"velocity_symmetry[0]"),
    # the rest
    (SMALL, {FLOW+"volumetric_flow_rate": "0 m^3/s"}, "E-DOMAIN", FLOW+"volumetric_flow_rate"),
    (SMALL, {FLOW+"inertia": None}, "E-KEY-MISSING", FLOW+"inertia"),
    (SMALL, {FLOW+"inertia": True}, "E-PROPERTY-MISSING", LITHIUM+"mass_density"),
    (SMALL, {LITHIUM+"mass_density": "500 kg/m^3"}, "E-CONTRACT", LITHIUM+"mass_density"),
    (SMALL, {LITHIUM+"dynamic_viscosity": None}, "E-PROPERTY-MISSING", LITHIUM+"dynamic_viscosity"),
    (SMALL, {LITHIUM+"electrical_conductivity": "0 S/m"}, "E-DOMAIN", LITHIUM+"electrical_conductivity"),
    (SMALL, {FLOW+"grid_refinement": 4}, "E-DOMAIN", FLOW+"grid_refinement"),
    (SMALL, {"results.plots": True}, "E-CONTRACT", "results.plots"),
]


@pytest.mark.parametrize("tree, changes, code, path", REFUSED,
                         ids=[f"{i}-{c}-{p}" for i, (_t, _c, c, p) in enumerate(REFUSED)])
def test_k10_refusals_name_their_code_and_path_before_the_solve(monkeypatch, tree, changes, code, path):
    monkeypatch.setattr(engine, "solve_mhd_flow_3d", lambda *a, **k: pytest.fail("solved"))
    monkeypatch.setattr(grids, "box", lambda *a, **k: pytest.fail("meshed"))
    with pytest.raises(DocumentError) as error:
        run(changed(tree, changes))
    errors = [(d.code, d.path) for d in error.value.diagnostics if d.severity == "error"]
    assert (code, path) in errors, error.value


def test_k10_another_shape_names_the_engine_function():
    with pytest.raises(DocumentError, match=r"galerkin\.mhd3d\.solve_mhd_flow_3d"):
        Document.from_dict(changed(SMALL, REFUSED[6][1])).validate()


FULL = {DOMAIN: {"xmin": -200, "xmax": 200, "ymin": -50, "ymax": 50, "zmin": -50, "zmax": 50},
        FLOW+"velocity_symmetry": None, FLOW+"grid_refinement": None}


@pytest.mark.parametrize("tree, said", [
    (changed(EXIT, FULL), ("velocity_symmetry", "where the field is uniform take flow.mhd_duct2d")),
    (changed(EXIT, {**FULL, FLOW+"magnet_end": None, FLOW+"magnetic_flux_density": ["0 T", "0.2 T", "0 T"]}),
     ("velocity_symmetry", "take flow.mhd_duct2d, which solves the developed flow"))])
def test_k10_a_duct_that_does_not_fit_is_told_both_ways_out(tree, said):
    with pytest.raises(DocumentError) as error:
        Document.from_dict(tree).validate()
    found = error.value.diagnostics[0]
    assert (found.code, found.path) == ("E-MESH-COUNT", "physics.flow")
    for part in (*said, "280,000", "12 GB"):
        assert part in found.message


def warned(tree):
    doc = Document.from_dict(copy.deepcopy(tree))
    doc.validate()
    return {d.code: d for d in doc.diagnostics if d.code.startswith("W-MHD")}


def test_k10_an_end_that_the_field_has_not_left():
    assert mhd3d.END_FIELD not in warned(EXIT)
    found = warned(changed(EXIT, {FLOW+"magnet_end.center": "50 mm"}))[mhd3d.END_FIELD]
    assert found.path == FLOW+"magnet_end.center" and "x = 0.2 m" in found.message and "lengthen" in found.message


def test_k10_the_layer_warnings_name_grid_refinement(solved):
    found = codes(solved["exit"])
    assert set(found) == {"W-MHD-HARTMANN-LAYER", "W-MHD-SIDE-LAYER"}
    assert all(m.endswith("set grid_refinement to 1 or more") for m in found.values())


#: the two examples as they were first written, too short: 16 and 30 % of their 3D part lay beyond the planes
SHORT = {"exit": changed(EXIT, {DOMAIN+".xmin": -200}), "entry": changed(ENTRY, {DOMAIN+".xmin": -200,
                                                                                 DOMAIN+".xmax": 200})}


def test_a_duct_too_short_for_its_currents_says_so_and_how_much_to_add(solved):
    """Review R1: the 3D part of a short duct was silently too small."""
    short, long = run(SHORT["exit"]), solved["exit"]
    found, = [d for d in short.doc.diagnostics if d.code == mhd3d.SHORT]
    assert found.path == DOMAIN and "0.091 m at left" in found.message and "right" not in found.message
    assert "23 % of what is reported" in found.message
    assert short.three_dimensional_pressure_drop < 0.86*long.three_dimensional_pressure_drop
    missing = long.three_dimensional_pressure_drop-short.three_dimensional_pressure_drop
    assert 0.7 < short.pressure_drop_beyond/missing < 4
    assert mhd3d.SHORT not in codes(long)
    for result in (short, long):                                           # the number stands beside the 3D part
        drop = result.summary()["pressure_drop"]
        assert drop["three_dimensional_beyond"]["value"] == result.pressure_drop_beyond > 0
        assert any("3D part between these planes" in line and "more lies beyond them" in line for line in result.log)


def test_an_end_close_behind_the_magnet_is_named_though_the_gradient_shows_little(solved):
    """The end must lie the transition length and the larger half width away: 130 mm here."""
    close = run(changed(EXIT, {DOMAIN+".xmin": -400, DOMAIN+".xmax": 125}))
    message = {d.code: d.message for d in close.doc.diagnostics}[mhd3d.SHORT]
    assert "currents that return behind the change of the field" in message
    assert message.endswith("Lengthen the duct by about 0.055 m at right")


def test_with_inertia_the_flow_needs_its_own_length_downstream():
    found = {d.code: d.message for d in run(SHORT["entry"]).doc.diagnostics}[mhd3d.SHORT]
    assert "m at left and 0.4 m at right" in found and "up to about 2.1 times too small" in found


def test_the_developed_part_of_a_long_duct():
    """24 points over the whole length missed the magnet's end: 0.5 % of the total and a sixth of the 3D part in 5 m."""
    halves = []
    for half in (400, 2500):
        doc = Document.from_dict(changed(EXIT, {DOMAIN+".xmin": -half, DOMAIN+".xmax": half}))
        duct = mhd3d._duct(doc, doc.si["physics"]["flow"], "physics.flow")
        halves.append(grids.Section(duct, grids.lines(duct, MU, SIGMA, 0.5), MU, SIGMA,
                                    {"wall_sheet_conductance": {"top": 7500.0, "z1": 7500.0}}, 1.25e-5))
    short, long = (section.gradient_between(-half, half) for section, half in zip(halves, (0.4, 2.5), strict=True))
    ends = sum(2.1*halves[1].solve(place).pressure_gradient for place in (-2.5, 2.5))         # uniform beyond 0.4 m
    assert long == pytest.approx(short+ends, rel=1e-4)


def test_the_decay_lengths():
    """Of the larger half width without inertia; at the outflow end, whichever it is, that of the profile with it."""
    duct = grids.Duct(0, np.array([-1.0, 0, 0]), np.array([1.0, 0.05, 0.2]), ("bottom", "z0"),
                      grids.MagnetEnd(1, 0.01, 0.0, 0.05, 0.0))
    assert grids.decay_lengths(duct, MU, SIGMA, 0.0, 1.0, 0.01) == pytest.approx((0.15, 0.15), rel=1e-12)
    speed, diameter = 0.01, 4*0.05*0.2/0.25
    own = 0.0178*RHO*speed*diameter**2/MU
    assert grids.decay_lengths(duct, MU, SIGMA, RHO, 1.0, speed) == pytest.approx((0.15, own), rel=1e-6)
    braked = 1/(1/own+0.01*0.05*np.sqrt(SIGMA/MU)*MU/(RHO*speed*0.05**2))
    assert grids.decay_lengths(duct, MU, SIGMA, RHO, -1.0, -speed) == pytest.approx((braked, 0.15), rel=1e-6)


def test_a_duct_in_a_uniform_field_is_never_too_short(solved):
    """It has no magnet's end; with inertia the end effect of a coarse grid once gave a false alarm (L5)."""
    small = solved["small"]
    result = replace(small, doc=small.doc.copy(), beyond=((small.pressure_drop, 0.1), (0.0, 0.1)))
    result.flag_short_duct()
    assert mhd3d.SHORT not in codes(result)


def test_k10_the_caution_about_turbulence(solved):
    result = solved["small"]
    assert mhd3d.mhd2d.TURBULENT not in codes(result)
    tree = changed(SMALL, {FLOW+"inertia": True, LITHIUM+"mass_density": "500 kg/m^3",
                           FLOW+"volumetric_flow_rate": "5e-4 m^3/s"})
    fast = mhd3d.Mhd3DRunResult(Document.from_dict(tree), mhd3d.case(tree), None, 0, 0.0, 0.0, {}, [])
    fast.doc.validate()
    fast.caution()
    assert "not certain" in codes(fast)["W-MHD-TURBULENT"]


@pytest.mark.parametrize("make, code, path", [
    (lambda: engine.MhdFactorizationWarning("slow"), "W-MHD-FACTORIZATION", "physics.flow"),
    (lambda: engine.MhdSizeWarning("large"), "W-MHD-MEMORY", "physics.flow"),
    (lambda: RuntimeWarning("a new kind of trouble"), "W-MHD-ENGINE", "physics.flow")])
def test_k10_every_engine_warning_is_a_diagnostic(monkeypatch, solved, recwarn, make, code, path):
    answer = solved["small"].solved

    def noisy(*args, **kwargs):
        warnings.warn(make(), stacklevel=2)
        return answer
    monkeypatch.setattr(engine, "solve_mhd_flow_3d", noisy)
    result = run(SMALL)
    assert [d.path for d in result.doc.diagnostics if d.code == code] == [path]
    assert not len(recwarn) and code not in codes(solved["small"])


# -- K12: saved results; the texts --------------------------------------------------------------------------------

def test_k12_a_saved_result_loads_and_repeats(tmp_path, solved):
    result = solved["small"]
    out = result.save(tmp_path/"first")
    with np.load(out/"fields.npz") as fields:
        for name, array in result.arrays().items():
            assert np.array_equal(fields[name], array)
    with pytest.raises(FileExistsError, match="fresh output directory"):
        result.save(tmp_path/"first")
    run(SMALL).save(tmp_path/"second")
    (tmp_path/"small.json").write_text(json.dumps(SMALL), encoding="utf-8")
    code = ("import sys, simcase; from simcase import Document; "
            "simcase.run(Document.load(sys.argv[1]), verbose=False).save(sys.argv[2])")
    subprocess.run([sys.executable, "-c", code, str(tmp_path/"small.json"), str(tmp_path/"third")], cwd=ROOT,
                   env=dict(os.environ), check=True)

    def read(name):
        summary = json.loads((tmp_path/name/"summary.json").read_text(encoding="utf-8"))
        return {k: v for k, v in summary.items() if "timing" not in k}
    assert read("second") == read("first") and read("third") == read("first")
    with np.load(tmp_path/"third"/"fields.npz") as fields:
        assert all(np.array_equal(fields[name], array) for name, array in result.arrays().items())


def test_the_texts_say_what_the_grid_does_not_give(solved):
    for tree in (EXIT, ENTRY, SMALL):
        text = mhd3d.summary_text(Document.from_dict(copy.deepcopy(tree)))
        assert "flow.mhd3d" in text and "unknowns" in text and " GB" in text
    result = solved["exit"]
    assert mhd3d.COARSE in result.summary()["notes"] and mhd3d.COARSE in result.log
    assert result.summary()["factorization"] in ("nested dissection", "partial pivoting")
