# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-P1-LOCKING`` of static documents on linear cells, from the stress of their own solution."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
STEEL = {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}


def plate(cells, nu=0.3, plane="stress", traction=("0 MPa", "-1 MPa")):
    data = json.loads((EXAMPLES / "elastic_plate.json").read_text(encoding="utf-8"))
    data["geometry"]["domain"].update(xmax=100.0, ymax=10.0)
    data["physics"]["plate"].update(plane=plane, poisson_ratio=nu, traction={"right": list(traction)},
                                    prescribed_displacement={"left": {"x": "0 mm", "y": "0 mm"}})
    data["mesh"]["subdivision_count"] = cells
    return data


def solid(boxes, supports, traction, size, kind="mechanics.elasticity3d", materials=None, **physics):
    high = np.max([b[1::2] for b in boxes.values()], axis=0)
    features = [{"name": n, "type": "box", "material": "steel",
                 **dict(zip(("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"), b))} for n, b in boxes.items()]
    return {"openphysics": "0.3", "name": "a", "materials": materials or {"steel": dict(STEEL)}, "mesh": {"element_size": size},
            "geometry": {"version": 1, "components": {"part": {
                "dimension": "3d", "length_unit": "mm", "background": {"material": None}, "features": features,
                "domain": dict(xmin=0, ymin=0, zmin=0, xmax=int(high[0]), ymax=int(high[1]), zmax=int(high[2]))}}},
            "physics": {"p": {"type": kind, "supports": supports, **({"traction": traction} if traction else {}), **physics}}}


ARM = {"block": (0, 20, 0, 40, 0, 40), "arm": (20, 80, 0, 40, 18, 22)}
DOWN = ["0 MPa", "0 MPa", "-1 MPa"]


def locking(data):
    return [d for d in run(Document.from_dict(data), verbose=False).doc.diagnostics if d.code == "W-P1-LOCKING"]


def test_a_thin_arm_on_a_thick_block_is_reported():
    """One cell through the arm: its tip deflects 0.31 of what ten-node tetrahedra give."""
    [found] = locking(solid(ARM, {"block.z0": "fixed"}, {"arm.x1": DOWN}, "4 mm"))
    assert found.path == "mesh.element_size" and "about 67 % too small" in found.message
    # two boxes: brick elements take them, and are what the message advises
    assert 'mesh.element_type "hexahedron"' in found.message and "incompressible" not in found.message
    # the pressed block alone: next to no energy is missing, but the block's top and the arm on it move by up to 16 % too little
    [found] = locking(solid(ARM, {"block.z0": "fixed"}, {"block.z1": DOWN}, "4 mm"))
    assert "of the energy of the uneven part of the strain" in found.message


def test_a_nearly_incompressible_block_is_reported_with_its_reason():
    rubber = {"steel": {"youngs_modulus": "10 MPa", "poisson_ratio": 0.49}}
    data = solid({"a": (0, 20, 0, 20, 0, 10)}, {"a.z0": "fixed", "a.x0": "roller", "a.y0": "roller"},
                 {"a.x1": ["0.1 MPa", "0 MPa", "0 MPa"]}, "2.5 mm", materials=rubber)
    [found] = locking(data)
    assert "nearly incompressible (poisson_ratio 0.49)" in found.message
    data["materials"]["steel"]["poisson_ratio"] = 0.3
    [found] = locking(data)                               # 9 % off at its loaded face, told by the uneven part of the strain and not as incompressible
    assert "nearly incompressible" not in found.message and "uneven part of the strain" in found.message


def test_the_limit_is_stricter_near_incompressibility():
    """A cube on a rough base, 4 cells through: 0.82 of the ten-node deflection at nu 0.49, where the estimate is 0.92, and 0.98 at nu 0.3."""
    cube = lambda nu: solid({"a": (0, 20, 0, 20, 0, 20)}, {"a.z0": "fixed"}, {"a.z1": DOWN}, "5 mm",                # noqa: E731
                            materials={"steel": {"youngs_modulus": "10 MPa", "poisson_ratio": nu}})
    [found] = locking(cube(0.49))
    assert "come out at least " in found.message
    [found] = locking(cube(0.3))                          # at most 3 % of the largest displacement off; its bulge at the rough base is 11 % too small
    assert "come out at least " not in found.message and "of the energy of the uneven part of the strain" in found.message


@pytest.mark.parametrize("change, warned", [
    (dict(cells=[10, 1]), True), (dict(cells=[40, 4]), True), (dict(cells=[80, 8]), True), (dict(cells=[100, 10]), False),
    (dict(cells=[80, 8], nu=0.49, plane="strain"), True), (dict(cells=[20, 2], traction=("1 MPa", "0 MPa")), False)])
def test_a_plane_bar(change, warned):
    found = locking(plate(**change))
    assert [d.path for d in found] == ["mesh.subdivision_count"]*warned
    assert all("linear triangles" in d.message for d in found)


def pressed(cells, nu, block=False, **physics):
    """A cantilever 20 x 1 mm pressed at 0.95 of its length by a cylinder of 5 mm, or a block 6 x 1 mm on a held bottom by one of 20 mm."""
    length, radius, centre, depth = (6.0, 20.0, 3.0, 0.02) if block else (20.0, 5.0, 19.0, 0.05)
    held = {"bottom" if block else "left": {"x": "0 mm", "y": "0 mm"}}
    return {"openphysics": "0.3", "name": "pressed", "materials": {"m": {"youngs_modulus": "200 GPa", "poisson_ratio": nu}},
            "geometry": {"version": 1, "components": {"body": {
                "dimension": "2d", "length_unit": "mm", "depth": None, "background": {"material": "m"}, "features": [],
                "domain": dict(xmin=0, xmax=length, ymin=0, ymax=1)}}},
            "physics": {"p": {"type": "mechanics.contact2d", "plane": "strain" if block else "stress", "prescribed_displacement": held,
                              "contact": {"top": {"slave": "top", "rigid_cylinder": {
                                  "center": [f"{centre} mm", f"{1 + radius} mm"], "radius": f"{radius} mm",
                                  "displacement": ["0 mm", f"{-depth} mm"]}}}, **physics}},
            "mesh": {"element_size": f"{1/cells:.9g} mm"}}


def test_a_beam_pressed_by_a_cylinder():
    """The force over that of Timoshenko's beam: 2.4 with one element through the thickness, 1.02 with 8."""
    beam = 19e-3**3/(3*200e9*1e-9/12) + 19e-3/(5/6*200e9/2.6*1e-3)
    for cells, wrong in ((1, True), (8, False)):
        result = run(Document.from_dict(pressed(cells, 0.3)), verbose=False)
        ratio = abs(result.fields["contact_force_per_depth"][:, 1].sum())*beam/0.05e-3
        found = [d for d in result.doc.diagnostics if d.code == "W-P1-LOCKING"]
        assert ratio > 2 if wrong else ratio == pytest.approx(1, abs=0.04)
        assert len(found) == wrong
        assert all(d.path == "mesh.element_size" and "Use a smaller element size, at least 8 cells" in d.message for d in found)


def test_a_nearly_incompressible_block_pressed_by_a_cylinder():
    path = {"sliding": "large", "load_path": {"translation": {"top": [["0 mm", "-0.02 mm"], ["0 mm", "-0.001 mm"]]}}}
    document = pressed(3, 0.49, block=True, **path)
    del document["physics"]["p"]["contact"]["top"]["rigid_cylinder"]["displacement"]
    [found] = locking(document)
    assert "nearly incompressible (poisson_ratio 0.49)" in found.message
    document["materials"]["m"]["poisson_ratio"] = 0.3
    document["mesh"]["element_size"] = "0.1 mm"
    assert not locking(document)


def test_a_large_deformation_on_linear_tetrahedra():
    """A beam 40 x 5 x 5 mm that bends is reported at order 1, not at order 2; a bar stretched by half is not, whatever its strain."""
    kind = "mechanics.hyperelasticity3d"
    bent = solid({"a": (0, 40, 0, 5, 0, 5)}, {"a.x0": "fixed"}, {"a.x1": ["0 MPa", "0 MPa", "-40 MPa"]}, "2.5 mm", kind=kind)
    [found] = locking(bent)
    assert found.path == "mesh.element_size" and "Use element_order 2" in found.message
    bent["physics"]["p"]["element_order"] = 2
    assert not locking(bent)
    assert not locking(solid({"a": (0, 10, 0, 5, 0, 5)}, {"a.x0": "roller", "a.y0": "roller", "a.z0": "roller"}, None, "2.5 mm", kind=kind,
                             prescribed_displacement={"a.x1": {"x": "5 mm"}}))


def test_accept_acknowledges_it():
    data = plate([10, 1])
    data["physics"]["plate"]["accept"] = {"W-P1-LOCKING": "a coarse first look"}
    [found] = locking(data)
    assert found.acknowledged == "a coarse first look"


def test_thermal_stress():
    """A strip of two metals bends; one metal on rollers expands freely; ten-node tetrahedra are not judged."""
    metals = {"steel": {**STEEL, "linear_expansion_coefficient": "12 ppm/K", "thermal_conductivity": "50 W/(m K)"},
              "aluminium": {"youngs_modulus": "70 GPa", "poisson_ratio": 0.3, "linear_expansion_coefficient": "23 ppm/K",
                            "thermal_conductivity": "200 W/(m K)"}}
    hot = {"stress_free_temperature": "293.15 K", "prescribed_temperature": {f"{n}.{side}": "393.15 K" for n in "ab" for side in ("x0", "x1")}}
    strip = solid({"a": (0, 60, 0, 10, 0, 1), "b": (0, 60, 0, 10, 1, 2)}, {"a.x0": "fixed", "b.x0": "fixed"}, None, "2 mm",
                  "mechanics.thermoelastic3d", metals, **hot)
    free = copy.deepcopy(strip)
    free["physics"]["p"]["supports"] = {"a.x0": "roller", "b.x0": "roller", "a.y0": "roller", "b.y0": "roller", "a.z0": "roller"}
    assert not locking(free)
    strip["geometry"]["components"]["part"]["features"][1]["material"] = "aluminium"
    [found] = locking(strip)
    assert "element_order 2" in found.message
    strip["physics"]["p"]["element_order"] = 2
    assert not locking(strip)


def test_a_bar_that_only_moves_is_not_reported():
    data = plate([20, 2])
    del data["physics"]["plate"]["traction"]
    data["physics"]["plate"]["prescribed_displacement"] = {"left": {"x": "3 mm", "y": "3 mm"}}
    assert not locking(data)


# ----------------------------------------------------------------------------- cells with every node held

UNJUDGED = "all the elastic energy of a body is in linear"
PAD = {"pad": (0, 40, 0, 40, 0, 5)}


def test_a_pad_between_two_held_faces_with_no_node_inside_is_reported():
    """Pulled at one side it does not move at all, also with a node or two inside it elsewhere (the second pad); with cells inside
    the pad the estimate judges it again."""
    data = solid(PAD, {"pad.z0": "fixed", "pad.z1": "fixed"}, {"pad.x1": ["1 MPa", "0 MPa", "0 MPa"]}, "12 mm")
    other = solid({"pad": (0, 48, 0, 42, 0, 6)}, {"pad.z0": "fixed", "pad.z1": "fixed"},
                  {"pad.x1": ["-1 MPa", "0 MPa", "0 MPa"]}, "15.6 mm")
    for one in (data, other):
        [found] = locking(one)
        assert "its linear tetrahedra show no stress" in found.message and "at least 4 cells between the held faces" in found.message
    data["mesh"]["element_size"] = "1.7 mm"
    assert not any("every node held" in d.message for d in locking(data))
    # one face held: the estimate judges it; its edges bulge by 24 % too little
    [found] = locking(solid(PAD, {"pad.z0": "fixed"}, {"pad.z1": ["0 MPa", "0 MPa", "-1 MPa"]}, "12 mm"))
    assert "of the energy of the uneven part of the strain" in found.message and "held faces" not in found.message


def test_a_heated_pad_between_two_held_faces():
    metal = {"steel": {**STEEL, "linear_expansion_coefficient": "12 ppm/K", "thermal_conductivity": "50 W/(m K)"}}
    data = solid(PAD, {"pad.z0": "fixed", "pad.z1": "fixed"}, None, "12 mm", "mechanics.thermoelastic3d", metal,
                 stress_free_temperature="293.15 K", prescribed_temperature={"pad.z0": "393.15 K", "pad.z1": "393.15 K"})
    [found] = locking(data)
    assert UNJUDGED in found.message
    data["physics"]["p"]["prescribed_temperature"] = {"pad.z0": "293.15 K", "pad.z1": "293.15 K"}                  # no stress, no load
    assert not locking(data)


@pytest.mark.parametrize("cells, warned", [(1, True), (2, False)])
def test_a_plane_strip_pressed_between_two_held_sides(cells, warned):
    data = plate([20, cells])
    del data["physics"]["plate"]["traction"]
    data["physics"]["plate"]["prescribed_displacement"] = {"bottom": {"x": "0 mm", "y": "0 mm"}, "top": {"x": "0 mm", "y": "-0.01 mm"}}
    assert [UNJUDGED + " triangles" in d.message for d in locking(data)] == [True]*warned


# ----------------------------------------------------------------------------- orthotropic materials and swelling

def ply(nu23=0.4, **more):
    return {"orthotropic": {"youngs_modulus": ["40 GPa", "10 GPa", "10 GPa"], "poisson_ratio": [0.3, 0.3, nu23],
                            "shear_modulus": ["5 GPa", "5 GPa", "3.4 GPa"], **more}}


TURNED = {"steel": {"axis_1": [0.8, 0.6, 0], "axis_2": [-0.6, 0.8, 0]}}


def orthotropic(size, nu23=0.4, load=DOWN, **physics):
    return solid({"bar": (0, 60, 0, 10, 0, 10)}, {"bar.x0": "fixed"}, {"bar.x1": load}, size, materials={"steel": ply(nu23)}, **physics)


def test_a_bending_hidden_in_a_pull_is_reported():
    """The pull holds the energy, and the bending under it is too small: by 27 % in the bar and 45 % in the plane strip, against second-order cells."""
    bar = lambda *load: solid({"bar": (0, 60, 0, 10, 0, 10)}, {"bar.x0": "fixed"}, {"bar.x1": list(load)}, "5 mm")      # noqa: E731
    for data, true in ((bar("20 MPa", "0 MPa", "1 MPa"), 27), (plate([20, 2], traction=("60 MPa", "1 MPa")), 45)):
        [found] = locking(data)
        assert "of the energy of the uneven part of the strain" in found.message and "smaller element size" in found.message
        assert 0.7*true < float(found.message.split("hold ")[1].split(" %")[0]) < 1.4*true
    # A pull alone is right, and so is a finer mesh.
    assert not locking(bar("20 MPa", "0 MPa", "0 MPa")) and not locking(plate([20, 2], traction=("60 MPa", "0 MPa")))
    assert not locking(plate([200, 20], traction=("60 MPa", "1 MPa")))


def test_a_plate_pushed_in_its_plane_is_told_that_it_can_be_much_more_wrong():
    """Held at both ends and pushed sideways on its top, a plate with a rib moves mostly out of its plane, 0.46 of the true amount, with next to
    no energy: the ratio of the whole is 0.945."""
    boxes = {"plate": (0, 26, 0, 21, 2, 3), "rib": (0, 26, 6, 8, 0, 2)}
    [found] = locking(solid(boxes, {"plate.x0": "fixed", "plate.x1": "fixed"}, {"plate.z1": ["0 MPa", "0.1 MPa", "0 MPa"]}, "0.8 mm"))
    assert "of the elastic energy of a body" in found.message and "can be much more wrong" in found.message
    assert "Deflections come out" not in found.message


def test_a_bent_orthotropic_bar_is_reported():
    data = orthotropic("5 mm")
    [found] = locking(data)
    assert found.path == "mesh.element_size" and "QuadraticMesh3D" in found.message and "plasticity3d" not in found.message
    assert "times stiffer against one strain" not in found.message
    region = next(iter(run(Document.from_dict(copy.deepcopy(data)), verbose=False).mesh.region_names))
    data["physics"]["p"]["material_axes"] = {region: TURNED["steel"]}
    assert locking(data)
    assert not locking(orthotropic("5 mm", load=["1 MPa", "0 MPa", "0 MPa"]))                           # pulled, not bent


def test_an_orthotropic_material_near_its_bound_is_named():
    data = solid({"a": (0, 20, 0, 20, 0, 10)}, {"a.z0": "fixed"}, {"a.z1": DOWN}, "4 mm", materials={"steel": ply(0.95)})
    [found] = locking(data)
    assert "times stiffer against one strain than against any other" in found.message


def swelling(order, elements=2, hours=2000, maximum="40 h", **material):
    """0.5 mm of copper under 1 mm of compound, held at one end: it bends as the compound swells."""
    compound = {"diffusion_coefficient": "1e-12 m^2/s", "saturated_moisture_concentration": "4 kg/m^3",
                "hygroscopic_expansion_coefficient": "2e-4 m^3/kg", **(material or {"youngs_modulus": "24 GPa", "poisson_ratio": 0.3})}
    layers = [{"name": "cu", "thickness": .5, "material": "copper"}, {"name": "emc", "thickness": 1, "material": "compound"}]
    return {"openphysics": "0.3", "name": "strip", "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm", "background": {"material": None},
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": .5, "zmin": 0, "zmax": 1.5},
                "features": [{"name": "s", "type": "layers", "z0": 0, "layers": layers}]}}},
            "materials": {"copper": {"impermeable": True, "youngs_modulus": "120 GPa", "poisson_ratio": .34}, "compound": compound},
            "physics": {"p": {"type": "mechanics.hygrothermal3d", "element_order": order, "initial_relative_humidity": "0 %",
                              "prescribed_relative_humidity": {"z1": "85 %"}, "supports": {"left": "fixed"}}},
            "study": {"type": "transient", "time": {"unit": "h", "values": [0, hours], "maximum_step": maximum}},
            "mesh": {"element_size": f"{1/elements} mm"}}


@pytest.mark.parametrize("material", [{}, ply()])
def test_a_strip_that_bends_as_it_swells_is_reported_on_linear_cells(material):
    first, second = (run(Document.from_dict(swelling(order, **material)), verbose=False) for order in (1, 2))
    down = [np.abs(r.displacement[-1][:, 2]).max() for r in (first, second)]
    assert down[0] < .9*down[1]
    [found] = [d for d in first.doc.diagnostics if d.code == "W-P1-LOCKING"]
    # the check of the mesh before the solve (mesh3d_locking) has told it, so the estimate after it stays silent
    assert "elements across the thickness" in found.message and "use element_order 2" in found.message and not [d for d in second.doc.diagnostics if d.code == "W-P1-LOCKING"]


def test_an_unresolved_uptake_is_told_as_that_and_names_the_bending():
    said = {d.code: d.message for d in run(Document.from_dict(swelling(1, hours=5, maximum="0.1 h")), verbose=False).doc.diagnostics}
    # the strip is thin for its cells, which the check of the mesh says before the solve; the estimate from the stress stays silent
    assert "elements across the thickness" in said["W-P1-LOCKING"] and "stress jumps" not in said["W-P1-LOCKING"]
    assert "bending can come out too small instead: use element_order 2" in said["W-EXPOSURE-MESH"]
    said = {d.code: d.message for d in run(Document.from_dict(swelling(2, hours=5, maximum="0.1 h")), verbose=False).doc.diagnostics}
    assert "largest stress at the surface can be too low" in said["W-EXPOSURE-MESH"] and "element_order" not in said["W-EXPOSURE-MESH"]


def test_uniform_swelling_between_rollers_is_not_reported():
    data = swelling(1)
    data["physics"]["p"]["supports"] = {k: "roller" for k in ("left", "right", "bottom", "top", "z0")}
    assert not locking(data)
