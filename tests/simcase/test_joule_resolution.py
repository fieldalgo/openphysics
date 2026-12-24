# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SOURCE-RESOLUTION`` and ``W-CONDUCTIVITY-RESOLUTION`` of the steady Joule documents (docs/packages/simcase/
electric_joule.md, "Meshes too coarse for the heat of the current"). The closed form is a bar between two cold ends."""
import copy
import json
import math
import re

import numpy as np
import pytest

from simcase import Document, conductivity_resolution, edge_curvature, run
from simcase.cli import main

LENGTH, WIDTH, SIGMA, KAPPA = 0.1, 0.02, 1e6, 100.0
COLD = {"left": "300 K", "right": "300 K"}


def bar(count, volts, coefficient=None, kind="joule.temperature2d"):
    """A bar of ``count`` elements along the current, both ends at 300 K, the sides insulated."""
    conductivity = f"{SIGMA!r} S/m" if coefficient is None else {
        "model": "linear_resistivity", "reference_conductivity": f"{SIGMA!r} S/m", "reference_temperature": "300 K",
        "resistivity_temperature_coefficient": f"{coefficient!r} 1/K", "valid": {"temperature": ["250 K", "900 K"]}}
    entry = {"type": kind, "electrical_conductivity": conductivity, "thermal_conductivity": f"{KAPPA!r} W/(m K)",
             "prescribed_electric_potential": {"left": f"{volts!r} V", "right": "0 V"}, "prescribed_temperature": COLD}
    if coefficient is not None:
        entry.update(initial_temperature="300 K", iteration={"temperature_tolerance": "1e-8 K", "method": "newton"})
    return {"openphysics": "0.3", "name": "bar", "materials": {}, "physics": {"bar": entry}, "study": {"type": "single"},
            "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": LENGTH, "ymin": 0, "ymax": WIDTH}},
            "mesh": {"subdivision_count": [count, 2]}, "results": {"save_fields": False, "plots": False}}


def told(document, code="W-SOURCE-RESOLUTION"):
    result = run(Document.from_dict(copy.deepcopy(document)), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == code]


def test_a_bar_of_two_elements_is_told_and_the_advised_size_is_right():
    """The current of the closed form: J = m (k sigma / a)^(1/2), V = (2 / m) (J / sigma) tan(m L / 2). Two elements: 18 % too
    much, without a word before."""
    a, m = 0.006, 2 * 1.2 / LENGTH
    density = m * math.sqrt(KAPPA * SIGMA / a)
    volts = 2 / m * density / SIGMA * math.tan(m * LENGTH / 2)
    result, notes = told(bar(2, volts, a))
    current = np.abs(result.fields["reaction_current_per_depth"]).sum() / 2 / WIDTH
    assert current / density > 1.1 and len(notes) == 1 and notes[0].path == "physics.bar.prescribed_electric_potential"
    size = float(re.search(r"elements of about (\S+) m there", notes[0].message)[1])
    result, notes = told(bar(math.ceil(LENGTH / size), volts, a))
    assert np.abs(result.fields["reaction_current_per_depth"]).sum() / 2 / WIDTH == pytest.approx(density, rel=0.01)
    assert not notes


def test_the_estimate_is_the_bend_of_the_closed_form():
    """sigma constant: the temperature is a parabola of height q L^2/(8 k), 1/4 of it is lost in each of two elements, all of it in
    one between two cold ends; elements longer than the bar is thick do not hide it."""
    volts = 0.1
    height = SIGMA * (volts / LENGTH) ** 2 * LENGTH ** 2 / (8 * KAPPA)
    for count, share in ((1, 1.0), (2, 0.25)):
        _result, notes = told(bar(count, volts, kind="joule.steady2d"))
        assert float(re.search(r"by (\S+) K along", notes[0].message)[1]) == pytest.approx(share * height, rel=0.02)
    assert not told(bar(16, volts, kind="joule.steady2d"))[1]


def test_a_film_on_a_plate_is_not_told_for_the_length_of_its_elements():
    """0.1 mm of film on 2 mm of plate, 1 mm elements: the heat leaves through the film's thickness."""
    layers = [("plate", 2.0, "1 S/m", "20 W/(m K)"), ("film", 0.1, "1e6 S/m", "20 W/(m K)")]
    y, shapes, materials = 0.0, [], {}
    for name, thick, sigma, kappa in layers:
        shapes.append({"name": name, "type": "rect", "x": 0, "y": y, "w": 10, "h": thick, "material": name})
        materials[name] = {"electrical_conductivity": sigma, "thermal_conductivity": kappa}
        y += thick
    document = bar(1, 1.0, kind="joule.steady2d")
    document.update(materials=materials, mesh={"element_size": "1 mm"}, geometry={"version": 1, "components": {"c": {
        "dimension": "2d", "length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": y},
        "background": {"material": "plate"}, "features": shapes}}})
    for key in ("electrical_conductivity", "thermal_conductivity"):
        document["physics"]["bar"].pop(key)
    document["physics"]["bar"]["prescribed_temperature"] = {"bottom": "300 K"}
    assert not told(document)[1]


def test_the_conductivity_across_a_steep_temperature_is_told():
    """Weak heat, 300 K below and 800 K above, one element between them: sigma of the mean temperature carries less than the mean."""
    document = bar(1, 1e-3, 0.006)
    document["physics"]["bar"]["prescribed_temperature"] = {"bottom": "300 K", "top": "800 K"}
    document["mesh"]["subdivision_count"] = [5, 1]
    result, notes = told(document, "W-CONDUCTIVITY-RESOLUTION")
    exact = SIGMA * 1e-3 / LENGTH * math.log(1 + 0.006 * 500) / (0.006 * 500) * WIDTH
    off = 1 - np.abs(result.fields["reaction_current_per_depth"]).sum() / 2 / exact
    assert off > 0.05 and notes[0].path == "physics.bar.electrical_conductivity"
    assert float(re.search(r"estimated (\S+) %", notes[0].message)[1]) == pytest.approx(100 * off, rel=0.25)
    document["mesh"]["subdivision_count"] = [10, 6]
    assert not told(document, "W-CONDUCTIVITY-RESOLUTION")[1]


def test_the_points_of_an_element_give_the_mean_of_every_quadratic():
    for corners in (3, 4):
        points = conductivity_resolution.spread(corners)
        assert points.sum(axis=1) == pytest.approx(1.0) and points.min() > 0
        exact = (1 + np.eye(corners)) / (corners * (corners + 1))
        assert points.T @ points / len(points) == pytest.approx(exact, rel=1e-12)


def test_the_result_is_the_same_and_strict_stops_unless_accepted(tmp_path, monkeypatch):
    document = bar(2, 0.1, 0.004)
    model = tmp_path / "m.json"
    model.write_text(json.dumps(document))
    assert main(["run", str(model), "-o", str(tmp_path / "a"), "--strict"]) == 3
    accepted = copy.deepcopy(document)
    accepted["physics"]["bar"]["accept"] = {"W-SOURCE-RESOLUTION": "seen"}
    model.write_text(json.dumps(accepted))
    assert main(["run", str(model), "-o", str(tmp_path / "b"), "--strict"]) == 0
    with_it = told(document)[0]
    monkeypatch.setattr(edge_curvature, "flag", lambda *_a: None)
    monkeypatch.setattr(conductivity_resolution, "flag_electrical", lambda *_a: None)
    without = told(document)[0]
    assert set(with_it.fields) == set(without.fields)
    assert all(np.array_equal(with_it.fields[name], without.fields[name]) for name in without.fields)


def test_a_3d_bar_is_told():
    document = {"openphysics": "0.3", "name": "bar", "study": {"type": "single"}, "results": {"save_fields": False, "plots": False},
                "materials": {"m": {"electrical_conductivity": "1e6 S/m", "thermal_conductivity": "100 W/(m K)"}},
                "geometry": {"version": 1, "components": {"c": {
                    "dimension": "3d", "length_unit": "mm", "domain": dict(xmin=0, xmax=20, ymin=0, ymax=20, zmin=0, zmax=100),
                    "background": {"material": None}, "features": [{"name": "s", "type": "layers", "z0": 0, "layers": [
                        {"name": "body", "thickness": 100, "material": "m"}]}]}}},
                "physics": {"bar": {"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "0.1 V", "z1": "0 V"},
                                    "prescribed_temperature": {"z0": "300 K", "z1": "300 K"}}},
                "mesh": {"element_size": "50 mm"}}
    assert float(re.search(r"by (\S+) K along", told(document)[1][0].message)[1]) == pytest.approx(12.5 / 4, rel=0.05)
    document["mesh"]["element_size"] = "8 mm"
    assert not told(document)[1]


def test_the_bends_of_a_quadratic_temperature_are_exact_beside_convection_and_a_flux(monkeypatch):
    """T = T0 + b x - q x^2/(2 k) between a face with a heat flux and one with convection: quadratic elements hold it, so the bend
    of every edge is q dx^2/(8 k), dx its length along x, on the two faces as inside."""
    from types import SimpleNamespace

    from galerkin import box_mesh
    monkeypatch.setattr(edge_curvature, "RESIDUAL", 1e-12)
    k, q, flux, h, ambient, length = 3.0, 5e5, 2e4, 400.0, 290.0, 0.02
    solid = box_mesh(length, 0.01, 0.03, 4, 2, 3)
    x, y = (g.ravel() for g in np.meshgrid(np.linspace(0, length, 5), np.linspace(0, 0.01, 4), indexing="ij"))
    corner = np.array([4 * i + j for i in range(4) for j in range(3)])
    flat = SimpleNamespace(nodes=np.column_stack([x, y]), triangles=np.vstack([
        np.column_stack([corner, corner + 4, corner + 5]), np.column_stack([corner, corner + 5, corner + 1])]))
    ends = {"x0": np.array([[0, 1], [2, 1], [2, 3]]), "x1": 16 + np.array([[1, 0], [1, 2], [2, 3]])}
    for mesh, tagged, cells in ((solid, solid.tagged_faces, solid.tets), (flat, ends, flat.triangles)):
        at = np.asarray(mesh.nodes)[:, 0]
        end = ambient + (flux + q * length) / h                             # all the heat leaves through x1
        temperature = end + flux / k * (length - at) + q * (length ** 2 - at ** 2) / (2 * k)
        natural = edge_curvature.natural_faces(tagged, {"inward_heat_flux": {"x0": flux}, "convection": {"x1": (h, ambient)}})
        edges, bend = edge_curvature.edge_bends(mesh, np.full(len(cells), k), np.full(len(cells), q), temperature, [], natural)
        assert bend == pytest.approx(q * (at[edges[:, 0]] - at[edges[:, 1]]) ** 2 / (8 * k), rel=1e-8, abs=1e-8 * q * length ** 2 / k)


def test_the_means_over_a_face_are_those_of_a_fine_grid():
    count = 200
    i, j = (g.ravel() for g in np.meshgrid(np.arange(count), np.arange(count), indexing="ij"))
    centres = np.concatenate([np.column_stack([i + 1 / 3, j + 1 / 3])[i + j < count], np.column_stack([i + 2 / 3, j + 2 / 3])[i + j < count - 1]])
    face = np.column_stack([centres, count - centres.sum(axis=1)]) / count
    side = (np.arange(count) + 0.5) / count
    for points in (face, np.column_stack([side, 1 - side])):
        corners = points.shape[1]
        for which in ((0, 1), (0, 1, 1), (0, 1, 0, 1), (0, 1, corners - 1), (0, 1, 0, corners - 1)):
            assert edge_curvature._mean(corners, *which) == pytest.approx(points[:, list(which)].prod(axis=1).mean(), rel=1e-3)


def wire(count, coefficient=1.0):
    """50 x 2 x 2 mm between two ends at 300 K, one element thick, its sides in air."""
    air = {"heat_transfer_coefficient": f"{coefficient} W/(m^2 K)", "ambient_temperature": "300 K"}
    return {"openphysics": "0.3", "name": "wire", "study": {"type": "single"}, "results": {"save_fields": False, "plots": False},
            "materials": {"m": {"electrical_conductivity": "1e6 S/m", "thermal_conductivity": "100 W/(m K)"}},
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm", "domain": dict(xmin=0, xmax=2, ymin=0, ymax=2, zmin=0, zmax=50),
                "background": {"material": None}, "features": [{"name": "s", "type": "layers", "z0": 0, "layers": [
                    {"name": "body", "thickness": 50, "material": "m"}]}]}}},
            "physics": {"bar": {"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "0.05 V", "z1": "0 V"},
                                "prescribed_temperature": {"z0": "300 K", "z1": "300 K"},
                                "convection": {side: air for side in ("left", "right", "bottom", "top")}}},
            "mesh": {"element_size": f"{50 / count!r} mm"}}


def test_a_wire_in_air_is_told():
    """Every edge of a wire one element thick lies on a surface with convection. The rise is the fin's, q/(h P/A) (1 - 1/cosh(m L/2))."""
    result, notes = told(wire(2))
    source, m = 1e6 * (0.05 / 0.05) ** 2, math.sqrt(1.0 * 4 / 0.002 / 100)
    rise = source * 0.002 / 4 * (1 - 1 / math.cosh(m * 0.025))
    middle = np.interp(0.0125, [0, 0.025], [300, float(result.temperature.max())])
    exact = 300 + source * 0.002 / 4 * (1 - math.cosh(m * 0.0125) / math.cosh(m * 0.025))
    assert (exact - middle) / rise > 0.2 and len(notes) == 1
    assert float(re.search(r"by (\S+) K along", notes[0].message)[1]) == pytest.approx(exact - middle, rel=0.03)
    size = float(re.search(r"elements of about (\S+) m there", notes[0].message)[1])
    assert not told(wire(math.ceil(0.05 / size)))[1]


def test_a_named_selection_with_convection_runs():
    """It stopped with a KeyError after the solve: the check read the faces of the mesh without the document's names."""
    document = wire(2)
    component, physics = document["geometry"]["components"]["c"], document["physics"]["bar"]
    component.update(background={"material": "m"}, features=[
        {"name": "half", "type": "box", "xmin": 0, "xmax": 2, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 25, "material": "m"}])
    component["selections"] = {"air": {"boundary": {"any": ["domain.x0", "domain.x1", "domain.y0", "domain.y1"]}},
                               "ends": {"boundary": {"any": ["domain.z0", "domain.z1"]}}}
    physics.update(prescribed_electric_potential={"domain.z0": "0.05 V", "domain.z1": "0 V"}, prescribed_temperature={"ends": "300 K"},
                   convection={"air": physics["convection"]["left"]})
    source, m = 1e6, math.sqrt(1.0 * 4 / 0.002 / 100)
    exact = 300 + source * 0.002 / 4 * (1 - 1 / math.cosh(m * 0.025))
    assert float(told(document)[0].temperature.max()) == pytest.approx(exact, abs=0.05)


def test_the_advised_size_is_that_of_the_cells():
    """Square cells with heat to one side: the worst edge is a diagonal, and the size is a cell's side, right at once."""
    def slab(count):
        document = bar(1, 0.1, kind="joule.steady2d")
        document["physics"]["bar"]["prescribed_temperature"] = {"left": "300 K", "right": "300 K", "bottom": "300 K", "top": "300 K"}
        document["mesh"]["subdivision_count"] = [5 * count, count]
        return document
    note = told(slab(2))[1][0].message
    size, share, long = (float(re.search(words, note)[1]) for words in (r"about (\S+) m there", r"(\S+) % of the", r"\((\S+) m long"))
    assert long == pytest.approx(math.sqrt(2) * WIDTH / 2, rel=0.01)
    assert size == pytest.approx(WIDTH / 2 / (1.5 * math.sqrt(share / 1.5)), rel=0.05)
    assert not told(slab(math.ceil(WIDTH / size)))[1]
