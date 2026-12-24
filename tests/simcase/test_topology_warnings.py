# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What topology documents say about a design on elements that are too coarse, and about one that never left the uniform start."""
import numpy as np
import pytest

from simcase import Document, run


def plate(size, traction, length=150, **physics):
    """length x 100 mm, held on the left and loaded on the right; 40 % of the material."""
    entry = {"type": "mechanics.topology2d", "plane": "strain", "prescribed_displacement": {"left": {"x": "0 mm", "y": "0 mm"}},
             "traction": {"right": traction}, "volume_fraction": 0.4, "filter_radius": f"{2*size} mm", **physics}
    return {"openphysics": "0.3", "name": "plate", "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.4}},
            "geometry": {"version": 1, "components": {"part": {
                "dimension": "2d", "length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": length, "ymin": 0, "ymax": 100},
                "background": {"material": "steel"}, "features": []}}},
            "physics": {"design": entry}, "mesh": {"element_size": f"{size} mm"}, "study": {"type": "single"}}


def said(data, code):
    result = run(Document.from_dict(data), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == code]


BEND, PULL = ["0 MPa", "-10 MPa"], ["10 MPa", "0 MPa"]


def test_coarse_elements_are_too_stiff_for_the_design():
    _, [found] = said(plate(20, BEND), "W-P1-LOCKING")
    assert found.path == "mesh.element_size" and "compliance is about" in found.message
    assert not said(plate(5, BEND, iteration_limit=60), "W-P1-LOCKING")[1]
    _, [found] = said(plate(20, BEND, accept={"W-P1-LOCKING": "a first look"}), "W-P1-LOCKING")
    assert found.acknowledged == "a first look"


def strip(**physics):
    data = plate(13.563, PULL, 300.4, plane="stress", volume_fraction=0.247, filter_radius="25.88 mm", **physics)
    data["materials"]["steel"]["poisson_ratio"] = 0.242
    return data


def test_a_pulled_strip_that_stops_at_once():
    result, [found] = said(strip(), "W-DESIGN-UNIFORM")
    assert result.reason == "converged" and result.iteration_count < 10
    assert found.path == "physics.design.relative_tolerance" and "relative_tolerance 0.001 (this run: 0.01)" in found.message
    further, none = said(strip(relative_tolerance=1e-3, iteration_limit=400), "W-DESIGN-UNIFORM")
    assert not none and further.compliance_per_depth[-1] < .5*result.compliance_per_depth[-1]


def test_the_advice_follows_the_reason():
    _, [found] = said(strip(relative_tolerance=5e-4, iteration_limit=2), "W-DESIGN-UNIFORM")
    assert "larger iteration_limit (this run: 2)" in found.message and "it is also possible" in found.message


@pytest.mark.parametrize("change", [{"iteration_limit": 0}, {"penalization_exponent": 1}])
def test_a_uniform_design_that_was_asked_for(change):
    assert not said(strip(**change), "W-DESIGN-UNIFORM")[1]


def test_the_warnings_change_no_array(monkeypatch):
    from simcase import topology2d
    result, _ = said(plate(20, BEND), "W-P1-LOCKING")
    monkeypatch.setattr(topology2d, "flag_design", lambda *args: None)
    before, none = said(plate(20, BEND), "W-P1-LOCKING")
    assert not none
    for name, value in before.arrays().items():
        assert np.array_equal(value, result.arrays()[name]), name


def bar3d(size, traction, **physics):
    """400 mm x 100 mm x 100 mm, held at x = 0 and loaded at the other end."""
    return {"openphysics": "0.3", "name": "bar", "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}},
            "geometry": {"version": 1, "components": {"part": {
                "dimension": "3d", "length_unit": "mm", "domain": {f"{a}{e}": v for a, length in zip("xyz", (400, 100, 100))
                                                                  for e, v in (("min", 0), ("max", length))},
                "background": {"material": "steel"}, "features": []}}},
            "physics": {"design": {"type": "mechanics.topology3d", "supports": {"x0": "fixed"}, "traction": {"x1": traction},
                                   "volume_fraction": 0.4, "filter_radius": f"{2*size} mm", "iteration_limit": 5, **physics}},
            "mesh": {"element_size": f"{size} mm"}, "study": {"type": "single"}}


def test_a_design_and_its_starting_shape_give_one_warning():
    _, [both] = said(bar3d(35, ["0 MPa", "-1 MPa", "0 MPa"]), "W-P1-LOCKING")
    assert both.message.index("too stiff for the final design") < both.message.index("The starting shape is coarse too: the body is 100 mm thick")
    assert "judged by its own strains" not in both.message
    _, [found] = said(bar3d(35, ["0 MPa", "-1 MPa", "0 MPa"], accept={"W-P1-LOCKING": "a first look"}), "W-P1-LOCKING")
    assert found.acknowledged == "a first look"
    # pulled, the design holds no bending: what is left is said of the starting shape
    _, [start] = said(bar3d(35, ["1 MPa", "0 MPa", "0 MPa"], iteration_limit=0), "W-P1-LOCKING")
    assert "the body is 100 mm thick" in start.message and start.message.endswith("the final design is judged by its own strains")
