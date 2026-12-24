"""W-MOVING-THIN on a body that rotates in applied_flux_density across its axis: the warning quotes the spinning
disc's measured errors (+285 %, +74 % and +31 % with one, two and three elements through a 10 mm copper disc of
r 60 mm, against an exact series of the slow limit), which are far above the translating plate's."""
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("compiled kernel required", allow_module_level=True)

from simcase import Document, run  # noqa: E402


def _disc(field, thickness=10, size="12 mm", half=100):
    return {"openphysics": "0.3", "name": "copper disc 10 mm thick spinning in a field",
            "geometry": {"version": 1, "components": {"box": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": -half, "xmax": half, "ymin": -half, "ymax": half, "zmin": -half, "zmax": half},
                "background": {"material": "air"},
                "features": [{"name": "disc", "type": "cylinder", "cx": 0, "cy": 0, "r": 60, "zmin": -thickness / 2,
                              "zmax": thickness / 2, "material": "copper"}]}}},
            "materials": {"copper": {"electrical_conductivity": "5.8e7 S/m"}, "air": {}},
            "physics": {"spin": {"type": "em.moving_conductor3d",
                                 "motion": {"disc": {"region": "disc", "rotation": {
                                     "axis_point": ["0 mm", "0 mm", "0 mm"], "axis_direction": [0, 0, 1],
                                     "angular_velocity": "0.05 rad/s"}}},
                                 "applied_flux_density": field,
                                 "flux_walls": ["x0", "x1", "y0", "y1", "z0", "z1"]}},
            "mesh": {"element_size": size}}


def test_a_disc_spinning_in_a_field_across_its_axis_quotes_the_disc_errors():
    result = run(Document.from_dict(_disc(["1 mT", "0 mT", "0 mT"])), verbose=False)
    (found,) = [w for w in result.warnings if w.code == "W-MOVING-THIN"]
    assert found.path == "physics.spin.motion.disc"
    assert "rotates in applied_flux_density across its axis" in found.message
    assert "+285 % with one element through its thickness, +74 % with two and +31 % with three" in found.message
    assert "about 8 to be within 5 %" in found.message


def test_a_field_along_the_axis_keeps_the_plate_words():
    result = run(Document.from_dict(_disc(["0 mT", "0 mT", "1 mT"])), verbose=False)
    (found,) = [w for w in result.warnings if w.code == "W-MOVING-THIN"]
    assert "across its axis" not in found.message and "+12.2 % with one element" in found.message


def test_a_thick_spinning_cylinder_warns_from_the_potential_error_where_the_count_does_not():
    # r 60 mm, 60 mm long, 15 mm cells: about 4.5 elements through, so the count rule is silent; its loss is +15 %
    # against the exact series, and the quadratic potential's estimate says about 16 %
    result = run(Document.from_dict(_disc(["1 mT", "0 mT", "0 mT"], thickness=60, size="15 mm", half=110)),
                 verbose=False)
    (found,) = [w for w in result.warnings if w.code == "W-MOVING-THIN"]
    assert found.path == "physics.spin.motion.disc"
    assert found.message.startswith("A quadratic potential removes") and "may be about 16% too high" in found.message
    pe = result.summary()["motions"]["disc"]["potential_error"]
    assert pe["status"] == "ok" and 0.15 < pe["relative_excess"] < 0.17

