# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``rounding_correction`` in the summaries of ``mechanics.harmonic3d`` and ``mechanics.transient3d``: only when galerkin
corrected a slender body."""
import pytest

from simcase import Document, run


def bar(kind, thickness, **physics):
    """A steel bar 1 m long, clamped at x = 0, under its own weight."""
    component = {"dimension": "3d", "length_unit": "mm", "background": {"material": None},
                 "domain": {"xmin": 0, "xmax": 1000, "ymin": 0, "ymax": thickness, "zmin": 0, "zmax": thickness},
                 "features": [{"name": "bar", "type": "layers", "z0": 0,
                               "layers": [{"name": "steel", "thickness": thickness, "material": "steel"}]}]}
    return {"openphysics": "0.3", "name": "slender bar",
            "geometry": {"version": 1, "components": {"bar": component}},
            "materials": {"steel": {"youngs_modulus": "210 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"}},
            "physics": {"bar": {"type": kind, "supports": {"left": "fixed"},
                                "body_force_density": ["0 N/m^3", "0 N/m^3", "-77000 N/m^3"], **physics}},
            "mesh": {"element_size": f"{thickness} mm"}}


def summary(data):
    return run(Document.from_dict(data), verbose=False).summary()


@pytest.mark.parametrize("thickness, corrected", [(4, True), (40, False)])
def test_the_transient_summary_says_what_a_correction_left(thickness, corrected):
    # the first bending period of the beam is 0.31 s at 4 mm; 20 steps a period
    period = 0.31 * 4 / thickness
    times = {"unit": "s", "values": [period / 20 * k for k in range(9)]}
    data = bar("mechanics.transient3d", thickness)
    data["study"] = {"type": "transient", "time": times}
    found = summary(data)
    assert ("rounding_correction" in found) == corrected
    if corrected:
        left = found["rounding_correction"]
        assert set(left) == {"relative_velocity", "relative_strain_rate"} and 0 < max(left.values()) <= 1e-6


@pytest.mark.parametrize("thickness, corrected", [(2, True), (40, False)])
def test_the_harmonic_summary_says_it_by_frequency(thickness, corrected):
    found = summary(bar("mechanics.harmonic3d", thickness, frequency={"unit": "Hz", "values": [0, 1]}))
    assert ("rounding_correction" in found) == corrected
    if corrected:
        assert len(found["rounding_correction"]) == 2
        for left in filter(None, found["rounding_correction"]):
            assert set(left) == {"relative_displacement", "relative_strain"} and 0 < max(left.values()) <= 1e-6
