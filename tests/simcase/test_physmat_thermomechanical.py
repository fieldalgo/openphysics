# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Documents that name physmat's thermal and mechanical records.

T5: a steady heat document with "physmat:copper" and "physmat:fr4_through_thickness"
gives the same temperature and heat flux, bit for bit, as the document with local records
that type the same conductivities. T6: that two-layer wall against the series-resistance
solution. T7: a plane-stress bar with physmat's Ti-6Al-4V modulus and Poisson's ratio
against sigma L / E and -nu sigma W / E. T8: an optical document refuses a record
without an optical model by name.
"""
import copy

import numpy as np
import pytest

import physmat
from simcase import Document, DocumentError, examples, run

T_LEFT, T_RIGHT = 400.0, 300.0
L_COPPER, L_FR4 = 0.010, 0.020                       # m


def wall(copper, fr4, materials=None):
    return {"openphysics": "0.3", "name": "copper on FR-4",
            "geometry": {"length_unit": "mm", "depth": None,
                         "domain": {"xmin": 0.0, "xmax": 30.0, "ymin": 0.0, "ymax": 5.0},
                         "background": {"material": fr4},
                         "shapes": [{"name": "copper_layer", "type": "rect", "x": 0.0, "y": 0.0, "w": 10.0,
                                     "h": 5.0, "material": copper}]},
            "materials": materials or {},
            "physics": {"heat": {"type": "thermal.steady2d", "heat_source_density": "0 W/m^3",
                                 "prescribed_temperature": {"left": f"{T_LEFT!r} K", "right": f"{T_RIGHT!r} K"}}},
            "mesh": {"element_size": "1 mm"}, "study": {"type": "single"},
            "results": {"save_fields": True, "plots": False}}


def k(name):
    return physmat.material(name).property("thermal_conductivity", temperature=293.15)


def test_t5_library_reference_equals_typed_numbers_bit_for_bit():
    library = run(Document.from_dict(wall("physmat:copper", "physmat:fr4_through_thickness")), verbose=False)
    typed = {"cu": {"thermal_conductivity": f"{k('copper')!r} W/(m K)"},
             "fr4": {"thermal_conductivity": f"{k('fr4_through_thickness')!r} W/(m K)"}}
    local = run(Document.from_dict(wall("cu", "fr4", typed)), verbose=False)
    np.testing.assert_array_equal(library.mesh.nodes, local.mesh.nodes)
    np.testing.assert_array_equal(library.temperature, local.temperature)
    np.testing.assert_array_equal(library.heat_flux, local.heat_flux)


@pytest.mark.parametrize("board", ["fr4_through_thickness", "fr4_in_plane"])
def test_t6_two_layer_wall_against_the_series_resistance(board):
    r = run(Document.from_dict(wall("physmat:copper", f"physmat:{board}")), verbose=False)
    k1, k2 = k("copper"), k(board)
    resistance = L_COPPER / k1 + L_FR4 / k2
    flux = (T_LEFT - T_RIGHT) / resistance
    x = r.mesh.nodes[:, 0]
    exact = np.where(x <= L_COPPER, T_LEFT - flux * x / k1, T_RIGHT + flux * (L_COPPER + L_FR4 - x) / k2)
    t_error = np.max(np.abs(r.temperature - exact)) / (T_LEFT - T_RIGHT)
    q_error = np.max(np.abs(r.heat_flux[:, 0] - flux)) / flux
    print(dict(temperature_relative=t_error, flux_relative=q_error, flux=flux))
    assert t_error <= 1e-8 and q_error <= 1e-8
    assert np.max(np.abs(r.heat_flux[:, 1])) <= 1e-8 * flux


def test_t7_bar_with_physmat_elastic_constants_against_the_uniaxial_solution():
    ti = physmat.material("ti6al4v")
    young = ti.property("youngs_modulus", temperature=293.15)
    nu = ti.property("poisson_ratio", temperature=293.15)
    stress = 5e7                                                # Pa
    d = copy.deepcopy(examples.EXAMPLES["elastic_plate"])
    d["physics"]["plate"].update(youngs_modulus=f"{young!r} Pa", poisson_ratio=nu,
                                 traction={"right": [f"{stress!r} Pa", "0 Pa"]})
    r = run(Document.from_dict(d), verbose=False)
    f = r.fields
    xy = f["node_coordinates"]
    exact = np.stack([stress * xy[:, 0] / young, -nu * stress * xy[:, 1] / young], axis=1)
    scale = stress * 0.1 / young                                  # end displacement of the 100 mm bar
    error = np.max(np.abs(f["displacement"] - exact)) / scale
    print(dict(young=young, nu=nu, displacement_relative=error))
    assert error <= 1e-8


def test_t8_optical_document_refuses_a_record_without_an_optical_model():
    d = copy.deepcopy(examples.EXAMPLES["soi_strip"])
    d["geometry"]["shapes"][0]["material"] = "physmat:copper"
    with pytest.raises(DocumentError) as raised:
        Document.from_dict(d)
    assert "without an optical model" in str(raised.value)
