# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""simcase.result_types(document): the result types the document's physics kind declares.

A public query, so a consumer (Studio's run route) can ask what ``run`` would return for a document
without reaching into the registry. It reads a raw tree with ``Document.from_dict``, so a document no
kind claims ends in the reader's own refusal.
"""
import copy
import json
from pathlib import Path

import pytest

import simcase
from simcase import Document, DocumentError, examples

CARD = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"


def card():
    return json.loads(CARD.read_text(encoding="utf-8"))


def transient_card():
    # the card made a transient document, as tests/simcase/test_thermal_transient3d.py does
    d = card()
    for m, c in {"Si": "1.66e6 J/(m^3 K)", "Si (top)": "1.66e6 J/(m^3 K)", "SiO2": "1.75e6 J/(m^3 K)",
                 "Cu": "3.45e6 J/(m^3 K)"}.items():
        d["materials"][m]["volumetric_heat_capacity"] = c
    d["physics"] = {"heat": {"type": "thermal.transient3d", "initial_temperature": "300 K",
                             "prescribed_temperature": {"z0": "300 K"}, "heat_source_density": {"Si (top)": "1e12 W/m^3"}}}
    d["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 1e-4, 2e-4]}}
    return d


def joule_card():
    # the via card made a Joule document, as tests/simcase/test_joule_steady3d.py does
    d = json.loads((CARD.parent / "model3d-via-slab-3d.json").read_text(encoding="utf-8"))
    d["materials"]["slab"]["electrical_conductivity"] = "1 S/m"
    d["materials"]["copper"]["electrical_conductivity"] = "100 S/m"
    d["physics"] = {"joule": {"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "1 V", "z1": "0 V"},
                              "prescribed_temperature": {"z0": "300 K"}}}
    return d


def _short_cohesive3d():
    # the 3D delamination example with its first two steps: the whole path takes about ten seconds
    d = copy.deepcopy(examples.EXAMPLES["cohesive3d_double_cantilever_beam"])
    path = d["physics"]["peel"]["control_displacement"]
    path["values"] = path["values"][:2]
    return d


#: one document of every registered kind; a kind added later must add its document here
DOCUMENTS = {
    "electric_joule": lambda: examples.EXAMPLES["joule_rectangle"],
    "mechanics": lambda: examples.EXAMPLES["elastic_plate"],
    "thermal.transient2d": lambda: examples.EXAMPLES["transient_thermal_uniform"],
    "thermal.steady2d": lambda: examples.EXAMPLES["thermal_slab"],
    "thermal.steady3d": card,
    "thermal.transient3d": transient_card,
    "joule3d": joule_card,
    "mechanics.thermoelastic3d": lambda: __import__("test_mechanics_thermoelastic3d").card1(),
    "mechanics3d": lambda: __import__("test_mechanics_elasticity3d").card1(),
    "em.cavity3d": lambda: examples.EXAMPLES["cavity_box"],
    "piezoelectric3d": lambda: __import__("json").loads(
        (__import__("pathlib").Path(__file__).resolve().parents[2] / "examples" / "simcase"
         / "piezoelectric_bimorph.json").read_text(encoding="utf-8")),
    "acoustics3d": lambda: __import__("json").loads(
        (__import__("pathlib").Path(__file__).resolve().parents[2] / "examples" / "simcase"
         / "acoustic_duct.json").read_text(encoding="utf-8")),
    "em.driven3d": lambda: __import__("test_em_driven3d").toy(),
    "em.eddy_current_axisymmetric": lambda: __import__("em_axisymmetric_documents").cylinder("1 kHz"),
    "em.tm0_axisymmetric": lambda: __import__("em_axisymmetric_documents").coax_line("30 GHz", "0.1 mm"),
    "moisture3d": lambda: __import__("test_moisture3d_documents").package(),
    "mechanics.transient_thermoelastic3d": lambda: __import__("test_mechanics_transient_thermoelastic3d").card1_transient(),
    "flow2d": lambda: examples.EXAMPLES["flow_channel_post"],
    "em.electrostatics2d": lambda: examples.EXAMPLES["em_electrostatics_two_layer_capacitor"],
    "em.magnetostatics2d": lambda: examples.EXAMPLES["em_magnetostatics_busbar_pair"],
    "flow3d": lambda: examples.EXAMPLES["flow_duct_stokes3d"],
    "em.electrostatics3d": lambda: examples.EXAMPLES["em_electrostatics3d_layered_plate"],
    "mechanics_nonlinear3d": lambda: examples.EXAMPLES["plasticity_bar_cycle"],
    "piezoelectric_dynamic3d": lambda: __import__("json").loads(
        (__import__("pathlib").Path(__file__).resolve().parents[2] / "examples" / "simcase"
         / "piezo_thickness_resonator.json").read_text(encoding="utf-8")),
    "em_induction_heating3d": lambda: __import__("json").loads(
        (__import__("pathlib").Path(__file__).resolve().parents[2] / "examples" / "simcase"
         / "induction_rod_in_solenoid.json").read_text(encoding="utf-8")),
    "em_magnetic3d": lambda: examples.EXAMPLES["magnetostatics_iron_rod_in_solenoid"],
    "mechanics_shell": lambda: examples.EXAMPLES["plate_mindlin_square"],
    "topology2d": lambda: examples.EXAMPLES["topology_cantilever2d"],
    "cohesive2d": lambda: examples.EXAMPLES["cohesive_double_cantilever_beam"],
    "crack3d": lambda: examples.EXAMPLES["surface_crack_plate"],
    "em.electrostatic_actuation2d": lambda: examples.EXAMPLES["em_rippling_layer"],
    "thermal.transient_conjugate2d": lambda: examples.EXAMPLES["transient_conjugate_channel"],
    "em.transient_electroquasistatic2d": lambda: examples.EXAMPLES["em_charging_two_layer_insulation"],
    "em.electroquasistatic2d": lambda: examples.EXAMPLES["em_lossy_bead_axisymmetric"],
    "em.transient_electroquasistatic3d": lambda: examples.EXAMPLES["em_charging_layered_plate3d"],
    "em.electroquasistatic3d": lambda: examples.EXAMPLES["em_electrode_pair3d"],
    "cohesive3d": lambda: _short_cohesive3d(),
    "homogenization": lambda: examples.EXAMPLES["homogenization_layer_stack"],
    "mechanics_shell_modes": lambda: examples.EXAMPLES["plate_modes_square"],
    "em.modes2d": lambda: examples.EXAMPLES["soi_strip"],
    "topology3d": lambda: __import__("json").loads(
        (__import__("pathlib").Path(__file__).resolve().parents[2] / "examples" / "simcase"
         / "topology_cantilever3d.json").read_text(encoding="utf-8")),
    "em.transient_eddy2d": lambda: __import__("json").loads(
        (__import__("pathlib").Path(__file__).resolve().parents[2] / "examples" / "simcase"
         / "transient_eddy_busbar_pair.json").read_text(encoding="utf-8")),
    "em.eddy_current2d": lambda: __import__("test_em_eddy2d").pair(),
    "em.induction_heating_axisymmetric": lambda: __import__("test_em_induction_heating_axisymmetric").rod(),
    "em.transient_eddy3d": lambda: __import__("json").loads(
        (__import__("pathlib").Path(__file__).resolve().parents[2] / "examples" / "simcase"
         / "transient_eddy3d_rod_step.json").read_text(encoding="utf-8")),
    "em.moving_conductor3d": lambda: __import__("json").loads(
        (__import__("pathlib").Path(__file__).resolve().parents[2] / "examples" / "simcase"
         / "moving_conductor3d_rotating_sphere.json").read_text(encoding="utf-8")),
    "electrochemistry2d": lambda: __import__("json").loads(
        (__import__("pathlib").Path(__file__).resolve().parents[2] / "examples" / "simcase"
         / "electrochemistry_secondary_cell.json").read_text(encoding="utf-8")),
    "thermal.conjugate2d": lambda: examples.EXAMPLES["conjugate_chip_channel"],
    "thermal.buoyant2d": lambda: examples.EXAMPLES["buoyant_cavity"],
    "thermal.low_mach_buoyant2d": lambda: examples.EXAMPLES["low_mach_hot_wall_gap"],
    "thermal.transient_buoyant2d": lambda: examples.EXAMPLES["transient_buoyant_cavity"],
    "thermal.state_space3d": lambda: examples.EXAMPLES["state_space_chip_plate"],
    "mechanics.state_space3d": lambda: examples.EXAMPLES["state_space_arm"],
    "thermal.buoyant3d": lambda: examples.EXAMPLES["buoyant_cube3d"],
    "thermal.conjugate3d": lambda: examples.EXAMPLES["conjugate_block_duct3d"],
    "mechanics_contact2d": lambda: examples.EXAMPLES["contact_cylinder_on_block"],
    "thermal_phase_change2d": lambda: examples.EXAMPLES["phase_change_neumann_strip"],
    "thermal_phase_change3d": lambda: __import__("test_phase_change3d_kind").k1_data(),
    "acoustics_thermoviscous2d": lambda: examples.EXAMPLES["thermoviscous_microphone_gap"],
    "vibroacoustic_exterior3d": lambda: examples.EXAMPLES["vibrating_block_in_water"],
    "species_transport2d": lambda: examples.EXAMPLES["species_tubular_reactor"],
    "participating_radiation2d": lambda: examples.EXAMPLES["participating_fibrous_insulation"],
    "rotating_machine2d": lambda: __import__("json").loads(
        (__import__("pathlib").Path(__file__).resolve().parents[2] / "examples" / "simcase"
         / "machine_slotless_4pole.json").read_text(encoding="utf-8")),
    "porous2d": lambda: __import__("json").loads(
        (__import__("pathlib").Path(__file__).resolve().parents[2] / "examples" / "simcase"
         / "porous_terzaghi_column.json").read_text(encoding="utf-8")),
    "frame3d": lambda: __import__("json").loads(
        (__import__("pathlib").Path(__file__).resolve().parents[2] / "examples" / "simcase"
         / "frame_cantilever_tip_load.json").read_text(encoding="utf-8")),
    "cyclic_wheel3d": lambda: examples.EXAMPLES["cyclic_heated_ring_modes"],
    "cyclic_wheel_static3d": lambda: examples.EXAMPLES["cyclic_fan_blade_force"],
    "prestressed_harmonic3d": lambda: __import__("json").loads(
        (Path(__file__).resolve().parents[2] / "examples/simcase/prestressed_harmonic_tension_bar.json").read_text(
            encoding="utf-8")),
    "structural_dynamics3d": lambda: __import__("json").loads(
        (__import__("pathlib").Path(__file__).resolve().parents[2] / "examples" / "simcase"
         / "response_spectrum_cantilever.json").read_text(encoding="utf-8")),
    "thermoelectric3d": lambda: __import__("json").loads(
        (__import__("pathlib").Path(__file__).resolve().parents[2] / "examples" / "simcase"
         / "thermoelectric_generator_leg.json").read_text(encoding="utf-8")),
    "frame_large_displacement3d": lambda: examples.EXAMPLES["frame_lee_large_displacement"],
    "shell_large_displacement3d": lambda: examples.EXAMPLES["shell_roof_snap_through"],
    "transient_flow": lambda: __import__("json").loads(
        (__import__("pathlib").Path(__file__).resolve().parents[2] / "examples" / "simcase"
         / "transient_duct_startup3d.json").read_text(encoding="utf-8")),
    "semiconductor2d": lambda: __import__("json").loads(
        (__import__("pathlib").Path(__file__).resolve().parents[2] / "examples" / "simcase"
         / "semiconductor_pn_diode.json").read_text(encoding="utf-8")),
    "mechanics.explicit_dynamics3d": lambda: __import__("json").loads(
        (__import__("pathlib").Path(__file__).resolve().parents[2] / "examples" / "simcase"
         / "explicit_sphere_indentation.json").read_text(encoding="utf-8")),
    "thin_film2d": lambda: examples.EXAMPLES["thin_film_thrust_pad"],
    "phase_field_fracture2d": lambda: examples.EXAMPLES["phase_field_edge_crack"],
    "laminate_damage2d": lambda: examples.EXAMPLES["laminate_damage_strip"],
    "phase_field_fracture3d": lambda: examples.EXAMPLES["phase_field_edge_crack3d"],
    "fsi2d": lambda: examples.EXAMPLES["fsi_flap_steady"],
    "richards2d": lambda: examples.EXAMPLES["richards_rain_ditch"],
    "compressible_flow2d": lambda: examples.EXAMPLES["compressible_wedge_oblique_shock"],
    "mhd_duct2d": lambda: examples.EXAMPLES["mhd_duct_thick_walls"],
    "mhd2d": lambda: examples.EXAMPLES["mhd_pump2d"],
    "mhd3d": lambda: examples.EXAMPLES["mhd_magnet_exit3d"],
    "mhd_duct_heat2d": lambda: examples.EXAMPLES["mhd_duct_heat_entry"],
    "tracing3d": lambda: copy.deepcopy(examples.EXAMPLES["tracing_electron_gap"]),
    "elastohydrodynamic_contact": lambda: examples.EXAMPLES["ehl_roller_on_flat"],
}


def test_every_registered_kind_answers_its_declared_result_types():
    from simcase import registry       # the test reads the registry; the query is what consumers use
    kinds = registry.kinds()
    assert {k.name for k in kinds} == set(DOCUMENTS), "a registered kind has no document in this test"
    for kind in kinds:
        tree = copy.deepcopy(DOCUMENTS[kind.name]())
        assert simcase.result_types(tree) == kind.result_types, kind.name
        assert simcase.result_types(Document.from_dict(copy.deepcopy(tree))) == kind.result_types, kind.name
    assert simcase.result_types(examples.EXAMPLES["soi_strip"]) == (simcase.RunResult,)


def test_a_document_no_kind_claims_ends_in_the_readers_refusal():
    tree = copy.deepcopy(examples.EXAMPLES["soi_strip"])
    for p in tree["physics"].values():
        p["type"] = "no.such2d"
    with pytest.raises(DocumentError) as reader_says:
        Document.from_dict(copy.deepcopy(tree))
    with pytest.raises(DocumentError) as query_says:
        simcase.result_types(tree)
    assert str(query_says.value) == str(reader_says.value)


def test_it_is_public():
    assert "result_types" in simcase.__all__
