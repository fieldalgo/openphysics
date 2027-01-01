# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The physics registry: which kind claims a document, and what a new kind needs."""
import copy
import json
from pathlib import Path

import pytest

from simcase import Document, DocumentError, build_mesh, examples, registry, run, schema, solve_point

EXAMPLE_DOCUMENTS = Path(__file__).resolve().parents[2] / "examples" / "simcase"

BUILTIN = {
    "electric_joule": {"electric.steady2d", "joule.steady2d", "joule.temperature2d"},
    "mechanics": {"mechanics.elasticity2d", "mechanics.thermoelastic2d"},
    "thermal.transient2d": {"thermal.transient2d"},
    "thermal.steady2d": {"thermal.steady2d"},
    "prestressed_harmonic3d": {"mechanics.prestressed_harmonic3d"},
    "thermal.steady3d": {"thermal.steady3d"},
    "thermal.transient3d": {"thermal.transient3d"},
    "joule3d": {"joule.steady3d", "joule.transient3d", "electric.steady3d"},
    "mechanics.thermoelastic3d": {"mechanics.thermoelastic3d"},
    "mechanics3d": {"mechanics.elasticity3d", "mechanics.modes3d", "mechanics.buckling3d",
                    "mechanics.harmonic3d", "mechanics.transient3d", "mechanics.vibroacoustic3d"},
    "em.cavity3d": {"em.cavity3d"},
    "em.driven3d": {"em.driven3d"},
    "em.eddy_current_axisymmetric": {"em.eddy_current_axisymmetric"},
    "em.tm0_axisymmetric": {"em.tm0_axisymmetric"},
    "flow2d": {"flow.stokes2d", "flow.navier_stokes2d"},
    "mechanics.transient_thermoelastic3d": {"mechanics.transient_thermoelastic3d"},
    "piezoelectric3d": {"piezoelectric.static3d"},
    "em.electrostatics2d": {"em.electrostatics2d"},
    "em.magnetostatics2d": {"em.magnetostatics2d"},
    "acoustics3d": {"acoustics.pressure3d", "acoustics.modes3d"},
    "flow3d": {"flow.stokes3d", "flow.navier_stokes3d"},
    "em.electrostatics3d": {"em.electrostatics3d"},
    "mechanics_nonlinear3d": {"mechanics.plasticity3d", "mechanics.hyperelasticity3d", "mechanics.contact3d",
                              "mechanics.finite_strain_plasticity3d"},
    "em_induction_heating3d": {"em.induction_heating3d"},
    "piezoelectric_dynamic3d": {"piezoelectric.modes3d", "piezoelectric.harmonic3d"},
    "em_magnetic3d": {"em.magnetostatics3d", "em.eddy_current3d"},
    "topology3d": {"mechanics.topology3d"},
    "em.transient_eddy2d": {"em.transient_eddy2d"},
    "mechanics_shell": {"mechanics.plate2d", "mechanics.shell3d"},
    "rotating_machine2d": {"em.rotating_machine2d", "em.rotating_machine_static2d"},
    "electrochemistry2d": {"electrochemistry.secondary2d", "electrochemistry.tertiary2d"},
    "em.transient_eddy3d": {"em.transient_eddy3d"},
    "porous2d": {"flow.darcy2d", "flow.darcy_transient2d", "mechanics.poroelasticity2d"},
    "frame3d": {"mechanics.frame3d", "mechanics.frame_modes3d", "mechanics.frame_buckling3d"},
    "structural_dynamics3d": {"mechanics.response_spectrum3d", "mechanics.random_vibration3d",
                              "mechanics.prestressed_modes3d", "mechanics.rotating_modes3d"},
    "thermal.conjugate3d": {"thermal.conjugate3d"},
    "transient_flow": {"flow.transient_navier_stokes2d", "flow.transient_navier_stokes3d"},
    "semiconductor2d": {"semiconductor.steady2d"},
    "thermal.conjugate2d": {"thermal.conjugate2d"},
    "tracing3d": {"em.charged_particles3d", "flow.particles3d", "em.rays3d"},
    "thermal_phase_change2d": {"thermal.phase_change2d"},
    "species_transport2d": {"species.transport2d"},
    "phase_field_fracture2d": {"mechanics.phase_field_fracture2d"},
    "thin_film2d": {"flow.thin_film2d"},
    "homogenization": {"mechanics.homogenization2d", "mechanics.homogenization3d",
                       "thermal.homogenization2d", "thermal.homogenization3d"},
    "topology2d": {"mechanics.topology2d"},
    "thermoelectric3d": {"thermoelectric.steady3d", "thermoelectric.transient3d"},
    "moisture3d": {"moisture.transient3d", "mechanics.hygrothermal3d"},
    "cohesive2d": {"mechanics.cohesive2d"},
    "em.electrostatic_actuation2d": {"em.electrostatic_actuation2d"},
    "cohesive3d": {"mechanics.cohesive3d"},
    "em.eddy_current2d": {"em.eddy_current2d"},
    "em.induction_heating_axisymmetric": {"em.induction_heating_axisymmetric"},
    "richards2d": {"flow.richards2d"},
    "crack3d": {"mechanics.crack3d"},
    "mechanics.explicit_dynamics3d": {"mechanics.explicit_dynamics3d"},
    "mechanics_contact2d": {"mechanics.contact2d"},
    "fsi2d": {"fsi.steady2d", "fsi.transient2d"},
    "participating_radiation2d": {"thermal.participating_radiation2d"},
    "acoustics_thermoviscous2d": {"acoustics.thermoviscous2d"},
    "thermal.buoyant2d": {"thermal.buoyant2d"},
    "mhd_duct2d": {"flow.mhd_duct2d"},
    "mhd2d": {"flow.mhd2d"},
    "mhd3d": {"flow.mhd3d"},
    "thermal.transient_buoyant2d": {"thermal.transient_buoyant2d"},
    "em.moving_conductor3d": {"em.moving_conductor3d"},
    "thermal.state_space3d": {"thermal.state_space3d"},
    "mechanics.state_space3d": {"mechanics.state_space3d"},
    "laminate_damage2d": {"mechanics.laminate_damage2d"},
    "em.modes2d": {"em.modes2d"},
    "thermal.buoyant3d": {"thermal.buoyant3d"},
    "elastohydrodynamic_contact": {"mechanics.elastohydrodynamic_contact"},
    "phase_field_fracture3d": {"mechanics.phase_field_fracture3d"},
    "compressible_flow2d": {"flow.compressible2d"},
    "frame_large_displacement3d": {"mechanics.frame_large_displacement3d"},
    "em.transient_electroquasistatic2d": {"em.transient_electroquasistatic2d"},
    "em.electroquasistatic2d": {"em.electroquasistatic2d"},
    "em.transient_electroquasistatic3d": {"em.transient_electroquasistatic3d"},
    "em.electroquasistatic3d": {"em.electroquasistatic3d"},
    "thermal_phase_change3d": {"thermal.phase_change3d"},
    "cyclic_wheel3d": {"mechanics.cyclic_modes3d"},
    "cyclic_wheel_static3d": {"mechanics.cyclic_elasticity3d"},
    "mechanics_shell_modes": {"mechanics.plate_modes2d", "mechanics.plate_buckling2d", "mechanics.shell_modes3d",
                              "mechanics.shell_buckling3d"},
    "shell_large_displacement3d": {"mechanics.shell_large_displacement3d"},
    "mhd_duct_heat2d": {"thermal.mhd_duct2d"},
    "thermal.low_mach_buoyant2d": {"thermal.low_mach_buoyant2d"},
    "vibroacoustic_exterior3d": {"mechanics.vibroacoustic_exterior3d"},
    "thermal.transient_conjugate2d": {"thermal.transient_conjugate2d"},
}


def test_builtin_kinds_have_distinct_precedences():
    # registry.kinds() sorts by precedence alone; a tie would leave the order to import order
    precedences = [k.precedence for k in registry.kinds()]
    assert len(set(precedences)) == len(precedences), precedences


def test_builtin_kinds_claim_each_type_once_in_precedence_order():
    kinds = registry.kinds()
    assert [k.name for k in kinds] == list(BUILTIN)
    assert {k.name: set(k.types) for k in kinds} == BUILTIN
    assert [k.name for k in kinds if k.fallback] == ["em.modes2d"]
    assert registry.physics_types() == frozenset().union(*BUILTIN.values())
    assert schema.PHYSICS_TYPES == set(registry.physics_types())


def test_stage_refusals_keep_their_messages():
    refusals = {k.name: k.stage_refusal for k in registry.kinds()}
    assert refusals == {
        "electric_joule": "{stage} is an EM stage; use run(document) for electric/Joule physics",
        "mechanics": "{stage} is an EM stage; use run(document) for mechanics physics",
        "thermal.transient2d": "{stage} is an EM 2D stage; use run(document) for thermal.transient2d",
        "thermal.steady2d": "{stage} is an EM 2D stage; use run(document) for thermal.steady2d",
        "thermal.steady3d": "{stage} is an EM 2D stage; use run(document) for thermal.steady3d",
        "thermal.transient3d": "{stage} is an EM 2D stage; use run(document) for thermal.transient3d",
        "joule3d": "{stage} is an EM 2D stage; use run(document) for joule.steady3d",
        "mechanics.thermoelastic3d": "{stage} is an EM 2D stage; use run(document) for mechanics.thermoelastic3d",
        "mechanics3d": "{stage} is an EM 2D stage; use run(document) for 3D mechanics",
        "em.cavity3d": "{stage} is a 2D stage; use run(document) for em.cavity3d",
        "em.driven3d": "{stage} is a 2D stage; use run(document) for em.driven3d",
        "em.transient_electroquasistatic2d": "{stage} is not a stage of em.transient_electroquasistatic2d; use run(document)",
        "em.electroquasistatic2d": "{stage} is not a stage of em.electroquasistatic2d; use run(document)",
        "em.transient_electroquasistatic3d": "{stage} is not a stage of em.transient_electroquasistatic3d; use run(document)",
        "em.electroquasistatic3d": "{stage} is not a stage of em.electroquasistatic3d; use run(document)",
        "thermal_phase_change3d": "{stage} is an EM 2D stage; use run(document) for thermal.phase_change3d",
        "thermal.transient_conjugate2d": "{stage} is not a transient conjugate heat stage; use run(document)",
        "em.eddy_current_axisymmetric": "{stage} is an EM 2D stage; use run(document) for em.eddy_current_axisymmetric",
        "em.tm0_axisymmetric": "{stage} is an EM 2D stage; use run(document) for em.tm0_axisymmetric",
        "flow2d": "{stage} is not a flow stage; use run(document) for 2D flow",
        "mechanics.transient_thermoelastic3d":
            "{stage} is an EM 2D stage; use run(document) for mechanics.transient_thermoelastic3d",
        "piezoelectric3d": "{stage} is an EM 2D stage; use run(document) for piezoelectric.static3d",
        "em.electrostatics2d": "{stage} is not an electrostatics stage; use run(document) for em.electrostatics2d",
        "em.magnetostatics2d": "{stage} is not a magnetostatics stage; use run(document) for em.magnetostatics2d",
        "acoustics3d": "{stage} is an EM 2D stage; use run(document) for acoustics.pressure3d and acoustics.modes3d",
        "flow3d": "{stage} is not a flow stage; use run(document) for 3D flow",
        "em.electrostatics3d": "{stage} is not an electrostatics stage; use run(document) for em.electrostatics3d",
        "mechanics_nonlinear3d": "{stage} is an EM 2D stage; use run(document) for 3D mechanics",
        "em_induction_heating3d": "{stage} is an EM 2D stage; use run(document) for em.induction_heating3d",
        "piezoelectric_dynamic3d":
            "{stage} is an EM 2D stage; use run(document) for piezoelectric.modes3d and piezoelectric.harmonic3d",
        "em_magnetic3d": "{stage} is an EM 2D stage; use run(document) for em.magnetostatics3d and em.eddy_current3d",
        "topology3d": "{stage} is an EM 2D stage; use run(document) for mechanics.topology3d",
        "em.transient_eddy2d": "{stage} is not a stage of em.transient_eddy2d; use run(document)",
        "mechanics_shell": "{stage} is an EM 2D stage; use run(document) for mechanics.plate2d and mechanics.shell3d",
        "rotating_machine2d": "{stage} is not a stage of the machine types; use run(document)",
        "electrochemistry2d": "{stage} is not a stage of the electrochemistry types; use run(document)",
        "em.transient_eddy3d": "{stage} is not a stage of em.transient_eddy3d; use run(document)",
        "porous2d": "{stage} is not a stage of the porous-media kinds; use run(document)",
        "frame3d": "{stage} is an EM 2D stage; use run(document) for the frame types",
        "structural_dynamics3d": "{stage} is an EM 2D stage; use run(document) for structural dynamics documents",
        "cyclic_wheel3d": "{stage} is an EM 2D stage; use run(document) for cyclic wheel documents",
        "cyclic_wheel_static3d": "{stage} is an EM 2D stage; use run(document) for cyclic wheel documents",
        "homogenization": "{stage} is an EM 2D stage; use run(document) for homogenization documents",
        "topology2d": "{stage} is an EM 2D stage; use run(document) for mechanics.topology2d",
        "thermoelectric3d": "{stage} is not a stage of the thermoelectric types; use run(document)",
        "frame_large_displacement3d": "{stage} is an EM 2D stage; use run(document) for the frame types",
        "shell_large_displacement3d": "{stage} is an EM 2D stage; use run(document) for "
                                      "mechanics.shell_large_displacement3d",
        "thermal.conjugate2d": "{stage} is not a conjugate heat stage; use run(document)",
        "thermal.conjugate3d": "{stage} is not a conjugate heat stage; use run(document)",
        "transient_flow": "{stage} is not a flow stage; use run(document) for transient flow",
        "semiconductor2d": "{stage} is not a stage of the semiconductor kind; use run(document)",
        "thermal.conjugate2d": "{stage} is not a conjugate heat stage; use run(document)",
        "tracing3d": "{stage} is not a tracing stage; use run(document) for 3D particle and ray tracing",
        "thermal_phase_change2d": "{stage} is an EM 2D stage; use run(document) for thermal.phase_change2d",
        "species_transport2d": "{stage} is not a species stage; use run(document) for species.transport2d",
        "phase_field_fracture2d": "{stage} is not a stage of phase-field fracture documents; use run(document)",
        "phase_field_fracture3d": "{stage} is not a stage of phase-field fracture documents; use run(document)",
        "laminate_damage2d": "{stage} is not a stage of laminate damage documents; use run(document)",
        "thin_film2d": "{stage} is not a thin film stage; use run(document) for flow.thin_film2d",
        "prestressed_harmonic3d": "{stage} is an EM 2D stage; use run(document) for structural dynamics documents",
        "homogenization": "{stage} is an EM 2D stage; use run(document) for homogenization documents",
        "topology2d": "{stage} is an EM 2D stage; use run(document) for mechanics.topology2d",
        "thermoelectric3d": "{stage} is not a stage of the thermoelectric types; use run(document)",
        "moisture3d": "{stage} is an EM 2D stage; use run(document) for the moisture kinds",
        "cohesive2d": "{stage} is an EM 2D stage; use run(document) for mechanics.cohesive2d",
        "crack3d": "{stage} is an EM 2D stage; use run(document) for mechanics.crack3d",
        "em.electrostatic_actuation2d": "{stage} is not an actuation stage; use run(document) for em.electrostatic_actuation2d",
        "em.eddy_current2d": "{stage} is not a stage of em.eddy_current2d; use run(document)",
        "em.induction_heating_axisymmetric":
            "{stage} is not a stage of em.induction_heating_axisymmetric; use run(document)",
        "mechanics.explicit_dynamics3d": "{stage} is an EM 2D stage; use run(document) for mechanics.explicit_dynamics3d",
        "mechanics_contact2d": "{stage} is not a stage of mechanics.contact2d; use run(document)",
        "fsi2d": "{stage} is not a stage of the fluid–structure kinds; use run(document)",
        "participating_radiation2d": "{stage} is an EM 2D stage; use run(document) for thermal.participating_radiation2d",
        "acoustics_thermoviscous2d": "{stage} is not a thermoviscous acoustics stage; use run(document) for "
                                     "acoustics.thermoviscous2d",
        "thermal.buoyant2d": "{stage} is not a buoyant flow stage; use run(document)",
        "vibroacoustic_exterior3d": "{stage} is an EM 2D stage; use run(document) for mechanics.vibroacoustic_exterior3d",
        "richards2d": "{stage} is not a stage of flow.richards2d; use run(document)",
        "thermal.low_mach_buoyant2d": "{stage} is not a low-Mach buoyant flow stage; use run(document)",
        "thermal.transient_buoyant2d": "{stage} is not a transient buoyant flow stage; use run(document)",
        "compressible_flow2d": "{stage} is not a compressible flow stage; use run(document) for flow.compressible2d",
        "em.moving_conductor3d": "{stage} is not a stage of em.moving_conductor3d; use run(document)",
        "mhd_duct2d": "{stage} is an EM 2D stage; use run(document) for flow.mhd_duct2d",
        "mhd2d": "{stage} is an EM 2D stage; use run(document) for flow.mhd2d",
        "mhd3d": "{stage} is an EM 2D stage; use run(document) for flow.mhd3d",
        "mhd_duct_heat2d": "{stage} is an EM 2D stage; use run(document) for thermal.mhd_duct2d",
        "thermal.state_space3d": "{stage} is an EM 2D stage; use run(document) for thermal.state_space3d",
        "mechanics.state_space3d": "{stage} is an EM 2D stage; use run(document) for mechanics.state_space3d",
        "moisture3d": "{stage} is an EM 2D stage; use run(document) for the moisture kinds",
        "cohesive2d": "{stage} is an EM 2D stage; use run(document) for mechanics.cohesive2d",
        "em.electrostatic_actuation2d": "{stage} is not an actuation stage; use run(document) for em.electrostatic_actuation2d",
        "tracing3d": "{stage} is not a tracing stage; use run(document) for 3D particle and ray tracing",
        "elastohydrodynamic_contact": "{stage} is an EM 2D stage; use run(document) for mechanics.elastohydrodynamic_contact",
        "mechanics_shell_modes": "{stage} is an EM 2D stage; use run(document) for the plate and shell modes and "
                                 "buckling types",
        "cohesive3d": "{stage} is an EM 2D stage; use run(document) for mechanics.cohesive3d",
        "em.modes2d": None,
        "thermal.buoyant3d": "{stage} is not a buoyant flow stage; use run(document)",
    }
    assert [k.name for k in registry.kinds() if k.fresh_output] == [
        "electric_joule", "mechanics", "thermal.transient2d", "thermal.steady2d", "prestressed_harmonic3d", "thermal.steady3d",
        "thermal.transient3d", "joule3d", "mechanics.thermoelastic3d", "mechanics3d", "em.driven3d",
        "em.eddy_current_axisymmetric", "em.tm0_axisymmetric", "flow2d", "mechanics.transient_thermoelastic3d",
        "piezoelectric3d", "em.electrostatics2d", "em.magnetostatics2d", "acoustics3d", "flow3d",
        "em.electrostatics3d", "mechanics_nonlinear3d", "em_induction_heating3d", "piezoelectric_dynamic3d",
        "em_magnetic3d", "topology3d", "em.transient_eddy2d", "mechanics_shell", "rotating_machine2d",
        "electrochemistry2d", "em.transient_eddy3d", "porous2d", "frame3d", "structural_dynamics3d",
        "thermal.conjugate3d", "transient_flow", "semiconductor2d", "thermal.conjugate2d", "tracing3d",
        "thermal_phase_change2d", "species_transport2d", "phase_field_fracture2d", "thin_film2d", "homogenization",
        "topology2d", "thermoelectric3d", "moisture3d", "cohesive2d", "em.electrostatic_actuation2d", "cohesive3d",
        "em.eddy_current2d", "em.induction_heating_axisymmetric", "richards2d", "crack3d",
        "mechanics.explicit_dynamics3d", "mechanics_contact2d", "fsi2d", "participating_radiation2d",
        "acoustics_thermoviscous2d", "thermal.buoyant2d", "mhd_duct2d", "mhd2d", "mhd3d",
        "thermal.transient_buoyant2d", "em.moving_conductor3d", "thermal.state_space3d", "mechanics.state_space3d",
        "laminate_damage2d", "thermal.buoyant3d", "elastohydrodynamic_contact", "phase_field_fracture3d",
        "compressible_flow2d", "frame_large_displacement3d",
        "em.transient_electroquasistatic2d", "em.electroquasistatic2d", "em.transient_electroquasistatic3d",
        "em.electroquasistatic3d", "thermal_phase_change3d", "cyclic_wheel3d",
        "cyclic_wheel_static3d", "mechanics_shell_modes", "shell_large_displacement3d", "mhd_duct_heat2d", "thermal.low_mach_buoyant2d",
        "vibroacoustic_exterior3d", "thermal.transient_conjugate2d"]


@pytest.mark.parametrize("types, kind", [
    (["thermal.steady2d", "joule.steady2d"], "electric_joule"),
    (["thermal.steady2d", "mechanics.elasticity2d"], "mechanics"),
    (["mechanics.elasticity2d", "electric.steady2d"], "electric_joule"),
    (["thermal.steady2d", "thermal.transient2d"], "thermal.transient2d"),
    (["em.cavity3d", "thermal.steady2d"], "thermal.steady2d"),
    (["em.modes2d", "em.cavity3d"], "em.cavity3d"),
    (["em.modes2d"], "em.modes2d"),
    (["no.such.type"], "em.modes2d"),
    ([None], "em.modes2d"),
])
def test_first_kind_in_precedence_order_claims_a_mixed_document(types, kind):
    data = {"physics": {f"p{i}": {"type": t} for i, t in enumerate(types)}}
    assert registry.kind_of(data).name == kind


@pytest.mark.parametrize("data", [None, [], {}, {"physics": None}, {"physics": []},
                                  {"physics": {"p": "thermal.steady2d"}}])
def test_malformed_physics_goes_to_the_fallback(data):
    assert registry.kind_of(data).name == "em.modes2d"


def test_kind_of_type():
    assert registry.kind_of_type("joule.temperature2d").name == "electric_joule"
    assert registry.kind_of_type("no.such.type") is None


@pytest.mark.parametrize("path", sorted(EXAMPLE_DOCUMENTS.glob("*.json")), ids=lambda p: p.stem)
def test_every_example_document_is_claimed_by_the_kind_of_its_type(path):
    from simcase import multiphysics
    data = json.loads(path.read_text(encoding="utf-8"))
    if data["openphysics"] == multiphysics.ENVELOPE:
        # a multiphysics document is the multiphysics kind's; each entry is its own kind's
        assert registry.kind_of(data) is multiphysics.KIND
        assert all(registry.kind_of_type(p["type"]).coupling is not None for p in data["physics"].values())
        return
    (physics,) = data["physics"].values()
    assert physics["type"] in registry.kind_of(data).types


#: the format 0.2 cavity_box example as it was before units batch C9 (627eb28), frozen here: no kind
#: reads format 0.2 any more, but the 0.2 reader still names an unknown type
CAVITY_BOX_02 = {
    "openphysics": "0.2", "name": "Vacuum PEC cube, modes near 250 MHz", "units": {"length": "m"},
    "geometry": {"domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1},
                 "background": {"material": "vacuum"}, "shapes": []},
    "physics": {"em1": {"type": "em.cavity3d", "boundary": "pec", "search": "near_target",
                        "target_frequency_hz": 250000000.0, "num_modes": 5}},
    "mesh": {"subdivisions": [6, 6, 6]}, "study": {"type": "single"},
    "results": {"save_fields": True, "plots": False},
}


def test_unknown_type_error_lists_every_registered_type():
    # a type no kind claims is refused at its own path, naming the thirty-four types this release reads
    # (until units batch C11a the format 0.2 reader named them; a 0.2 document is refused by name now)
    data = copy.deepcopy(examples.EXAMPLES["cavity_box"])
    data["physics"]["em1"]["type"] = "no.such.type"
    listed = sorted(registry.physics_types())
    # 49 until the two electrochemistry types, 51 until the three porous-media types, 54 until the three frame types,
    # 57 until mechanics.finite_strain_plasticity3d
    # 65 until the two thermoelectric types
    # 67 until the two conjugate heat types
    # 69 until the two transient flow types
    # 71 until semiconductor.steady2d
    # 72 until mechanics.contact2d
    # 73 until thermal.phase_change2d
    # 74 until mechanics.explicit_dynamics3d
    # 75 until species.transport2d
    # 76 until mechanics.phase_field_fracture2d    # 72 until the two moisture types
    # 77 until flow.thin_film2d
    # 78 until thermal.participating_radiation2d
    # 79 until acoustics.thermoviscous2d
    # 80 until thermal.buoyant2d
    # 81 until the two fsi types
    # 83 until flow.richards2d
    # 84 until thermal.transient_buoyant2d
    # 85 until flow.compressible2d
    # 86 until em.moving_conductor3d
    # 87 until mechanics.laminate_damage2d
    # 88 until the two MHD types
    # 90 until thermal.state_space3d and mechanics.state_space3d
    # 91 until mechanics.frame_large_displacement3d
    # 102 until the four electroquasistatics types
    # 106 until flow.mhd3d
    # 107 until thermal.phase_change3d
    # 108 until mechanics.shell_large_displacement3d
    # 109 until mechanics.cyclic_modes3d
    # 110 until mechanics.cyclic_elasticity3d
    # 114 until mechanics.phase_field_fracture3d
    # modes and buckling types, 94 until mechanics.crack3d
    # modes and buckling types, 82 until mechanics.crack3d, 95 until the 3D delamination one
    # modes and buckling types, 82 until mechanics.crack3d, 83 until the 3D delamination one, 96 until the harmonic response under static
    # load
    # 118 until thermal.low_mach_buoyant2d
    # 119 until thermal.mhd_duct2d
    # 120 until the modes and buckling of plates and shells
    # 124 until mechanics.vibroacoustic_exterior3d
    # 125 until electric.steady3d
    # 126 until thermal.transient_conjugate2d
    # 127 until thermal.buoyant3d
    assert len(listed) == 128
    with pytest.raises(DocumentError) as error:
        Document.from_dict(data)
    assert [(d.code, d.path) for d in error.value.diagnostics] == [("E-VALUE-FORM", "physics.em1.type")]
    assert error.value.diagnostics[0].message == ('"no.such.type" is not one of the physics types this release reads: '
                                                  + ", ".join(f'"{t}"' for t in listed) + ".")
    data = copy.deepcopy(CAVITY_BOX_02)
    data["physics"]["em1"]["type"] = "no.such.type"
    with pytest.raises(DocumentError) as error:
        Document.from_dict(data)
    assert [(d.code, d.path) for d in error.value.diagnostics] == [("E-FORMAT", "openphysics")]


@pytest.mark.parametrize("name", ["thermal_slab", "electric_rectangle", "elastic_plate"])
def test_run_returns_the_result_types_of_the_kind(name):
    doc = Document.from_dict(copy.deepcopy(examples.EXAMPLES[name]))
    assert isinstance(run(doc, verbose=False), registry.kind_of(doc.data).result_types)


@pytest.fixture
def isolated(monkeypatch):
    monkeypatch.setattr(registry, "_KINDS", dict(registry._KINDS))


def test_register_refuses_a_second_claim_and_a_second_fallback(isolated):
    base = next(k for k in registry.kinds() if k.fallback)   # a kind may come after the fallback in precedence
    with pytest.raises(ValueError, match="already claimed"):
        registry.register(registry.PhysicsKind(**{**base.__dict__, "name": "copy", "fallback": False}))
    with pytest.raises(ValueError, match="both the fallback"):
        registry.register(registry.PhysicsKind(**{**base.__dict__, "name": "copy", "types": frozenset()}))
    registry.register(base)                                  # same name: a reload replaces it
    assert next(k for k in registry.kinds() if k.fallback) is base


class _EchoResult:
    def __init__(self, doc):
        self.doc = doc


def _validate_echo(doc):
    if not isinstance(doc.si["physics"]["p"].get("mode_count"), int):
        raise DocumentError("physics.p.mode_count must be a count")


#: what a kind brings to the format 0.3 reader: its physics slots and its own structural defaults
_ECHO_SLOTS = (
    {"pattern": "physics.*{test.echo}.type", "kind": "enum", "values": ["test.echo"], "required": True},
    {"pattern": "physics.*{test.echo}.mode_count", "kind": "quantity", "quantity": "mode_count", "forms": ["BC"]},
    {"pattern": "study", "kind": "override", "default": {"type": "single"},
     "default_reason": "structural default of test.echo"},
)
_ECHO_GEOMETRY = {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1}}


def test_a_new_kind_needs_no_edit_to_schema_runner_or_stages(isolated):
    """A kind registers its validator, runner, summary, result types, stage refusal and physics slots
    (format 0.3; until units batch C11a the kind gave a 0.2 ``defaults`` merge instead of slots)."""
    registry.register(registry.PhysicsKind(
        name="test.echo", types=frozenset({"test.echo"}), precedence=50,
        validate=_validate_echo, run=lambda doc, verbose=True: _EchoResult(doc),
        summary=lambda doc: f"echo count {doc.si['physics']['p']['mode_count']}", result_types=(_EchoResult,),
        stage_refusal="{stage} does not run test.echo", slots=_ECHO_SLOTS))
    doc = Document.from_dict({"openphysics": "0.3", "geometry": _ECHO_GEOMETRY,
                              "physics": {"p": {"type": "test.echo", "mode_count": 2}}})
    assert doc.si["study"] == {"type": "single"}                # the kind's defaults
    assert [d for d in doc.defaults_applied if d["path"] == "study"][0]["reason"] == "structural default of test.echo"
    assert doc.summary() == "echo count 2"
    assert isinstance(run(doc, verbose=False), _EchoResult)
    assert "test.echo" in schema.PHYSICS_TYPES
    with pytest.raises(DocumentError, match="^build_mesh does not run test.echo$"):
        build_mesh(doc)
    with pytest.raises(DocumentError, match="^solve_point does not run test.echo$"):
        solve_point(None, doc.si["physics"]["p"])
    with pytest.raises(DocumentError, match="mode_count must be a count"):
        Document.from_dict({"openphysics": "0.3", "geometry": _ECHO_GEOMETRY, "physics": {"p": {"type": "test.echo"}}})


def test_a_thread_that_asks_while_the_kinds_load_waits_for_all_of_them(monkeypatch):
    """Studio's first two requests after a cold start: the second was told that a supported type does not exist."""
    import threading
    import time

    from simcase import providers
    whole = registry.physics_types()
    real, begun = providers._load, threading.Event()

    def slow():
        registry._KINDS.clear()
        begun.set()
        time.sleep(0.2)
        assert registry.kinds() == ()                         # the loading itself may look: it is not blocked
        real()
    monkeypatch.setattr(providers, "_load", slow)
    monkeypatch.setattr(registry, "_loaded", False)
    monkeypatch.setattr(registry, "_KINDS", dict(registry._KINDS))
    monkeypatch.setattr(registry, "_OWNERS", dict(registry._OWNERS))
    seen = []
    first = threading.Thread(target=registry.kinds)
    first.start()
    assert begun.wait(10)
    second = threading.Thread(target=lambda: seen.append(registry.physics_types()))
    second.start()
    first.join(30)
    second.join(30)
    assert seen == [whole]


def test_no_module_looks_a_kind_up_while_it_is_imported():
    """It would wait for the lock of the loading, which may wait for that import."""
    import subprocess
    import sys
    code = ("import importlib, pkgutil, simcase\nfrom simcase import registry\n"
            "for m in pkgutil.walk_packages(simcase.__path__, 'simcase.'):\n"
            "    if m.name.endswith('__main__'): continue\n"
            "    try: importlib.import_module(m.name)\n"
            "    except ImportError: continue\n"
            "    assert not registry._loaded, m.name\n")
    done = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-2000:]
