# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The point update of the three small-strain plasticity solvers, chosen by the material properties that are given."""
from ._plasticity3d_common import Body
from ._plasticity_models3d import refuse_inputs

LINEAR = ("isotropic_hardening_modulus", "kinematic_hardening_modulus")
CHABOCHE = ("back_stress_modulus", "back_stress_recovery", "isotropic_saturation_stress", "isotropic_saturation_rate")
DRUCKER_PRAGER = ("friction_angle", "dilation_angle", "cohesion", "cohesion_hardening_modulus", "cone")


def plastic_model(**properties):
    """"j2", "chaboche" or "drucker_prager"; ValueError when the properties that are not None fit none of them. Text is a TypeError."""
    refuse_inputs(**{name: value for name, value in properties.items() if name != "cone"})
    given = {name for name, value in properties.items() if value is not None}
    if given.intersection(DRUCKER_PRAGER):
        if not given.issuperset(DRUCKER_PRAGER[:3]) or given.intersection(("yield_stress", *LINEAR, *CHABOCHE)):
            raise ValueError("Drucker-Prager plasticity needs friction_angle, dilation_angle and cohesion, and takes no yield_stress "
                             "or property of another model")
        return "drucker_prager"
    if "yield_stress" not in given:
        raise ValueError("give yield_stress, or the friction_angle, dilation_angle and cohesion of Drucker-Prager plasticity")
    if not given.intersection(CHABOCHE):
        return "j2"
    if not given.issuperset(CHABOCHE[:2]) or given.intersection(LINEAR):
        raise ValueError("Chaboche plasticity needs back_stress_modulus and back_stress_recovery, and takes no isotropic_hardening_modulus "
                         "or kinematic_hardening_modulus")
    return "chaboche"


def plastic_body(mesh, *, youngs_modulus, poisson_ratio, curved_faces=None, **properties):
    """The solver's own body, without loads."""
    refuse_inputs(youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio)
    kind = plastic_model(**properties)

    def given(name, default=0.0):
        return default if properties.get(name) is None else properties[name]
    if kind == "drucker_prager":
        from .drucker_prager3d import DruckerPragerBody
        return DruckerPragerBody(mesh, youngs_modulus, poisson_ratio, *(properties[name] for name in DRUCKER_PRAGER[:3]),
                                 given("cohesion_hardening_modulus"), given("cone", "compression"), None, None, curved_faces)
    if kind == "chaboche":
        from .chaboche_plasticity3d import ChabocheBody
        return ChabocheBody(mesh, youngs_modulus, poisson_ratio, properties["yield_stress"], *(properties[name] for name in CHABOCHE[:2]),
                            given("isotropic_saturation_stress"), given("isotropic_saturation_rate"), None, None, curved_faces)
    return Body(mesh, youngs_modulus, poisson_ratio, properties["yield_stress"], *(given(name) for name in LINEAR), None, None, curved_faces)
