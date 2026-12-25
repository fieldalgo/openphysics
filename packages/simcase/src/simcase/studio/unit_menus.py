# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The units that Studio's pages take for the quantities they write, from the registry the document's reader uses.

``static/workspace-unit-menus.mjs`` is generated: ``python -m simcase.studio.unit_menus --write`` after a menu of ``NAMES``
changes in the registry; ``--check`` exits 1 when the file differs.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

from physmat import units

#: the quantities whose units a page checks before it writes them
NAMES = ("traction", "gauge_pressure", "body_force_density", "youngs_modulus", "shear_modulus", "yield_stress",
         "isotropic_hardening_modulus", "kinematic_hardening_modulus", "linear_expansion_coefficient",
         "thermal_conductivity", "heat_source_density", "volumetric_heat_capacity", "specific_heat_capacity",
         "prescribed_temperature", "initial_temperature", "stress_free_temperature", "ambient_temperature", "temperature",
         "temperature_change", "temperature_gradient", "inward_heat_flux", "heat_transfer_coefficient",
         "prescribed_electric_potential", "electric_potential", "electric_field", "electrical_conductivity", "current",
         "resistance", "frequency", "prescribed_magnetic_vector_potential", "saturation_flux_density",
         "remanent_flux_density", "angular_velocity", "rotation", "force", "mass_density", "dynamic_viscosity",
         "speed_of_sound", "prescribed_acoustic_pressure", "outward_normal_velocity", "specific_acoustic_impedance",
         "prescribed_velocity", "prescribed_displacement", "position", "length", "thickness", "filter_radius",
         "element_size", "diffusion_coefficient", "saturated_moisture_concentration", "hygroscopic_expansion_coefficient",
         "time", "prescribed_pore_pressure", "electrode_potential", "bias_step", "gate_work_function_from_midgap",
         "intrinsic_carrier_concentration", "electron_mobility", "electron_lifetime", "electron_auger_coefficient",
         "permeability", "inward_volumetric_flux", "fluid_source_density", "storage_coefficient")
MENUS = Path(__file__).resolve().parent / "static" / "workspace-unit-menus.mjs"


def _factors() -> dict:
    """{unit: its SI factor} of every unit in the menus of ``NAMES``; degC has the factor of K, and ``OFFSETS`` its zero."""
    return {unit: float(units._UNITS[unit].factor) for name in NAMES for unit in units.quantity(name).menu}


def _offsets() -> dict:
    return {unit: float(units._UNITS[unit].offset) for unit in _factors() if units._UNITS[unit].offset}


def text() -> str:
    """The text of ``workspace-unit-menus.mjs``."""
    rows = [f" {name}:Object.freeze({json.dumps(list(units.quantity(name).menu))})," for name in NAMES]
    return "\n".join(["// Copyright 2026 Yongha Kim (FieldAlgo)", "// SPDX-License-Identifier: Apache-2.0",
                      "// Generated from physmat's registry: python -m simcase.studio.unit_menus --write",
                      "// The units that a document takes for each quantity.", "export const MENUS=Object.freeze({", *rows, "});",
                      "// What one of a unit is in SI, and the SI value of a unit's zero where it is not 0.",
                      f"export const FACTORS=Object.freeze({json.dumps(_factors())});",
                      f"export const OFFSETS=Object.freeze({json.dumps(_offsets())});", ""])


def main(argv) -> int:
    if argv == ["--write"]:
        MENUS.write_text(text(), encoding="utf-8")
        return 0
    if argv == ["--check"]:
        if MENUS.read_text(encoding="utf-8") == text():
            return 0
        print(f"{MENUS.name} is out of date; run python -m simcase.studio.unit_menus --write")
        return 1
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
