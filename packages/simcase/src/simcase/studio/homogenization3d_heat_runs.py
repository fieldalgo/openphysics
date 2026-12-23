# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D run of a periodic cell's conductivity: what ``heat3d_runs`` adds for a ``thermal.homogenization3d`` document.

As ``homogenization3d_runs``, with the unit temperature gradients 1 K/m along x, y and z as the menu. Fields:
``temperature_fluctuation`` per node, the periodic part of the temperature (K), and ``heat_flux_magnitude`` per tetrahedron.
The record is ``thermal-homogenization3d-run-v1``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from . import homogenization3d_runs as cell, wave3d_common as w
from .homogenization3d_runs import (EXPORTS, HEAT, MODE_WORDS, MODES, NO_CSV, NO_SUCH_EXPORT, NO_TEMPERATURE,  # noqa: F401
                                    RECORD_FIELDS, ERROR_PATH, at_mode, check_on_mesh, header_lines, held_from, material,
                                    read, size_refusal, solve, studio_words, triangle_tetrahedra, values)

PHYSICS = "thermal.homogenization3d"
RECORD = "thermal-homogenization3d-run-v1"
FIELDS = {"heat_flux_magnitude": ("triangles", "W/m^2", "heat_flux_magnitude_W_m2"),
          "temperature_fluctuation": ("nodes", "K", "temperature_fluctuation_K")}
DEFAULT_FIELD = "heat_flux_magnitude"
UNKNOWN_FIELD = "field: heat_flux_magnitude or temperature_fluctuation"


def write(out: Path, result) -> None:
    s = result.solution
    cell.write_cell(out, result, s.temperature, s.heat_flux, list(result.summary()["component_order"]))


def node_values(view, name: str) -> np.ndarray:
    if name == "temperature_fluctuation":
        return np.asarray(view.node)
    raise KeyError(name)


def tet_values(view, name: str) -> np.ndarray:
    if name == "heat_flux_magnitude":
        return np.linalg.norm(view.tet, axis=1)
    raise KeyError(name)


def probe_values(view, mesh, found) -> dict:
    flux = view.tet[found.tetrahedron]
    return {"case_index": view.mode, "case": view.name,
            "temperature_fluctuation": w.quantity(found.barycentric @ view.node[np.asarray(mesh.tets)[found.tetrahedron]], "K"),
            "heat_flux": {"value": [float(v) for v in flux], "unit": "W/m^2"},
            "heat_flux_magnitude": w.quantity(np.linalg.norm(flux), "W/m^2")}


def record_menu(result, kept, tri_tets) -> tuple[dict, dict]:
    return cell.record_cases(result, kept, tri_tets, "temperature_fluctuation", "heat_flux_magnitude", node_values, tet_values,
                             FIELDS)


def field_of(value) -> str:
    if value is None:
        return DEFAULT_FIELD
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value
