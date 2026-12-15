# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.piezoelectric3d against stored scikit-fem values (same mesh, same discretization; rows S7 and M4).

The record is an independent scikit-fem 12.0.2 mixed (u, phi) solve, P1 and P2, computed blind from the written
case before the engine existed: a 3 x 2 x 1 mm block, 6 x 4 x 2 Kuhn cells, rotated PZT-4 below z = 0.5 mm and
PZT-5H above, u = 0 on x = 0, the bottom electrode at 0 V, a 100 V top electrode (x <= 1 mm) and a floating one
(x >= 1.5 mm), traction (0, 0, -1e5) Pa on x = 3 mm and surface charge 2e-5 C/m^2 on y = 0. The mesh is
checked first through its canonical SHA-256; values are compared at coordinate keys rounded to 1e-12 m, keys
matched before values. Registered gates (S7): u and phi relative to their max <= 1e-9, charges relative to
max(|Q_ground|, |Q_drive|) <= 1e-9, floating potential relative <= 1e-9. M4: the six lowest frequencies of the
same block (density 7500 kg/m^3, u = 0 on x = 0, ground and drive shorted at 0 V, float open), each relative
<= 1e-8.
"""
from pathlib import Path

import numpy as np
import pytest

import piezoelectric3d_cases as cases
from reference_loader import load_reference
from galerkin.piezoelectric3d import solve_piezoelectric_3d, solve_piezoelectric_modes_3d

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
ELECTRODES = ("ground", "drive", "float")


def _record():
    return load_reference(HERE / "piezoelectric3d_s7_m4.json")


def _materials():
    rotated, _tensors = cases.rotated_pzt4()
    upper = cases.pzt5h()
    return {"elasticity_tensor": {"lower": rotated[0], "upper": upper[0]},
            "piezoelectric_stress_coefficient": {"lower": rotated[1], "upper": upper[1]},
            "relative_permittivity": {"lower": rotated[2], "upper": upper[2]}}


def _rows(points, values):
    keys = np.round(points, 12)
    rows = np.concatenate([keys, np.asarray(values).reshape(len(points), -1)], axis=1)
    return rows[np.lexsort((rows[:, 2], rows[:, 1], rows[:, 0]))]


@pytest.mark.parametrize("order", [1, 2])
def test_s7_stored_skfem_piezoelectric3d(order, record_property):
    ref = _record()
    record, values = ref.record, ref.arrays
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_piezoelectric3d.py"]
    mesh = cases.s7_mesh()
    assert cases.canonical_sha256(mesh) == record["inputs"]["mesh"]["canonical_sha256"]
    r = solve_piezoelectric_3d(mesh, **_materials(), element_order=order,
                               electrodes={"ground": ("z0", 0.0), "drive": ("drive", 100.0), "float": ("float", None)},
                               prescribed_displacement={"x0": (0.0, 0.0, 0.0)}, traction={"x1": (0.0, 0.0, -1e5)},
                               surface_charge_density={"y0": 2e-5})
    stored_u = _rows(values[f"displacement_p{order}"][:, :3], values[f"displacement_p{order}"][:, 3:])
    stored_phi = _rows(values[f"electric_potential_p{order}"][:, :3], values[f"electric_potential_p{order}"][:, 3:])
    mine_u = _rows(r.dof_coordinates, r.displacement)
    mine_phi = _rows(r.dof_coordinates, r.electric_potential)
    assert np.array_equal(mine_u[:, :3], stored_u[:, :3]) and np.array_equal(mine_phi[:, :3], stored_phi[:, :3])
    eu = float(np.max(np.abs(mine_u[:, 3:] - stored_u[:, 3:])) / np.max(np.abs(stored_u[:, 3:])))
    ep = float(np.max(np.abs(mine_phi[:, 3:] - stored_phi[:, 3:])) / np.max(np.abs(stored_phi[:, 3:])))
    q_ref = values[f"charge_p{order}"]
    q = np.array([r.charge[k] for k in ELECTRODES])
    eq = float(np.max(np.abs(q - q_ref)) / max(abs(q_ref[0]), abs(q_ref[1])))
    v_ref = float(values[f"floating_potential_p{order}"][0])
    ev = abs(r.electrode_potential["float"] - v_ref) / abs(v_ref)
    errors = dict(u=eu, phi=ep, charge=eq, floating_potential=ev)
    record_property("errors", errors)
    assert max(errors.values()) <= 1e-9, errors


@pytest.mark.parametrize("order", [1, 2])
def test_m4_stored_skfem_modes3d(order, record_property):
    ref = _record()
    mesh = cases.s7_mesh()
    assert cases.canonical_sha256(mesh) == ref.record["inputs"]["mesh"]["canonical_sha256"]
    r = solve_piezoelectric_modes_3d(mesh, **_materials(), mass_density=7500.0, mode_count=6, element_order=order,
                                     electrodes={"ground": ("z0", 0.0), "drive": ("drive", 0.0),
                                                 "float": ("float", None)},
                                     prescribed_displacement={"x0": (0.0, 0.0, 0.0)})
    stored = ref.arrays[f"frequencies_p{order}"]
    errors = np.abs(r.frequency - stored) / stored
    record_property("errors", dict(frequency=errors.tolist(), residual=r.relative_residual.tolist()))
    assert np.all(errors <= 1e-8), errors
