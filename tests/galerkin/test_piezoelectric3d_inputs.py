# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.piezoelectric3d: refused inputs and the result surface."""
import numpy as np
import pytest

import piezoelectric3d_cases as cases
from galerkin.mesh3d import box_mesh
from galerkin.piezoelectric3d import Piezoelectric3DResult, solve_piezoelectric_3d

MAT = cases.material(cases.pzt4())
CLAMP = {"z0": (0.0, 0.0, 0.0)}
GROUND = {"ground": ("z0", 0.0)}


def _mesh():
    return box_mesh(1e-3, 1e-3, 1e-3, 1, 1, 2)


def test_result_surface():
    r = solve_piezoelectric_3d(_mesh(), **MAT, electrodes={"ground": ("z0", 0.0), "top": ("z1", None)},
                               prescribed_displacement=CLAMP, traction={"z1": (0.0, 0.0, 1e6)}, element_order=2)
    assert isinstance(r, Piezoelectric3DResult)
    assert r.units["charge"] == "C" and r.units["stored_energy"] == "J" and r.units["stress"] == "Pa"
    assert r.displacement.shape == (len(r.dof_coordinates), 3) and not r.displacement.flags.writeable
    assert r.stress.shape == (r.mesh.num_tets, 6) and r.electric_field.shape == (r.mesh.num_tets, 3)
    assert set(r.charge) == {"ground", "top"} and r.electrode_potential["ground"] == 0.0
    with pytest.raises(AttributeError, match="totals"):
        r.charge_per_depth


@pytest.mark.parametrize("bad, match", [
    (dict(prescribed_displacement={"z0": (0.0, 0.0, None)}), "rigid-body"),
    (dict(prescribed_displacement=None), "rigid-body"),
    (dict(electrodes={"top": ("z1", None)}), "nothing fixes the potential"),
    (dict(electrodes={"a": ("z0", 0.0), "b": ("z0", 1.0)}), "share the node"),
    (dict(electrodes={"ground": ("nope", 0.0)}), "not a tag"),
    (dict(element_order=3), "element_order"),
    (dict(surface_charge_density={"z0": 1e-3}), "electrode 'ground'"),
    (dict(elasticity_tensor=np.eye(6)[:, :5]), r"shape \(6, 6\)"),
    (dict(relative_permittivity=-1.0), "positive definite"),
    (dict(elasticity_tensor={"other": np.eye(6)}), "regions must match"),
])
def test_refused(bad, match):
    kwargs = dict(MAT, electrodes=GROUND, prescribed_displacement=CLAMP)
    kwargs.update(bad)
    with pytest.raises(ValueError, match=match):
        solve_piezoelectric_3d(_mesh(), **kwargs)


def test_text_refused():
    with pytest.raises(TypeError):
        solve_piezoelectric_3d(_mesh(), **dict(MAT, elasticity_tensor="1e9"), electrodes=GROUND,
                               prescribed_displacement=CLAMP)


def test_node_id_supports_and_electrodes():
    """Node-id keys hold single vertices; node-id electrodes take the P2 edge midpoints between their nodes."""
    mesh = _mesh()
    bottom = np.flatnonzero(mesh.nodes[:, 2] == 0.0)
    corner = int(np.flatnonzero(np.all(mesh.nodes == 0.0, axis=1))[0])
    side = int(np.flatnonzero((mesh.nodes[:, 0] == 0) & (mesh.nodes[:, 1] == 1e-3) & (mesh.nodes[:, 2] == 0))[0])
    supports = {"z0": (None, None, 0.0), corner: (0.0, 0.0, None), side: (0.0, None, None)}
    r = solve_piezoelectric_3d(mesh, **MAT, electrodes={"ground": (bottom, 0.0), "top": ("z1", 10.0)},
                               prescribed_displacement=supports, element_order=2)
    assert abs(r.charge["top"] + r.charge["ground"]) <= 1e-10 * abs(r.charge["ground"])
    assert np.max(np.abs(r.reaction_force[:, 2])) > 0
    on_bottom = r.dof_coordinates[:, 2] == 0.0
    assert np.all(r.electric_potential[on_bottom] == 0.0)


def test_modes_and_harmonic_refusals_and_surface():
    from galerkin.piezoelectric3d import solve_piezoelectric_harmonic_3d, solve_piezoelectric_modes_3d
    mesh = _mesh()
    with pytest.raises(ValueError, match="0 V"):
        solve_piezoelectric_modes_3d(mesh, **MAT, mass_density=7500.0, electrodes={"g": ("z0", 1.0)})
    with pytest.raises(ValueError, match="nothing fixes the potential"):
        solve_piezoelectric_modes_3d(mesh, **MAT, mass_density=7500.0, electrodes={"g": ("z0", None)})
    with pytest.raises(ValueError, match="mode_count"):
        solve_piezoelectric_modes_3d(mesh, **MAT, mass_density=7500.0, electrodes=GROUND, mode_count=10 ** 6)
    with pytest.raises(ValueError, match="frequency"):
        solve_piezoelectric_harmonic_3d(mesh, **MAT, mass_density=7500.0, frequency=[-1.0], electrodes=GROUND)
    with pytest.raises(ValueError, match="rigid-body"):
        solve_piezoelectric_harmonic_3d(mesh, **MAT, mass_density=7500.0, frequency=[0.0], electrodes=GROUND)
    modes = solve_piezoelectric_modes_3d(mesh, **MAT, mass_density=7500.0, electrodes=GROUND,
                                         prescribed_displacement=CLAMP, mode_count=2)
    assert modes.units["frequency"] == "Hz" and np.all(np.diff(modes.frequency) >= 0)
    assert modes.mass_normalized_displacement.shape == (2, len(modes.dof_coordinates), 3)
    h = solve_piezoelectric_harmonic_3d(mesh, **MAT, mass_density=7500.0, frequency=[1e3, 2e3],
                                        electrodes={"ground": ("z0", 0.0), "top": ("z1", 1.0)},
                                        prescribed_displacement=CLAMP)
    assert h.displacement.shape == (2, len(h.dof_coordinates), 3) and h.displacement.dtype == complex
    assert h.units["electrode_current"] == "A"
    np.testing.assert_allclose(h.electrode_current["top"], -2j * np.pi * h.frequency * h.charge["top"])
