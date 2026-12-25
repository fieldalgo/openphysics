# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""W2 of the resolution registration (v2.1, section 6): ViscoelasticOutletWarning when an exterior edge with neither
a prescribed velocity nor a traction tag carries outflow (the stress-free end). Gate: the channel without a condition
warns once per solve; with traction={"right": (0, 0)} and with a prescribed outflow it is silent; walls and inflow
edges never warn. traction=(0, 0) is the same free end, so it changes the warning, not the flow."""
import warnings

import numpy as np
import pytest

import galerkin.viscoelastic_flow2d as ve
from galerkin.mesh import Mesh
from stokes_cases import box_mesh

MODEL = ve.OldroydB(polymer_viscosity=0.5, relaxation_time=0.3)
ETA_S = 0.5
INLET = lambda x, y: np.stack([6 * np.asarray(y) * (1 - np.asarray(y)), 0 * np.asarray(x)], -1)   # noqa: E731
WALLS = {"left": INLET, "bottom": (0.0, 0.0), "top": (0.0, 0.0)}


def _solve(mesh, **kwargs):
    c = ve.channel_inflow_conformation(MODEL, solvent_viscosity=ETA_S, width=1.0, mean_velocity=1.0)
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        result = ve.solve_viscoelastic_flow(mesh, model=MODEL, solvent_viscosity=ETA_S, mass_density=0.0,
                                            inflow_conformation={"left": c}, **kwargs)
    return result, [w for w in seen if issubclass(w.category, ve.ViscoelasticOutletWarning)]


def test_a_channel_with_no_condition_at_the_outlet_warns_once():
    result, found = _solve(box_mesh(2.0, 1.0, 8, 4), prescribed_velocity=WALLS)
    assert len(found) == 1, [str(w.message) for w in found]
    message = found[0].message
    assert message.tags == ("right",)
    text = str(message)
    for part in ("'right'", "no condition", "stress-free end", "22 %", "not a general number", "traction",
                 "further downstream"):
        assert part in text, (part, text)
    assert found[0].filename == __file__                    # attributed to the caller's line
    assert result.volumetric_flow_rate_per_depth["right"] > 0


def test_a_zero_traction_is_the_same_end_and_does_not_warn():
    free, _ = _solve(box_mesh(2.0, 1.0, 8, 4), prescribed_velocity=WALLS)
    stated, found = _solve(box_mesh(2.0, 1.0, 8, 4), prescribed_velocity=WALLS, traction={"right": (0.0, 0.0)})
    assert found == []
    assert np.max(np.abs(stated.velocity - free.velocity)) <= 1e-12 * np.max(np.abs(free.velocity))
    assert np.max(np.abs(stated.polymer_stress - free.polymer_stress)) <= 1e-10 * np.max(np.abs(free.polymer_stress))


def test_a_prescribed_outflow_does_not_warn():
    _result, found = _solve(box_mesh(2.0, 1.0, 8, 4), prescribed_velocity=dict(WALLS, right=INLET))
    assert found == []


def test_edges_in_no_tag_are_named():
    mesh = box_mesh(2.0, 1.0, 8, 4)
    edges = {k: v for k, v in mesh.boundary_edges.items() if k != "right"}
    bare = Mesh(mesh.nodes, mesh.triangles, {k: np.unique(v) for k, v in edges.items()}, edges, mesh.regions,
                mesh.region_names)
    _result, found = _solve(bare, prescribed_velocity=WALLS)
    assert len(found) == 1 and found[0].message.tags == (None,)
    assert "edges in no boundary tag" in str(found[0].message)


@pytest.mark.parametrize("g", [9.81, 9810.0])
def test_a_fluid_at_rest_with_a_free_top_does_not_warn(g):
    """The box of the backflow-rounding test: the stress-free top carries a velocity of rounding size only."""
    from galerkin.mesh import rectangle_mesh
    mesh = rectangle_mesh(1.0, 1.0, 4, 4, diagonals="alternating")
    wall = (0.0, 0.0)
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        ve.solve_viscoelastic_flow(mesh, model=ve.OldroydB(polymer_viscosity=0.41, relaxation_time=0.1),
                                   solvent_viscosity=0.59, mass_density=1.0,
                                   prescribed_velocity={"left": wall, "right": wall, "bottom": wall},
                                   body_force_density=(0.0, -g))
    assert not [w for w in seen if issubclass(w.category, ve.ViscoelasticOutletWarning)]
