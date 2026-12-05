# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D natural conditions refused on a boundary edge tag name that tag.

The refusals of core.boundary (heat flux, convection, current, traction) and of the
axisymmetric measure keep their exception type, their cases and their wording; each
now ends with the tag, and a duplicated edge names the tag that already holds it.
"""
import numpy as np
import pytest

from galerkin.elasticity import solve_elasticity
from galerkin.mesh import rectangle_mesh
from galerkin.thermal import solve_steady_heat

INTERIOR = np.array([[1, 4]])          # rectangle_mesh(1, 1, 2, 2): bottom midpoint to centre


def _mesh():
    m = rectangle_mesh(1.0, 1.0, 2, 2)
    assert np.isclose(m.nodes[4], [0.5, 0.5]).all()
    return m


def _heat(m, **natural):
    pins = {int(i): 300.0 for i in m.boundary["left"]}
    return solve_steady_heat(m, thermal_conductivity=1.0, prescribed_temperature=pins, **natural)


def _elastic(m, traction):
    fixed = {(int(i), c): 0.0 for i in m.boundary["left"] for c in (0, 1)}
    return solve_elasticity(m, youngs_modulus=1e9, poisson_ratio=0.3, plane="strain",
                            prescribed_displacement=fixed, traction=traction)


def test_flux_and_convection_on_an_interior_edge_name_the_tag():
    m = _mesh()
    m.boundary_edges["seam"] = INTERIOR
    with pytest.raises(ValueError, match=r"exactly one incident triangle \(inward_heat_flux tag 'seam'\)"):
        _heat(m, inward_heat_flux={"seam": 1.0})
    with pytest.raises(ValueError, match=r"exactly one incident triangle \(convection tag 'seam'\)"):
        _heat(m, convection={"seam": (10.0, 300.0)})


def test_malformed_and_degenerate_selected_edges_name_the_tag():
    m = _mesh()
    m.boundary_edges["flat"] = np.array([1, 2])
    with pytest.raises(ValueError, match=r"nonempty integer \(E,2\) \(inward_heat_flux tag 'flat'\)"):
        _heat(m, inward_heat_flux={"flat": 1.0})
    m.boundary_edges["outside"] = np.array([[2, 100]])
    with pytest.raises(ValueError, match=r"node indices \(convection tag 'outside'\)"):
        _heat(m, convection={"outside": (10.0, 300.0)})


def test_a_duplicated_edge_names_both_tags():
    m = _mesh()
    m.boundary_edges["alias"] = m.boundary_edges["right"][::-1, ::-1].copy()
    edge = sorted(int(i) for i in m.boundary_edges["right"][-1])     # alias's first edge, reversed
    with pytest.raises(ValueError, match=rf"tag duplicates \(inward_heat_flux tag 'alias': edge "
                                         rf"\[{edge[0]}, {edge[1]}\] is already in tag 'right'\)"):
        _heat(m, inward_heat_flux={"right": 1.0, "alias": 2.0})
    same = _mesh()
    same.boundary_edges["twice"] = np.concatenate([same.boundary_edges["top"]] * 2)
    with pytest.raises(ValueError, match=r"\(convection tag 'twice': edge \[\d+, \d+\] is already in tag 'twice'\)"):
        _heat(same, convection={"twice": (10.0, 300.0)})


def test_traction_refusals_name_the_tag():
    m = _mesh()
    m.boundary_edges["seam"] = INTERIOR
    with pytest.raises(ValueError, match=r"exterior triangle edges with one owner \(traction tag 'seam'\)"):
        _elastic(m, {"seam": (1.0, 0.0)})
    m.boundary_edges["alias"] = m.boundary_edges["right"].copy()
    with pytest.raises(ValueError, match=r"duplicate traction edge within or between selected tags "
                                         r"\(traction tag 'alias': edge \[\d+, \d+\] is already in "
                                         r"tag 'right'\)"):
        _elastic(m, {"right": (1.0, 0.0), "alias": (0.0, 1.0)})
    m.boundary_edges["point"] = np.array([[2, 2]])
    with pytest.raises(ValueError, match=r"nonzero length \(traction tag 'point'\)"):
        _elastic(m, {"point": (1.0, 0.0)})
    with pytest.raises(ValueError, match=r"shape \(2,\) \(traction tag 'right'\)"):
        _elastic(m, {"right": (1.0, 0.0, 0.0)})
    with pytest.raises(ValueError, match=r"shape \(Q, 2\) \(traction tag 'right'\)"):
        _elastic(m, {"right": lambda p, n: np.ones(len(p))})


def test_axisymmetric_flux_on_the_axis_names_the_tag():
    m = rectangle_mesh(1.0, 0.6, 6, 4)          # the left side is the axis r = 0
    pins = {int(i): 300.0 for i in m.boundary["right"]}
    kw = dict(thermal_conductivity=3.0, prescribed_temperature=pins, coordinate_system="axisymmetric")
    with pytest.raises(ValueError, match=r"symmetry axis is not permitted \(inward_heat_flux tag 'left'\)"):
        solve_steady_heat(m, inward_heat_flux={"top": 0.0, "left": 1.0}, **kw)
    with pytest.raises(ValueError, match=r"symmetry axis is not permitted \(convection tag 'left'\)"):
        solve_steady_heat(m, inward_heat_flux={"top": 0.0}, convection={"left": (5.0, 300.0)}, **kw)


def test_transient_axisymmetric_convection_on_the_axis_names_the_tag():
    from galerkin.transient_heat import solve_transient_heat
    m = rectangle_mesh(1.0, 0.6, 6, 4)
    pins = {int(i): 300.0 for i in m.boundary["right"]}
    with pytest.raises(ValueError, match="failed at time index 0") as caught:
        solve_transient_heat(m, thermal_conductivity=3.0, volumetric_heat_capacity=1e6, time=[0.0, 1.0],
                             initial_temperature=np.full(len(m.nodes), 300.0), prescribed_temperature=pins,
                             convection={"left": (5.0, 300.0)}, coordinate_system="axisymmetric")
    assert "symmetry axis is not permitted (convection tag 'left')" in str(caught.value.__cause__)
