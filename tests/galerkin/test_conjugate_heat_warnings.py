# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.conjugate_heat and conjugate_heat3d say when the mesh does not resolve the temperature.

A stream at 300 K over a plate at 400 K has its exact temperature inside 300 to 400 K. With the default linear
elements and SUPG it falls to 288 K at cell Peclet number 12.5; with quadratic ones to 294.5 K.
"""
import warnings

import numpy as np
import pytest

import conjugate_heat_cases as cases
from galerkin import QuadraticMesh3D
from galerkin.conjugate_heat import ConjugateHeatResolutionWarning, solve_conjugate_heat
from galerkin.conjugate_heat3d import ConjugateHeat3DResolutionWarning, solve_conjugate_heat_3d
from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import box_mesh

STREAM, PLATE, CELLS = 300.0, 400.0, 20
WARNING = {2: ConjugateHeatResolutionWarning, 3: ConjugateHeat3DResolutionWarning}


def stream_over_plate(dim, cell_peclet, order=1, plate=PLATE, **more):
    """1 x 0.5 m (3D: one cell in depth), k = rho_c = 1; cell Peclet number U h / 2."""
    h = 1.0 / CELLS
    if dim == 2:
        mesh, height = rectangle_mesh(1.0, 0.5, CELLS, CELLS // 2), 1
        points = cases.dof_coordinates(mesh, order)
    else:
        mesh, height = box_mesh(1.0, h, 0.5, CELLS, 1, CELLS // 2), 2
        points = mesh.nodes if order == 1 else QuadraticMesh3D.from_mesh(mesh).nodes
    inlet = points[:, 0] < 1e-12
    held = {int(d): STREAM for d in np.flatnonzero(inlet)}
    held |= {int(d): plate for d in np.flatnonzero((points[:, height] < 1e-12) & ~inlet)}
    solve = solve_conjugate_heat if dim == 2 else solve_conjugate_heat_3d
    velocity = (2 * cell_peclet / h,) + (0.0,) * (dim - 1)
    return solve(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0, prescribed_velocity=velocity,
                 prescribed_temperature=held, element_order=order, **more)


def silent(dim, *args, **more):
    with warnings.catch_warnings():
        warnings.simplefilter("error", WARNING[dim])
        return stream_over_plate(dim, *args, **more)


@pytest.mark.parametrize("dim", [2, 3])
def test_linear_elements_above_cell_peclet_1_name_the_number_and_the_cure(dim):
    with pytest.warns(WARNING[dim]) as caught:
        result = stream_over_plate(dim, 12.5)
    assert len(caught) == 1 and caught[0].filename == __file__
    text = str(caught[0].message)
    assert "Peclet number reaches 12.5" in text and "element_order=2" in text
    assert "cells of about 0.004 m" in text                                    # h = 0.05 m over 12.5
    assert f"falls to {result.temperature.min():.6g} K" in text and result.temperature.min() < 290.0


@pytest.mark.parametrize("dim", [2, 3])
def test_a_resolved_layer_is_silent(dim):
    result = silent(dim, 1.0)
    assert result.temperature.min() >= STREAM - 1e-6 * (PLATE - STREAM)


@pytest.mark.parametrize("dim", [2, 3])
def test_quadratic_elements_warn_only_of_the_range(dim):
    with pytest.warns(WARNING[dim], match="below the lowest prescribed or ambient temperature") as caught:
        stream_over_plate(dim, 12.5, order=2)
    assert "linear elements" not in str(caught[0].message)
    silent(dim, 2.0, order=2)


@pytest.mark.parametrize("dim", [2, 3])
def test_a_flow_of_uniform_temperature_and_a_heat_sink_are_silent_about_the_range(dim):
    silent(dim, 50.0, plate=STREAM)
    with pytest.warns(WARNING[dim]) as caught:                                 # a sink may cool below the data
        stream_over_plate(dim, 12.5, heat_source_density=-1.0)
    assert "falls to" not in str(caught[0].message) and "linear elements" in str(caught[0].message)


def test_a_flow_nearly_along_its_isotherms_is_silent_at_cell_peclet_4():
    """V2a at ny = 32: cell Peclet number 4.1, Nusselt number right to 8e-4, 8 % of the range in one cell."""
    c = cases.PLATES
    mesh = cases.plate_mesh(32)
    gradient = c["q"] / (c["rho_c"] * c["U_m"] * c["b"])
    left = {int(i): float(cases.plate_temperature(*mesh.nodes[i])) for i in mesh.boundary["left"]}
    with warnings.catch_warnings():
        warnings.simplefilter("error", ConjugateHeatResolutionWarning)
        result = solve_conjugate_heat(
            mesh, thermal_conductivity=c["k"], volumetric_heat_capacity=c["rho_c"],
            prescribed_velocity=cases.plate_velocity, prescribed_temperature=left,
            inward_heat_flux={"bottom": c["q"], "top": c["q"], "right": c["k"] * gradient})
    assert result.peclet_number.max() > 4.0


def _heated_channel(first_row):
    """Inlet 300 K (without its corners), walls 310 K, Poiseuille flow along cells 30 x 1 long and from first_row high."""
    from galerkin.mesh import Mesh
    import galerkin._electrostatics_p2 as p2
    half = np.concatenate([[0.0], np.geomspace(first_row, 1.0, 20)])
    ys = np.concatenate([half, 2.0 - half[::-1][1:]])
    xs = np.linspace(0.0, 30.0, 31)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    nodes = np.stack([X.ravel(), Y.ravel()], axis=1)
    nx, ny = len(xs) - 1, len(ys) - 1
    node = lambda i, j: i * (ny + 1) + j                                              # noqa: E731
    tris = [t for i in range(nx) for j in range(ny) for t in (
        [node(i, j), node(i + 1, j), node(i + 1, j + 1)], [node(i, j), node(i + 1, j + 1), node(i, j + 1)])]
    edges = {"inlet": np.array([[node(0, j), node(0, j + 1)] for j in range(ny)]),
             "bottom": np.array([[node(i, 0), node(i + 1, 0)] for i in range(nx)]),
             "top": np.array([[node(i, ny), node(i + 1, ny)] for i in range(nx)])}
    mesh = Mesh(nodes, np.array(tris), {k: np.unique(v) for k, v in edges.items()}, edges)
    space = p2.space(mesh)
    inlet = {int(i): 300.0 for i in np.flatnonzero(np.isclose(nodes[:, 0], 0) & (nodes[:, 1] > 0) & (nodes[:, 1] < 2))}
    inlet.update({int(space.edge_dof[(min(a, b), max(a, b))]): 300.0 for a, b in edges["inlet"].tolist()})
    return mesh, {**inlet, "bottom": 310.0, "top": 310.0}


@pytest.mark.parametrize(("stabilization", "flat"), [("supg", True), ("none", False)])
def test_quadratic_supg_in_flat_cells_advises_linear_elements(stabilization, flat):
    # wall cells 1:200 along the flow: P2 SUPG rises to 315.59 K over 310 K walls, P2 without it stays at 310 K;
    # the advice to use quadratic elements would be wrong there (docs/packages/galerkin/conjugate_heat.md, Limits)
    mesh, held = _heated_channel(5e-3)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_conjugate_heat(mesh, thermal_conductivity=1.4e-4, volumetric_heat_capacity=1.0,
                                 prescribed_velocity=lambda x, y: np.stack([1.5 * (1 - (y - 1) ** 2), 0 * y], axis=-1),
                                 prescribed_temperature=held, element_order=2, stabilization=stabilization)
    said = [w.message.outside for w in caught if issubclass(w.category, ConjugateHeatResolutionWarning) and w.message.outside]
    if flat:
        assert np.max(r.temperature) > 315.0
        assert len(said) == 1 and "times longer along the flow" in said[0] and "element_order=1" in said[0]
    else:
        assert np.max(r.temperature) <= 310.0 + 1e-9 and not said
