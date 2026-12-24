# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The 3D Maxwell solvers say when a perfectly matched layer has too few cells through its thickness.

The dipole of radiation3d_cases.py in an inner box of 0.4 m (0.1 m cells) with a layer of 0.3 m, divided along its
normal only. Its input power is 16.88, 15.95, 15.82 and 15.69 W with 3, 5, 6 and 8 cells.
"""
import warnings

import numpy as np
import pytest

from galerkin import _maxwell3d_pml
from galerkin.core.spaces import EdgeSpace3D
from galerkin.maxwell3d import AbsorbingLayerWarning, PMLBox, solve_time_harmonic_electric_field_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.radiation3d import solve_edge_current_3d

from magnetostatics3d_cases import gmsh_command, run_geo
from radiation3d_cases import C0, DIPOLE, FREQUENCY, segment_currents

HALF, DEPTH = 0.2, 0.3
EIGHT_CELLS = 15.6929                                              # W, measured with 8 cells through the layer


def dipole(cells, sides=("x0", "x1", "y0", "y1", "z0", "z1"), steps=None):
    """The solve with ``cells`` through the layer on ``sides``; the other sides end at the inner box. ``steps``: where the
    cells end, as parts of the layer's depth (even without it)."""
    steps = np.arange(1, cells + 1)/cells if steps is None else np.asarray(steps)
    inner = np.linspace(-HALF, HALF, 5)
    lines = []
    for axis in "xyz":
        below = [-HALF - DEPTH*steps[::-1]] if axis + "0" in sides else []
        above = [HALF + DEPTH*steps] if axis + "1" in sides else []
        lines.append(np.concatenate([*below, inner, *above]))
    counts = [len(line) - 1 for line in lines]
    mesh = box_mesh(*map(float, counts), *counts)
    index = np.rint(mesh.nodes).astype(int)
    mesh = Mesh3D(np.stack([line[i] for line, i in zip(lines, index.T)], axis=1), mesh.tets,
                  tagged_faces=mesh.tagged_faces)
    rate = 3.0*C0*np.log(1e6)/(2.0*DEPTH)
    layer = PMLBox(lower_corner_position=(-HALF,)*3, upper_corner_position=(HALF,)*3,
                   pml_thickness={s: DEPTH for s in sides}, pml_absorption_rate={s: rate for s in sides})
    return solve_edge_current_3d(mesh, frequency=FREQUENCY, relative_permittivity=1.0,
                                 current=segment_currents(mesh, EdgeSpace3D(mesh), DIPOLE), pml=layer)


def guide(cells, order):
    """A TE10 guide of 20 x 10 mm at 10 GHz ending in a layer of 20 mm with ``cells`` through it."""
    mesh = box_mesh(0.02, 0.01, 0.06, 4, 2, 3*cells)
    layer = PMLBox(lower_corner_position=(0.0, 0.0, 0.0), upper_corner_position=(0.02, 0.01, 0.04),
                   pml_thickness={"z1": 0.02}, pml_absorption_rate={"z1": 1e11})
    return solve_time_harmonic_electric_field_3d(mesh, frequency=10e9, relative_permittivity=1.0, port_faces=["z0"],
                                                 driven_port="z0", pml=layer, element_order=order)


def test_three_cells_are_named_and_the_input_power_is_wrong():
    with pytest.warns(AbsorbingLayerWarning, match="about 3 cells through its thickness on side 'x0'") as caught:
        result = dipole(3)
    assert len(caught) == 1 and caught[0].filename == __file__
    assert abs(result.input_power/EIGHT_CELLS - 1) > 0.05


def test_the_driven_solver_warns_on_linear_elements_only():
    with pytest.warns(AbsorbingLayerWarning, match="on side 'z1'") as caught:
        guide(3, order=1)
    assert len(caught) == 1 and caught[0].filename == __file__
    with warnings.catch_warnings():
        warnings.simplefilter("error", AbsorbingLayerWarning)
        guide(3, order=2)


def test_six_cells_are_silent():
    with warnings.catch_warnings():
        warnings.simplefilter("error", AbsorbingLayerWarning)
        dipole(6, sides=("x1",))
        guide(6, order=1)


def test_a_graded_layer_counts_by_its_largest_cell():
    with pytest.warns(AbsorbingLayerWarning, match="about 2 cells through its thickness on side 'x1'"):
        dipole(6, sides=("x1",), steps=(0.1, 0.2, 0.3, 0.4, 0.5, 1.0))


@pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")
def test_an_unstructured_layer_is_counted_in_cells_of_the_size_asked_for():
    """A Gmsh box of 0.1 m cells: a layer of 0.3 m is reported, one of 0.7 m is not. Its edges, where tetrahedra pass the
    planes of the inner box, do not keep a side from being judged."""
    def judge(depth):
        half, outer = 0.2, 0.2 + depth
        raw = run_geo(f"""SetFactory("OpenCASCADE");
Box(1) = {{{-outer},{-outer},{-outer},{2*outer},{2*outer},{2*outer}}};
Box(2) = {{{-half},{-half},{-half},{2*half},{2*half},{2*half}}};
BooleanFragments{{ Volume{{1}}; Delete; }}{{ Volume{{2}}; Delete; }}
Physical Volume("air") = {{Volume{{:}}}};
""", 0.1)
        mesh = Mesh3D(raw.nodes, raw.tets)
        sides = ("x0", "x1", "y0", "y1", "z0", "z1")
        box = PMLBox(lower_corner_position=(-half,)*3, upper_corner_position=(half,)*3,
                     pml_thickness={s: depth for s in sides}, pml_absorption_rate={s: 1e10 for s in sides})
        _maxwell3d_pml.warn_thin_layer(_maxwell3d_pml.Layer(mesh, box, np.ones(mesh.num_tets)), mesh, stacklevel=2)
    with pytest.warns(AbsorbingLayerWarning, match=r"about (2\.\d|3|3\.\d) cells"):
        judge(0.3)
    with warnings.catch_warnings():
        warnings.simplefilter("error", AbsorbingLayerWarning)
        judge(0.7)
