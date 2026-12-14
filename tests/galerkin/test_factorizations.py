# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.factorizations.record_factorizations: the SuperLU factorizations of the 3D electric, transient
heat and elastic solves are noted with their rows and SuperLU's own nnz, only inside the block, and the
solves give the same numbers with and without it."""
import numpy as np
import pytest
import scipy.sparse.linalg

from galerkin.electric3d import solve_steady_electric_3d
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.factorizations import record_factorizations
from galerkin.mesh3d import box_mesh
from galerkin.transient_heat3d import solve_transient_heat_3d


@pytest.fixture
def factored(monkeypatch):
    """The nnz of every SuperLU factor scipy makes in the test, to compare with the notes."""
    made, original = [], scipy.sparse.linalg.splu

    def splu(*args, **kwargs):
        lu = original(*args, **kwargs)
        made.append((lu.shape[0], lu.nnz))
        return lu

    import galerkin._elasticity3d as elastic, galerkin._thermal3d as thermal, galerkin.core.solve as core
    for module in (elastic, thermal, core):
        monkeypatch.setattr(module, "splu", splu)
    return made


def electric(mesh):
    return solve_steady_electric_3d(mesh, electrical_conductivity=3.0,
                                    prescribed_electric_potential={"x0": 1.0, "x1": 0.0})


def test_each_solve_is_noted_once_per_factorization(factored):
    mesh = box_mesh(2, 1, 1, 6, 3, 3)
    x, y, z = mesh.nodes.T
    held = {(int(i), a): 0.0 for a, n in ((0, x == 0), (1, y == 0), (2, z == 0)) for i in np.flatnonzero(n)}
    calls = []
    with record_factorizations(on_factor=lambda rows, nnz: calls.append((rows, nnz))) as notes:
        plain = electric(mesh)
        solve_transient_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=2.0, time=[0, 1, 2, 3],
                                initial_temperature=np.full(mesh.num_nodes, 300.0), heat_source_density=5.0)
        solve_elasticity_3d(mesh, youngs_modulus=100.0, poisson_ratio=0.25, prescribed_displacement=held,
                            traction={"x1": (1.0, 0.0, 0.0)})
    assert [(n["rows"], n["nnz"]) for n in notes] == factored == calls
    assert len(notes) == 3                             # electric, one step size, the elastic direct factor
    assert all(n["nnz"] >= n["rows"] > 0 for n in notes)
    # outside the block nothing is noted, and the numbers do not depend on it
    again = electric(mesh)
    assert len(notes) == 3
    np.testing.assert_array_equal(again.electric_potential, plain.electric_potential)


def test_nested_recorders_both_note_and_the_callback_is_checked():
    mesh = box_mesh(1, 1, 1, 3, 3, 3)
    with record_factorizations() as outer:
        with record_factorizations() as inner:
            electric(mesh)
        electric(mesh)
    assert len(inner) == 1 and len(outer) == 2 and outer[0] == inner[0]
    with pytest.raises(TypeError, match="callable"):
        with record_factorizations(on_factor=3):
            pass
