# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``shared_factor``: one stiffness and one SuperLU factor for a solve and its capacitance matrix.

Registered before the implementation: every number is that of separate calls, bit for bit (SHA-256), with two and
with three or more conductors, several grounded ones, several dielectrics and conductors that meet at an edge;
one factorization where the held nodes are the same; another mesh or permittivity is refused.
"""
import hashlib

import numpy as np
import pytest

from galerkin import box_mesh
from galerkin import electrostatics3d as es3
from galerkin.core import solve as core_solve
from galerkin.electrostatics3d import ElectrostaticFactor3D, capacitance_matrix_3d, solve_electrostatics_3d

ARRAYS = ("electric_potential", "electric_field", "electric_flux_density", "relative_permittivity",
          "applied_charge", "reaction_charge", "residual_charge")


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a)).tobytes()).hexdigest()


def fingerprint(result):
    return ([sha(getattr(result, name)) for name in ARRAYS] + [sha(result.stored_energy), sha(result.free_charge)]
            + [(k, sha(v)) for k, v in result.charge.items()])


def box():
    """A 1 x 1 x 0.6 m box of three dielectric slabs and its face node sets; faces share their edges."""
    mesh = box_mesh(1.0, 1.0, 0.6, 5, 5, 6)
    x, z = mesh.nodes[:, 0], mesh.nodes[:, 2]
    height = mesh.nodes[mesh.tets].mean(axis=1)[:, 2]
    eps = np.select([height < 0.2, height < 0.4], [2.0, 11.7], 1.0)
    faces = {"bottom": np.flatnonzero(np.isclose(z, 0.0)), "top": np.flatnonzero(np.isclose(z, 0.6)),
             "left": np.flatnonzero(np.isclose(x, 0.0)), "right": np.flatnonzero(np.isclose(x, 1.0))}
    held = set()
    for name, nodes in faces.items():                # a shared edge stays with the first name, as in simcase
        faces[name] = np.array([n for n in nodes.tolist() if n not in held])
        held.update(nodes.tolist())
    return mesh, eps, faces


def count_factors(monkeypatch):
    made = []
    original = core_solve._superlu_factor

    def spy(matrix, dtype, **options):
        made.append(matrix.shape[0])
        return original(matrix, dtype, **options)
    monkeypatch.setattr(core_solve, "_superlu_factor", spy)
    return made


CASES = {"two conductors": ({"bottom": 0.0, "top": 1.0}, ["bottom"]),
         "three conductors": ({"left": -2.0, "bottom": 0.0, "top": 1.0}, ["bottom"]),
         "two of four grounded": ({"left": 0.3, "bottom": 0.0, "top": 5.0, "right": 0.0}, ["right", "bottom"])}


@pytest.mark.parametrize("loss", [0.0, 0.02])
@pytest.mark.parametrize("case", CASES)
def test_the_numbers_are_those_of_separate_calls_with_one_factorization(case, loss, monkeypatch):
    volts, ground = CASES[case]
    mesh, eps, faces = box()
    if loss:
        eps = eps * (1 + 1j * loss)
    solve = {"relative_permittivity": eps, "conductors": {k: (faces[k], v) for k, v in volts.items()}}
    matrix = {"relative_permittivity": eps, "conductors": {k: faces[k] for k in volts if k not in ground},
              "ground": np.concatenate([faces[g] for g in ground])}
    made = count_factors(monkeypatch)
    apart = solve_electrostatics_3d(mesh, **solve), capacitance_matrix_3d(mesh, **matrix)
    assert len(made) == 2
    shared = ElectrostaticFactor3D()
    together = (solve_electrostatics_3d(mesh, **solve, shared_factor=shared),
                capacitance_matrix_3d(mesh, **matrix, shared_factor=shared))
    assert len(made) == 3 and shared.factorizations == 1
    assert fingerprint(together[0]) == fingerprint(apart[0])
    assert sha(together[1]) == sha(apart[1])
    # the other order, and a solve with free charge, use the same factor
    charged = {**solve, "free_charge_density": 1e-9}
    again = ElectrostaticFactor3D()
    assert sha(capacitance_matrix_3d(mesh, **matrix, shared_factor=again)) == sha(apart[1])
    assert (fingerprint(solve_electrostatics_3d(mesh, **charged, shared_factor=again))
            == fingerprint(solve_electrostatics_3d(mesh, **charged)))
    assert again.factorizations == 1


def test_other_held_nodes_get_their_own_factor():
    mesh, eps, faces = box()
    shared = ElectrostaticFactor3D()
    for names in (("bottom", "top"), ("bottom", "right"), ("bottom", "top")):
        spec = {"relative_permittivity": eps, "conductors": {n: (faces[n], float(i)) for i, n in enumerate(names)}}
        assert (fingerprint(solve_electrostatics_3d(mesh, **spec, shared_factor=shared))
                == fingerprint(solve_electrostatics_3d(mesh, **spec)))
    assert shared.factorizations == 2


def test_another_mesh_or_permittivity_is_refused():
    mesh, eps, faces = box()
    conductors = {"bottom": (faces["bottom"], 0.0), "top": (faces["top"], 1.0)}
    shared = ElectrostaticFactor3D()
    solve_electrostatics_3d(mesh, relative_permittivity=eps, conductors=conductors, shared_factor=shared)
    with pytest.raises(ValueError, match="another mesh"):
        solve_electrostatics_3d(box()[0], relative_permittivity=eps, conductors=conductors, shared_factor=shared)
    for other in (2 * eps, eps.astype(complex)):
        with pytest.raises(ValueError, match="another relative_permittivity"):
            capacitance_matrix_3d(mesh, relative_permittivity=other, conductors={"top": faces["top"]},
                                  ground=faces["bottom"], shared_factor=shared)
    for wrong in ({}, True):
        with pytest.raises(TypeError, match="ElectrostaticFactor3D"):
            es3.solve_electrostatics_3d(mesh, relative_permittivity=eps, conductors=conductors, shared_factor=wrong)


@pytest.mark.parametrize("change", ["nodes replaced", "nodes in place", "tetrahedra replaced"])
def test_a_mesh_changed_between_calls_is_refused(change):
    """With the old factor, nodes doubled in place would give half the charge."""
    mesh, eps, faces = box()
    spec = {"relative_permittivity": eps, "conductors": {"bottom": (faces["bottom"], 0.0), "top": (faces["top"], 1.0)}}
    shared = ElectrostaticFactor3D()
    before = solve_electrostatics_3d(mesh, **spec, shared_factor=shared)
    if change == "nodes replaced":
        mesh.nodes = 2 * mesh.nodes
    elif change == "nodes in place":
        mesh.nodes = nodes = np.array(mesh.nodes)
        assert fingerprint(solve_electrostatics_3d(mesh, **spec, shared_factor=shared)) == fingerprint(before)
        nodes *= 2
    else:
        mesh.tets = mesh.tets[::-1].copy()
    with pytest.raises(ValueError, match="before its nodes or tetrahedra changed"):
        solve_electrostatics_3d(mesh, **spec, shared_factor=shared)
    if change != "tetrahedra replaced":
        fresh = solve_electrostatics_3d(mesh, **spec, shared_factor=ElectrostaticFactor3D())
        assert fresh.charge["top"] == pytest.approx(2 * before.charge["top"], rel=1e-12, abs=0)


def test_the_held_matrices_cannot_be_reached_through_the_object():
    mesh, eps, faces = box()
    shared = ElectrostaticFactor3D()
    capacitance_matrix_3d(mesh, relative_permittivity=eps, conductors={"top": faces["top"]}, ground=faces["bottom"],
                          shared_factor=shared)
    counts = [name for name in dir(shared) if not name.startswith("_")]
    assert vars(shared) == {} and counts == ["direct_fallbacks", "factorizations", "hierarchies"]
    assert [getattr(shared, name) for name in counts] == [0, 1, 0]
    with pytest.raises(AttributeError):
        shared.factorizations = 0
