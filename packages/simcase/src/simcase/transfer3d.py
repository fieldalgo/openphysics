# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Field transfer between two tetrahedral meshes of one run (cad_document_v15.md section 9): a thin layer on
galerkin's public ``coupling.transfer3d``, which alone locates the points, integrates and rescales.

``interpolate_nodal3d`` moves a nodal field (a temperature) by galerkin's ``interpolate_p1`` and returns its
``Interpolated`` (exact for a uniform field); ``project_density3d`` moves a density per tetrahedron (a heat
source) by ``transfer_conservative`` and returns its ``Conserved``. ``outside_distance_limit`` is galerkin's: a
number, or {body index: length} in the meshes' units (metres for Studio's meshes), 0 for a body left out. A
point beyond it raises galerkin's ``TransferRefused``, which simcase exports as is. ``plan_transfer3d`` is
galerkin's ``plan_transfer``, for a coupled loop that moves fields between the same two meshes at every
iterate: the points are located once.

``carry_field3d`` is the other case, one mesh for both physics: nothing is interpolated. It hands a field of one
solve to the next through galerkin's coupling layer (``galerkin.coupling.Field`` and ``transfer``), as a multiphysics
document does for a ``same_mesh`` coupling.
"""
from galerkin.coupling import Field, transfer
from galerkin.coupling.transfer3d import TransferRefused, interpolate_p1, plan_transfer, transfer_conservative
from galerkin.mesh3d import Mesh3D

__all__ = ["TransferRefused", "carry_field3d", "interpolate_nodal3d", "plan_transfer3d", "project_density3d"]


def carry_field3d(source, values, target, *, location, unit, name=None):
    """``values`` of the mesh ``source`` as the next solve reads them on ``target``, when both are one mesh.

    ``source`` and ``target`` are meshes of four-node tetrahedra (``galerkin.mesh3d.Mesh3D``). ``location`` is
    ``"node"`` (one value per node, such as a temperature in K) or ``"element"`` (one per tetrahedron, such as a heat
    source in W/m^3); ``unit`` is the SI unit string the field carries, recorded and not converted; ``name`` labels
    the values in an error message. galerkin's ``Field`` takes finite real values of that shape only, and
    ``transfer`` compares the two meshes exactly: nodes, tetrahedra, regions and region names, in order. Returns the
    carried values, a read-only float64 array equal to ``values``. Raises ValueError for a mesh that is not of
    tetrahedra, for values that are not finite or of another shape, for a ``location`` or ``unit`` it does not take,
    and for two meshes that differ; TypeError for JAX and PyTorch values, as ``Field`` does. Between different
    meshes use ``interpolate_nodal3d`` or ``project_density3d``."""
    if not isinstance(source, Mesh3D) or not isinstance(target, Mesh3D):
        raise ValueError("carry_field3d takes two meshes of four-node tetrahedra (galerkin.mesh3d.Mesh3D)")
    return transfer(Field(source, values, location=location, unit=unit, name=name), target).values


def interpolate_nodal3d(source, values, target, *, outside_distance_limit):
    """galerkin's ``interpolate_p1`` of the nodal ``values`` of ``source`` at the nodes of ``target``
    (section 9.2). Returns galerkin's ``Interpolated``."""
    return interpolate_p1(source, values, target, outside_distance_limit=outside_distance_limit)


def project_density3d(source, density, target, *, outside_distance_limit):
    """galerkin's ``transfer_conservative`` of ``density`` (one value per source tetrahedron) onto the
    tetrahedra of ``target`` (section 9.3), rescaled per body. Returns galerkin's ``Conserved``."""
    return transfer_conservative(source, density, target, outside_distance_limit=outside_distance_limit)


def plan_transfer3d(source, target, *, outside_distance_limit, moves="both"):
    """galerkin's ``plan_transfer``: what the plan moves (``moves`` ``"interpolate"``, the target's nodes;
    ``"conserve"``, its quadrature points; ``"both"``) located in ``source`` once; its ``interpolate(values)``
    and ``conserve(density)`` are ``interpolate_nodal3d`` and ``project_density3d`` bit for bit, and a
    one-kind plan refuses exactly as that function would. Raises ``TransferRefused`` here."""
    return plan_transfer(source, target, outside_distance_limit=outside_distance_limit, moves=moves)
