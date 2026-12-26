# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Fields bound to one P1 mesh, of triangles or of tetrahedra, and their same-mesh transfer.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).
"""
from dataclasses import dataclass

import numpy as np

from ..mesh import Mesh
from ..mesh3d import Mesh3D
from ..core.checks import refuse_live

LOCATIONS = ("node", "element")

_TRIANGLES, _TETRAHEDRA = "galerkin.mesh.Mesh", "galerkin.mesh3d.Mesh3D"


def _frozen(value):
    result = np.array(value, copy=True)
    result.setflags(write=False)
    return result


@dataclass(frozen=True, init=False)
class MeshSignature:
    """Owned read-only copy of what makes two meshes the same for a field.

    Node coordinates, element connectivity in order, and optionally the
    element region indices and region names. Boundary tags are not part of
    the signature: boundary conditions may change between physics.

    The elements are the triangles of a ``galerkin.mesh.Mesh`` (``triangles``;
    ``tets`` is then None) or the tetrahedra of a ``galerkin.mesh3d.Mesh3D``
    (``tets``; ``triangles`` is then None).
    """

    nodes: np.ndarray
    triangles: np.ndarray | None
    regions: np.ndarray | None
    region_names: tuple | None
    tets: np.ndarray | None

    def __init__(self, mesh):
        if isinstance(mesh, Mesh):
            triangles, tets = _frozen(mesh.triangles), None
        elif isinstance(mesh, Mesh3D):
            triangles, tets = None, _frozen(mesh.tets)
        else:
            raise ValueError(f"mesh must be a {_TRIANGLES} or a {_TETRAHEDRA}")
        object.__setattr__(self, "nodes", _frozen(mesh.nodes))
        object.__setattr__(self, "triangles", triangles)
        object.__setattr__(self, "regions", None if mesh.regions is None else _frozen(mesh.regions))
        object.__setattr__(self, "region_names", None if mesh.region_names is None
                           else tuple(mesh.region_names))
        object.__setattr__(self, "tets", tets)

    def matches(self, mesh, *, regions=True):
        """Whether ``mesh`` has exactly these nodes and elements (and regions).

        Coordinates are compared exactly, without tolerance; node and element
        order count. With ``regions=False`` region data is not compared. A mesh
        of the other kind (tetrahedra for a triangle signature, or the reverse)
        raises ValueError, as any object that is not this signature's kind of mesh.
        """
        if self.tets is None:
            if not isinstance(mesh, Mesh):
                raise ValueError(f"mesh must be a {_TRIANGLES}")
            own, other = self.triangles, mesh.triangles
        else:
            if not isinstance(mesh, Mesh3D):
                raise ValueError(f"mesh must be a {_TETRAHEDRA}")
            own, other = self.tets, mesh.tets
        if not np.array_equal(self.nodes, mesh.nodes) or not np.array_equal(own, other):
            return False
        if not regions:
            return True
        regions_match = (self.regions is None and mesh.regions is None) or (
            self.regions is not None and mesh.regions is not None
            and np.array_equal(self.regions, mesh.regions))
        names = None if mesh.region_names is None else tuple(mesh.region_names)
        return regions_match and self.region_names == names


@dataclass(frozen=True, init=False)
class Field:
    """Finite real values at the nodes or elements of one mesh, with a unit.

    The mesh is a ``galerkin.mesh.Mesh`` of P1 triangles or a
    ``galerkin.mesh3d.Mesh3D`` of P1 tetrahedra. ``values`` is a read-only
    float64 copy of shape (N,) at nodes or (M,) at elements (piecewise constant
    per triangle or tetrahedron). ``unit`` is an SI unit string
    such as ``"K"`` or ``"W/m^3"``; it is recorded and carried by ``transfer``,
    never compared, converted or inferred. JAX and PyTorch values are refused
    (TypeError): a field carries NumPy numbers between physics. ``name`` labels
    the values in error messages.
    """

    signature: MeshSignature
    location: str
    unit: str
    values: np.ndarray

    def __init__(self, mesh, values, *, location, unit, name=None):
        if location not in LOCATIONS:
            raise ValueError(f"location must be one of {LOCATIONS}")
        if not isinstance(unit, str) or not unit:
            raise ValueError("unit must be a nonempty SI unit string")
        name = f"{location} field" if name is None else name
        signature = MeshSignature(mesh)
        refuse_live(values, name)
        data = np.asarray(values)
        node = location == "node"
        count = mesh.num_nodes if node else (mesh.num_triangles if signature.tets is None else mesh.num_tets)
        if (data.shape != (count,) or data.dtype.kind not in "iuf"
                or not np.all(np.isfinite(data))):
            raise ValueError(f"{name} must be finite real shape ({'N' if node else 'M'},)")
        data = np.asarray(data, dtype=float)
        if not np.all(np.isfinite(data)):
            raise ValueError(f"{name} exceeds floating-point range")
        object.__setattr__(self, "signature", signature)
        object.__setattr__(self, "location", location)
        object.__setattr__(self, "unit", unit)
        object.__setattr__(self, "values", _frozen(data))

    def on_mesh(self, mesh, *, regions=True, message="field mesh does not match"):
        """Return ``values`` after checking that ``mesh`` is this field's mesh.

        Raises ValueError(``message``) when it is not; see ``MeshSignature.matches``.
        """
        if not self.signature.matches(mesh, regions=regions):
            raise ValueError(message)
        return self.values


def transfer(field, mesh, *, regions=True, message="field mesh does not match"):
    """Carry ``field`` onto ``mesh``: the identity for the same mesh.

    Returns a field bound to ``mesh`` with the same values, location and unit.
    A different mesh raises ValueError(``message``); there is no interpolation
    or projection between meshes.
    """
    if not isinstance(field, Field):
        raise ValueError("field must be a galerkin.coupling.Field")
    return Field(mesh, field.on_mesh(mesh, regions=regions, message=message),
                 location=field.location, unit=field.unit)
