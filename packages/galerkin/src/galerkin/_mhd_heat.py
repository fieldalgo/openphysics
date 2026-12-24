# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The heat that a liquid-metal flow makes, W/m^3 at points of its triangles, for the results of ``galerkin.mhd`` and
``galerkin.mhd_duct``. Package-private.

A result keeps one of the two records below: what the solve knew and the public fields do not say. The square of the
mean current of a triangle, which the results do give, is too small a heat. The field is kept as the numbers it had at
the solve: a callback may answer differently later, and an array may be changed.
"""
from dataclasses import dataclass
import numpy as np

from . import _p2_geometry as _p2
from ._mhd_duct_common import DuctBoundary
from .core.checks import readonly_copy
from .core.quadrature import triangle_symmetric_rule

#: three Gauss points of an edge of length 1: weights, and the shapes and slopes of its start, end and middle
_GAUSS = 0.5+0.5*np.sqrt(0.6)*np.array([-1.0, 0.0, 1.0])
EDGE_WEIGHTS = np.array([5.0, 8.0, 5.0])/18
EDGE_SHAPES = np.stack([(1-_GAUSS)*(1-2*_GAUSS), _GAUSS*(2*_GAUSS-1), 4*_GAUSS*(1-_GAUSS)], axis=1)
_EDGE_SLOPES = np.stack([4*_GAUSS-3, 4*_GAUSS-1, 4-8*_GAUSS], axis=1)


def refuse_non_flags(**flags):
    for name, value in flags.items():
        if not isinstance(value, (bool, np.bool_)):
            raise ValueError(f"{name} must be True or False")


def heat_rule(mesh):
    """The barycentric points at which ``galerkin.conjugate_heat`` takes a source."""
    return _p2.affine_geometry(mesh)[2]


def duct_rule():
    """Those of the duct solvers."""
    return triangle_symmetric_rule(6)[0]


def kept_field(field, sample, points):
    """The field at the solve: a constant as it is, (1, 1, d), or a callback's values at the ``points`` (T, Q, 2)."""
    return readonly_copy(sample(field, points) if callable(field) else np.asarray(field, dtype=float)[None, None])


@dataclass(frozen=True, eq=False)
class DuctHeat:
    """Of a ``MhdDuctResult``: ``viscosity`` and ``conductivity`` (T,), ``liquid`` (T,) bool. ``wall_*`` are the
    liquid's walls, the ``exterior_walls`` first ones exterior edges, the rest interfaces with solid regions.
    ``fields``: B at the points of ``duct_rule`` and of ``heat_rule``, or one constant twice."""

    boundary: DuctBoundary
    liquid: np.ndarray
    wall_edges: np.ndarray
    wall_labels: tuple
    wall_length: np.ndarray
    exterior_walls: int
    viscosity: np.ndarray
    conductivity: np.ndarray
    fields: tuple

    def densities(self, flow, own=False):
        """(joule, viscous) (T, Q) W/m^3, of the walls too, at ``duct_rule``'s points (``own``) or ``heat_rule``'s."""
        mesh, cells = flow.mesh, _p2.space(flow.mesh).cells
        bary, flux = (duct_rule(), self.fields[0]) if own else (heat_rule(mesh), self.fields[1])
        slopes = _p2.basis_gradients(_p2.affine_geometry(mesh)[0], bary)
        velocity, potential = flow.axial_velocity[cells], flow.electric_potential[cells]
        motional = (velocity@_p2.basis(bary).T)[..., None]*np.stack([-flux[..., 1], flux[..., 0]], axis=-1)
        drive = motional-np.einsum("tqia,ti->tqa", slopes, potential-potential[:, :1])
        shear = np.einsum("tqia,ti->tqa", slopes, velocity-velocity[:, :1])
        return (self.conductivity[:, None]*np.sum(drive**2, axis=-1),
                self.viscosity[:, None]*np.where(self.liquid[:, None], np.sum(shear**2, axis=-1), 0.0))

    def sheet_heat(self, flow):
        """(E, 3) W/m^2 of the thin walls at the Gauss points of the exterior edges."""
        ends = flow.electric_potential[self.boundary.edges]
        slope = (ends-ends[:, :1])@_EDGE_SLOPES.T/self.boundary.length[:, None]
        return self.boundary.conductance[:, None]*slope**2


@dataclass(frozen=True, eq=False)
class PlaneHeat:
    """Of a ``MhdFlowResult``: ``current`` (T, 3, 2) at the vertices for a field normal to the plane, else None, and
    then ``field`` is B at the points of ``heat_rule``, or one constant, with the parts that the solve used.
    ``walls`` {tag: W/m^2}: a thin wall's mean."""

    viscosity: np.ndarray
    conductivity: np.ndarray
    current: np.ndarray | None
    field: np.ndarray | None
    walls: dict

    def densities(self, flow):
        mesh, cells = flow.mesh, _p2.space(flow.mesh).cells
        bary = heat_rule(mesh)
        velocity = flow.velocity[cells]
        slopes = _p2.basis_gradients(_p2.affine_geometry(mesh)[0], bary)
        rate = np.einsum("tqia,tid->tqad", slopes, velocity-velocity[:, :1])
        rate = rate+np.swapaxes(rate, 2, 3)
        if self.current is not None:
            square = np.sum(np.einsum("qa,tad->tqd", bary, self.current)**2, axis=-1)
        else:
            flux = self.field
            u = np.einsum("qi,tid->tqd", _p2.basis(bary), velocity)
            square = (self.conductivity[:, None]*(flow.spanwise_electric_field
                                                  + u[..., 0]*flux[..., 1]-u[..., 1]*flux[..., 0]))**2
        resistivity = np.divide(1.0, self.conductivity, out=np.zeros(len(self.conductivity)),
                                where=self.conductivity > 0)
        return resistivity[:, None]*square, 0.5*self.viscosity[:, None]*np.sum(rate**2, axis=(2, 3))


class HeatOfFlow:
    """The methods that both results share; ``heat_record`` is the record."""

    def heat_source_density(self, *, joule=True, viscous=True):
        """(M, Q) W/m^3, the flow's own heat at the points where ``galerkin.conjugate_heat`` integrates a source.

        Give it as ``heat_source_density`` to ``solve_conjugate_heat`` on **this** mesh: the array does not know its
        mesh, and another mesh of as many triangles takes it without a word. Its integral is the result's
        Joule power and viscous dissipation. The heat of thin walls is not in it.
        """
        refuse_non_flags(joule=joule, viscous=viscous)
        parts = self.heat_record.densities(self)
        return parts[0]*bool(joule)+parts[1]*bool(viscous)
