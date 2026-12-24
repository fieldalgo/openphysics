# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The force of a uniform magnetic field in the plane on the liquid of ``galerkin.buoyant_flow`` (package-private).

The current runs out of the plane, J = sigma (E + (u x B)_z), with one spanwise electric field E for every connected part
of the liquid, as in ``galerkin.mhd``. E is given, or that of no net current; the walls insulate.
"""
import numpy as np
from scipy.sparse import csc_array
from scipy.sparse.linalg import splu

from ._buoyant_flow_common import fluid_property
from ._mhd_common import SpanwiseField
from .core.checks import finite_scalar, real_array, refuse_live
from ._public import refuse_text


class _RankOne:
    """A sparse matrix minus the sum of v v^T for the columns v of ``columns``, and its factorization."""

    def __init__(self, matrix, columns):
        self.matrix, self.columns, self.data = matrix, columns, matrix.data

    def __matmul__(self, x):
        return self.matrix@x-self.columns@(self.columns.T@x)

    def factor(self):
        return _RankOneFactor(self)


class _RankOneFactor:
    def __init__(self, whole):
        self.lu, v = splu(whole.matrix, permc_spec="COLAMD"), whole.columns.toarray()
        self.solved = self.lu.solve(v)
        self.v, self.small = v, np.eye(v.shape[1])-v.T@self.solved

    def solve(self, load, trans="N"):
        if trans != "N":                                      # (A - v v^T)^T = A^T - v v^T
            x, z = self.lu.solve(load, trans=trans), self.lu.solve(self.v, trans=trans)
            return x+z@np.linalg.solve(np.eye(self.v.shape[1])-self.v.T@z, self.v.T@x)
        x = self.lu.solve(load)
        return x+self.solved@np.linalg.solve(self.small, self.v.T@x)


def field_inputs(magnetic_flux_density, electrical_conductivity, spanwise_electric_field):
    """The checked ((Bx, By), conductivity, E or None), or None without a field."""
    given = dict(magnetic_flux_density=magnetic_flux_density, electrical_conductivity=electrical_conductivity,
                 spanwise_electric_field=spanwise_electric_field)
    for name, value in given.items():
        refuse_text(name, value)
        refuse_live(value, name)
    if magnetic_flux_density is None and electrical_conductivity is None:
        if spanwise_electric_field is not None:
            raise ValueError("spanwise_electric_field needs magnetic_flux_density and electrical_conductivity")
        return None
    if magnetic_flux_density is None or electrical_conductivity is None:
        raise ValueError("give magnetic_flux_density and electrical_conductivity together")
    if callable(magnetic_flux_density):
        raise ValueError("magnetic_flux_density must be uniform here: (Bx, By) in T")
    field = real_array(magnetic_flux_density, "magnetic_flux_density").astype(float)
    if field.shape == (3,) and field[2] == 0:
        field = field[:2]
    if field.shape != (2,) or not np.all(np.isfinite(field)):
        raise ValueError("magnetic_flux_density must be (Bx, By) in T, in the plane: a field normal to it is not covered "
                         "with buoyancy")
    if spanwise_electric_field is not None:
        spanwise_electric_field = finite_scalar(spanwise_electric_field, "spanwise_electric_field")
    return field, electrical_conductivity, spanwise_electric_field


class MagneticForce:
    """Adds the force to a ``CoupledSystem``; ``set_field`` once after it is made."""

    def set_field(self, field, conductivity, electric_field):
        sigma = fluid_property(self.fluid, conductivity, "electrical_conductivity", positive=True)
        self.flux_density, self.conductivity, self.given_field = field, sigma, electric_field
        self.electric = {}
        for k, part in enumerate(self.parts):
            fl = part.flow
            cross = np.broadcast_to([field[1], -field[0]], (*fl.weights.shape, 2))              # (u x B)_z = ux By - uy Bx
            self.electric[k] = SpanwiseField(
                conductivity=sigma[part.triangles], cross=cross, basis=fl.p2_values, weights=fl.weights,
                dofs=np.stack([fl.space.cells, fl.space.cells+fl.n2], axis=-1), size=2*fl.n2,
                electric_field=electric_field)
            part.electric = self.electric[k]

    def spanwise_field(self, part, u_k):
        """E of a part at its velocity."""
        if self.given_field is not None:
            return self.given_field
        return -float((part.electric.tu@u_k)[0])/float(part.electric.tt.toarray()[0, 0])

    def momentum_term(self, part, u_k):
        electric = part.electric
        column = electric.ut.toarray()[:, 0]
        value = self.spanwise_field(part, u_k)
        return electric.uu@u_k+column*value, abs(electric.uu)@np.abs(u_k)+np.abs(column)*abs(value)

    def momentum_jacobian(self, part):
        return part.electric.uu

    def residual(self, *state, jacobian=False):
        out = super().residual(*state, jacobian=jacobian)
        if not jacobian or self.given_field is not None:
            return out
        norm, vector, matrix = out
        rows, columns, values = [], [], []
        start = 0
        for k, part in enumerate(self.parts):
            v = part.electric.ut.toarray()[part.free_u, 0]/np.sqrt(part.electric.tt.toarray()[0, 0])
            rows.append(start+np.arange(len(v)))
            columns.append(np.full(len(v), k))
            values.append(v)
            start += len(v)
        v = csc_array((np.concatenate(values), (np.concatenate(rows), np.concatenate(columns))),
                      shape=(matrix.shape[0], len(self.parts)))
        return norm, vector, _RankOne(matrix, v)

    def factor(self, matrix):
        return matrix.factor() if isinstance(matrix, _RankOne) else super().factor(matrix)

    def without_flow_forcing(self, u, pressure, s):
        return (u, pressure) if self.given_field else super().without_flow_forcing(u, pressure, s)

    def currents(self, u):
        """({part index: E}, Joule power W/m, net current A) of a velocity."""
        fields, joule, net = [], 0.0, 0.0
        for part in self.parts:
            u_k = u[self.velocity_slice(part)]
            value = np.array([self.spanwise_field(part, u_k)])
            current = part.electric.current(u_k, value)
            fields.append(float(value[0]))
            joule, net = joule+part.electric.joule(current), net+part.electric.net(current, value)
        return fields, joule, net
