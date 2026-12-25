# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module: how much too high the lowest-order edge elements put the loss of a sheet in a field along it.

With curl E = -i omega B given, the true E has the least loss over all gradients that may be added, the computed one over the gradients of
continuous piecewise linear functions. In a sheet up to about a skin depth thick the true field is a shear, omega |B| (n.r) t, with t along the
current and n across the sheet. Half of it is a rotation, which the elements hold; the other half S r is the gradient of the quadratic r.S.r/2, of
which they hold the linear interpolant at best as well as its slope g in each cell. The loss of S r - g is therefore an upper bound of the excess.
"""
import warnings

import numpy as np
from scipy import sparse

#: the current has a direction where the two main axes of its loss tensor differ by more than this part of their sum; elsewhere the mean over all is taken
CLEAR = 0.1
#: the estimated part by which the loss of a region is too high, above which it is reported, and the part of the total loss that a region must have
LIMIT, SHARE = 0.05, 0.01


class ConductorLossWarning(UserWarning):
    """The cells of a conductor are too large for the loss of an eddy-current result; the result is unchanged. ``error``: the estimated part by which
    the loss is too high."""

    def __init__(self, message, error):
        super().__init__(message)
        self.error = error


def _own(points):
    """(corners from the centroid, second central moment per volume (T, 3, 3), the matrix that gives a linear function's slope from its four corner values (T, 3, 4))."""
    away = points - points.mean(axis=1, keepdims=True)
    edges = away[:, 1:] - away[:, :1]
    inverse = np.linalg.inv(edges)                                  # slope = inverse @ (values[1:] - values[0])
    return away, np.einsum("tai,taj->tij", away, away) / 20, inverse


def cell_losses(mesh, electrical_conductivity, angular_frequency, electric_field, magnetic_flux_density):
    """``(excess, loss)`` in W per tetrahedron and excitation (T, k): at most what the cell adds to the loss, and its computed loss.
    ``electric_field`` (T, 3, k) V/m at the centroids, ``magnetic_flux_density`` (T, 3, k) T, both peak values."""
    sigma = np.asarray(electrical_conductivity, dtype=float)
    metal = np.flatnonzero(sigma > 0)
    fields, flux = np.asarray(electric_field), np.asarray(magnetic_flux_density)
    excess, loss = np.zeros((len(sigma), flux.shape[2])), np.zeros((len(sigma), flux.shape[2]))
    if not len(metal):
        return excess, loss
    volume = np.asarray(mesh.volumes())[metal]
    away, moment, inverse = _own(np.asarray(mesh.nodes)[np.asarray(mesh.tets)[metal]])
    trace, weight = np.trace(moment, axis1=1, axis2=2), sigma[metal] / 2 * volume
    corner = np.asarray(mesh.tets)[metal]
    touch = sparse.csr_array((np.ones(corner.size), (np.repeat(np.arange(len(metal)), 4), corner.ravel())), shape=(len(metal), mesh.num_nodes))

    def pair(s, r):
        """The product of the parts of two symmetric fields that no linear function holds."""
        slope = [np.einsum("tij,tj->ti", inverse, value[:, 1:] - value[:, :1])
                 for value in (np.einsum("tai,tij,taj->ta", away, x, away) / 2 for x in (s, r))]
        return np.einsum("tij,tjk,tki->t", s, moment, r) + np.einsum("ti,ti->t", *slope)
    for k in range(flux.shape[2]):
        # E and B are a quarter of a period apart in curl E = -i omega B: the real part of one goes with the imaginary part of the other.
        for field, b in ((fields[metal, :, k].imag, flux[metal, :, k].real), (fields[metal, :, k].real, flux[metal, :, k].imag)):
            size = np.linalg.norm(b, axis=1)
            axis = np.divide(b, size[:, None], out=np.tile([0.0, 0.0, 1.0], (len(b), 1)), where=size[:, None] > 0)
            first = np.cross(axis, np.eye(3)[np.argmin(np.abs(axis), axis=1)])
            first /= np.linalg.norm(first, axis=1)[:, None]
            second = np.cross(axis, first)
            half = (angular_frequency * size / 2)[:, None, None]
            outer = np.einsum("ti,tj->tij", first, second)
            along = half * (outer + outer.swapaxes(1, 2))
            across = half * (np.einsum("ti,tj->tij", first, first) - np.einsum("ti,tj->tij", second, second))
            turned = np.cross(angular_frequency / 2 * b[:, None, :], np.eye(3)[None]).swapaxes(1, 2)     # E - E at the centroid = +-turned @ r
            tensor = weight[:, None, None] * (np.einsum("ti,tj->tij", field, field) + turned @ moment @ turned.swapaxes(1, 2))
            near = (touch @ (touch.T @ tensor.reshape(-1, 9))).reshape(-1, 3, 3)
            xx, xy, yy = (np.einsum("ti,tij,tj->t", u, near, v) for u, v in ((first, first), (first, second), (second, second)))
            apart = np.hypot(xx - yy, 2 * xy)
            clear = apart > CLEAR * (xx + yy)
            with np.errstate(divide="ignore", invalid="ignore"):
                cosine, sine = np.where(clear, (xx - yy) / apart, 0.0), np.where(clear, 2 * xy / apart, 0.0)
            aa, ab, bb = pair(along, along), pair(along, across), pair(across, across)
            excess[metal, k] += weight * np.where(clear, cosine ** 2 * aa - 2 * cosine * sine * ab + sine ** 2 * bb, (aa + bb) / 2)
            loss[metal, k] += weight * (np.einsum("ti,ti->t", field, field) + np.einsum("tij,tij->t", turned @ moment, turned))
    return excess, loss


def excess_of(missing, loss):
    """The part by which ``loss``, which holds ``missing`` too much, is too high; inf where nothing would be left. 0 without a loss."""
    missing, loss = np.asarray(missing, dtype=float), np.asarray(loss, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(loss > 0, np.where(missing < loss, missing / (loss - missing), np.inf), 0.0)


def note_loss(mesh, missing, loss, stacklevel, *, left_out=()):
    """One ConductorLossWarning for the region that adds most to the loss of an excitation, of those above ``LIMIT`` and not ``left_out``."""
    region = np.zeros(mesh.num_tets, dtype=int) if mesh.regions is None else np.asarray(mesh.regions)
    names, worst = mesh.region_names or [""], None
    for number in np.unique(region[loss.any(axis=1)]):
        name = names[number] if number < len(names) else str(number)
        if name in left_out:
            continue
        mine = region == number
        more, own = missing[mine].sum(axis=0), loss[mine].sum(axis=0)
        excess = excess_of(more, own)
        said = np.flatnonzero((excess > LIMIT) & (own > SHARE * loss.sum(axis=0)))
        if len(said):
            k = said[np.argmax((more / loss.sum(axis=0).clip(min=np.finfo(float).tiny))[said])]
            part = float(more[k] / loss[:, k].sum())
            if worst is None or part > worst[0]:
                worst = part, name, float(excess[k])
    if worst is None:
        return
    _part, name, excess = worst
    size = f"about {100 * excess:.2g} %" if excess < 0.3 else f"about {100 * excess:.2g} % or more" if excess < 1 else "to more than twice its value"
    warnings.warn(ConductorLossWarning(
        f"the cells of the conductor{f' {name!r}' if name else ''} are too large for the currents in it: its loss comes out too high, by {size}".replace(", by to", ", up to")
        + ". This happens in a sheet in a field along it, whose current runs one way on one side and back on the other, and across a strip or bar in the same "
        "way. Use smaller cells through the sheet and also along the current: refining only one of them settles on a wrong loss", excess), stacklevel=stacklevel + 1)
