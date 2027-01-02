# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The sound modes of a flat duct section with a rigid rim, on faces of a 3D mesh, and what an end of impedance rho c sends back of them.

A mode phi_n of the section, -div grad phi_n = kappa_n^2 phi_n, runs along the duct with k_n = sqrt(k^2 - kappa_n^2). An end p = rho c u takes in
the plane wave alone. With c_n = k_n/k and p_n the mode's amplitude on the end, the wave that meets it is a_n = p_n (1 + c_n)/(2 c_n) and
b_n = p_n (c_n - 1)/(2 c_n) goes back: near its cut-on a mode that hardly shows on the end can hold a large returning wave. A mode that does not
travel sends back at least half of what it has there."""
import warnings

import numpy as np
import scipy.sparse as sp
from scipy.linalg import eigh
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import eigsh

from ._acoustics3d_common import P1_FACE_MASS, P2_FACE_MASS_REF
from ._wave_cells import REFLECTION
from .core.eigen import arpack_rng, arpack_search
from .core.solve import arpack_inverse

#: the relative difference of an impedance from rho c up to which a face counts as such an end
ANECHOIC = 0.05
#: more travelling modes than this are not computed: a lower bound stands for the reflection
MOST_MODES = 150
#: an end that bows by less than this share of its size is flat for the sound
FLAT = 1e-2
#: faces that meet at more than so many degrees belong to different pieces of an end
SHARP = 20.0
#: up to so many nodes the eigenproblem of a section is solved as a dense one
_DENSE = 600


class AcousticEndWarning(UserWarning):
    """A face with the impedance rho c sends back a notable part of the waves that meet it, on any mesh; the result is unchanged. ``error``: the
    estimated amplitude that comes back, over that of the waves that meet the face."""

    def __init__(self, message, error):
        super().__init__(message)
        self.error = error


def section_matrices(points, faces, along=None):
    """``(stiffness, mass)`` of the ``faces`` (F, 3) or (F, 6), numbers of ``points`` (N, 3), as sparse (N, N) matrices. ``along``: a unit vector (3,),
    when only the slopes in its direction count in the stiffness."""
    corner = points[faces[:, :3]]
    one, two = corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]
    normal = np.cross(one, two)
    twice = np.linalg.norm(normal, axis=1)
    unit = normal/twice[:, None]
    slope = np.stack([np.cross(unit, corner[:, 2] - corner[:, 1]), np.cross(unit, -two), np.cross(unit, one)], axis=1)/twice[:, None, None]
    if along is not None:
        slope = (slope @ along)[..., None]
    many = faces.shape[1]
    if many == 3:
        local, mass = np.einsum("fid,fjd->fij", slope, slope)*(twice/2)[:, None, None], P1_FACE_MASS
    else:
        # the slopes of the six functions are linear: the three-point rule of degree 2
        at, mass, local = np.full((3, 3), 1/6) + np.eye(3)/2, P2_FACE_MASS_REF, 0.0
        for lam in at:
            g = np.concatenate([(4*lam - 1)[None, :, None]*slope, np.stack(
                [4*(lam[i]*slope[:, j] + lam[j]*slope[:, i]) for i, j in ((0, 1), (1, 2), (2, 0))], axis=1)], axis=1)
            local = local + np.einsum("fid,fjd->fij", g, g)*(twice/6)[:, None, None]
    rows, columns = np.repeat(faces, many, axis=1).ravel(), np.tile(faces, (1, many)).ravel()
    size = (len(points),)*2
    return tuple(sp.coo_matrix((values.ravel(), (rows, columns)), shape=size).tocsr() for values in (local, (twice/2)[:, None, None]*mass))


def travelling_modes(stiffness, mass, wavenumber, expected):
    """``(kappa^2 ascending, phi)`` of the modes with kappa below ``wavenumber``, int phi^2 = 1. ``expected``: about how many there are."""
    size = stiffness.shape[0]
    if size > _DENSE:
        count, shift = int(expected) + 6, -(0.1*wavenumber)**2 - 1e-6*abs(stiffness.diagonal()).max()/abs(mass.diagonal()).max()
        stiffness, mass = stiffness.tocsc(), mass.tocsc()
        inverse = arpack_inverse(stiffness, M=mass, sigma=shift, hermitian=True)        # the one eigsh would make
        while count < size - 1:
            value, shape = arpack_search(eigsh, stiffness, k=count, M=mass, sigma=shift, which="LM", OPinv=inverse,
                                         v0=np.random.default_rng(0).standard_normal(size), **arpack_rng("eigsh"))
            if value.max() >= wavenumber**2:
                order = np.argsort(value)
                order = order[value[order] < wavenumber**2]
                return value[order], shape[:, order]
            count *= 2
    value, shape = eigh(stiffness.toarray(), mass.toarray())
    return value[value < wavenumber**2], shape[:, value < wavenumber**2]


def flat_pieces(points, faces):
    """The flat pieces of ``faces``, as arrays of numbers of faces. Faces that share an edge belong together unless they meet there at more than ``SHARP``
    degrees, so that the sides of a box count one by one; a piece that is bent all the same is left out."""
    corners = faces[:, :3]
    p = points[corners]
    normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    unit = normal/np.linalg.norm(normal, axis=1)[:, None]
    edge = np.sort(corners[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    order = np.lexsort(edge.T)
    same = np.flatnonzero(np.all(edge[order[1:]] == edge[order[:-1]], axis=1))
    one, two = order[same]//3, order[same + 1]//3
    level = np.sum(unit[one]*unit[two], axis=1) > np.cos(np.radians(SHARP))
    label = connected_components(sp.coo_matrix((np.ones(level.sum()), (one[level], two[level])), shape=(len(faces),)*2), directed=False)[1]
    out = []
    for number in np.unique(label):
        mine = np.flatnonzero(label == number)
        total = normal[mine].sum(axis=0)
        place = p[mine].reshape(-1, 3)
        if np.ptp(place @ (total/np.linalg.norm(total))) <= FLAT*np.ptp(place, axis=0).max():
            out.append(mine)
    return out


def sent_back(points, faces, pressure, wavenumber):
    """``(r, near, first, bound)`` of a flat section with the impedance rho c: r, the amplitude that its travelling modes send back over the one
    that meets it; near, the least that the rest of the pressure sends back over the pressure; the smallest kappa above 0 that travels, or None;
    and whether r is only a lower bound, since the modes are too many."""
    used, local = np.unique(faces, return_inverse=True)
    local, p = local.reshape(faces.shape), pressure[used]
    stiffness, mass = section_matrices(points[used], local)
    whole = sum(float(x @ (mass @ x)) for x in (p.real, p.imag))
    if not whole > 0:
        return 0.0, 0.0, None, False
    area = float(mass.sum())
    edges, count = np.unique(np.sort(local[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0, return_counts=True)
    rim = np.linalg.norm(np.diff(points[used][edges[count == 1]], axis=1), axis=2).sum()
    expected = wavenumber**2*area/(4*np.pi) + wavenumber*rim/(4*np.pi) + 1
    if expected > MOST_MODES:
        sine = min(sum(float(x @ (stiffness @ x)) for x in (p.real, p.imag))/whole/wavenumber**2, 1.0)
        along = np.sqrt(1 - sine)
        return float((1 - along)/(1 + along)), 0.0, None, True
    square, shape = travelling_modes(stiffness, mass, wavenumber, expected)
    held = np.abs(shape.T @ (mass @ p))
    along = np.sqrt(1 - np.clip(square, 0, None)/wavenumber**2)
    back, met = np.linalg.norm(held*(1 - along)/(2*along)), np.linalg.norm(held*(1 + along)/(2*along))
    rest = max(1 - float(held @ held)/whole, 0.0)
    return float(back/met) if met else 0.0, np.sqrt(rest if rest > 1e-12 else 0.0)/2, float(np.sqrt(square[1])) if len(square) > 1 else None, False


def note_ends(points, ends, pressure, frequency, stacklevel):
    """One AcousticEndWarning when one or more of the ``ends`` = [(tag, faces, Z, rho c, c)] have about the impedance of their gas and send back more
    than ``REFLECTION``; it speaks of the worst and names the others. Only flat pieces are judged, as ends of ducts with a rigid rim."""
    found = []
    for tag, faces, impedance, own, speed in ends:
        if abs(impedance - own) > ANECHOIC*own:
            continue
        for piece in flat_pieces(points, faces):
            back, near, first, bound = sent_back(points, faces[piece], pressure, 2*np.pi*frequency/speed)
            if max(back, near) >= REFLECTION:
                found.append((max(back, near), back, near, first, bound, tag, speed))
    if not found:
        return
    error, back, near, first, bound, tag, speed = max(found, key=lambda item: item[0])
    said = f"at {frequency:.6g} Hz the end {tag!r}, with the impedance rho c, sends back "
    if back >= REFLECTION:
        said += (("at least " if bound else "about ") + f"{100*back:.0f} % of the amplitude of the waves that meet it, on any mesh: it takes in plane waves along its normal, "
                 "not waves at an angle" + ("" if first is None else f" or the other shapes that travel in a duct of this section from {first*speed/2/np.pi:.4g} Hz on")
                 + (". That is a lower bound, not the error: there are too many such shapes to compute" if bound else "") + ". End a duct with a port of galerkin.acoustic_ports, open space with a PMLBox")
    else:
        said += (f"at least {100*near:.0f} % of the pressure on it: a near field reaches it that does not travel, from a source or a change of section close by. "
                 "End a duct with a port of galerkin.acoustic_ports, or move the end away by a width of the duct or more; before open space use a PMLBox")
    others = sorted({item[5] for item in found} - {tag})
    if others:
        said += f". The same holds for {', '.join(map(repr, others))}"
    warnings.warn(AcousticEndWarning(said + ". Nothing is wrong if the face is a real surface with this impedance", error), stacklevel=stacklevel + 1)
