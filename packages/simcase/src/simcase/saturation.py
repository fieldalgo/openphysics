# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SATURATION``: iron with a constant permeability at a flux density where real iron is saturated.

A constant ``relative_permeability`` holds to any flux density. NBS Monograph 47 (Sanford and Cooter, 1962), figure 21, has the
induction curves of soft iron, cast steel and cast irons to 200 Oe (15.9 kA/m): none reaches 2 T there, so that B / (mu0 H) is below 100
at 2 T in every one of them. Only the iron-cobalt alloy does (2 T at 50 Oe).
"""
from __future__ import annotations

import numpy as np

CODE = "W-SATURATION"
#: a constant relative permeability from which a material is taken for a ferromagnet far below saturation
PERMEABILITY = 100.0
#: T; above it no material of the figure but the iron-cobalt alloy keeps that permeability
FLUX_DENSITY = 2.0
#: the part of a region's volume above FLUX_DENSITY from which it is reported: less is a corner
PART = 0.01
#: the triangles times instants whose sizes are held at once
BLOCK = 1_000_000
#: what to do where a document takes no B-H curve. Read at the flux density in place of H the runs jump between two answers
OWN_CONSTANT = ("take the relative_permeability that the material's own curve has at the field strength H of this region, B(H) / (mu0 H), and "
                "run again until H stays")


def largest_in_a_period(phasor):
    """The largest |Re(B exp(-i omega t))| over a period of a complex (..., d) phasor: the major semi-axis of its ellipse."""
    return np.sqrt((np.sum(np.abs(phasor) ** 2, axis=-1) + np.abs(np.sum(phasor * phasor, axis=-1))) / 2)


def _size(field):
    return largest_in_a_period(field) if np.iscomplexobj(field) else np.sqrt(np.einsum("...d,...d->...", field, field))


def saturation_notes(magnetic_flux_density, relative_permeability, volume, centers, regions, region_names, region_materials, *,
                     axes, advice, moments=None):
    """One ``Diagnostic`` per region that the constant permeability takes past saturation, at the material's key.

    ``magnetic_flux_density`` (E, d) T, or (K, E, d) at the K ``moments`` (words such as ``"t = 0.1 s"``), of which each region is told at the
    one with the largest part above the limit, and of several such the one with the largest |B|. A complex one is a peak phasor, of which the
    largest value in a period counts. ``relative_permeability`` ``{region: number}`` of the constant ones alone; ``volume`` (E,), of which
    only the ratios count; ``centers`` (E, d) m, with the names of their coordinates in ``axes``; ``regions`` (E,) into ``region_names``."""
    from physmat.units import Diagnostic
    field, regions, notes = np.asarray(magnetic_flux_density), np.asarray(regions), []
    field = field if field.ndim == 3 else field[None]
    for i, name in enumerate(region_names):
        mu = relative_permeability.get(name, 1.0)
        mine = np.flatnonzero(regions == i)
        if mu < PERMEABILITY or not len(mine):
            continue
        v = volume[mine]
        parts, most, step = [], [], max(1, BLOCK // len(mine))         # some instants at a time: a long run holds far more than one block
        for first in range(0, len(field), step):
            b = _size(field[first:first + step][:, mine])
            most.append(b.max(axis=1))
            parts.append((b > FLUX_DENSITY) @ v / v.sum() if most[-1].max() > FLUX_DENSITY else np.zeros(len(b)))
        k = int(np.lexsort((np.concatenate(most), np.concatenate(parts)))[-1])
        part = float(np.concatenate(parts)[k])
        if part < PART:
            continue
        b, at = _size(field[k][mine]), centers[mine]
        where = ", ".join(f"{axis} = {x:.4g}" for axis, x in zip(axes, at[int(np.argmax(b))]))
        when = "" if moments is None else f" at {moments[k]}"
        peak = ", the largest value in a period" if np.iscomplexobj(field) else ""
        material = region_materials[name]
        notes.append(Diagnostic(CODE, f"materials.{material}.relative_permeability", (
            f"{100 * part:.3g} % of region {name!r} is above {FLUX_DENSITY:g} T{when}{peak} (up to {b.max():.3g} T, at {where} m; {float(b @ v / v.sum()):.3g} T on "
            f"average), but its relative_permeability stays {mu:g}. Almost every ferromagnetic material is saturated at such a flux density, "
            f"so its real field, inductance and force can be far smaller. {advice}")))
    return notes


def report_planar(doc, magnetic_flux_density, relative_permeability, nodes, triangles, regions, region_names, region_materials, *,
                  axisymmetric, advice=f"This document takes no B-H curve: {OWN_CONSTANT}", moments=None):
    """Add ``saturation_notes`` of a triangle mesh (nodes in m) to ``doc``, acknowledged by its ``accept``."""
    from .diagnostics import report_late
    corners = np.asarray(nodes, dtype=float)[np.asarray(triangles)]
    one, other = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
    volume, centers = np.abs(one[:, 0] * other[:, 1] - one[:, 1] * other[:, 0]) / 2, corners.mean(axis=1)
    for note in saturation_notes(magnetic_flux_density, relative_permeability, volume * centers[:, 0] if axisymmetric else volume, centers,
                                 regions, list(region_names), region_materials, axes=("r", "z") if axisymmetric else ("x", "y"),
                                 advice=advice, moments=moments):
        report_late(doc, note)


def report_solid(doc, mesh, magnetic_flux_density, relative_permeability, region_materials, *, advice=f"This document takes no B-H curve: {OWN_CONSTANT}"):
    """``report_planar`` for a tetrahedral mesh; ``relative_permeability`` (T,) per tetrahedron, one value in each region."""
    from .diagnostics import report_late
    regions, names, mu = np.asarray(mesh.regions), list(mesh.region_names), np.asarray(relative_permeability)
    constant = {r: float(mu[np.argmax(regions == i)]) for i, r in enumerate(names) if np.any(regions == i)}
    for note in saturation_notes(magnetic_flux_density, constant, np.asarray(mesh.volumes()),
                                 np.asarray(mesh.nodes)[np.asarray(mesh.tets)].mean(axis=1), regions, names, region_materials,
                                 axes=("x", "y", "z"), advice=advice):
        report_late(doc, note)
