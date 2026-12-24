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
#: what to do where a document takes no B-H curve. Read at the flux density in place of H the runs jump between two answers
OWN_CONSTANT = ("take the relative_permeability that the material's own curve has at the field strength H of this region, B(H) / (mu0 H), and "
                "run again until H stays")


def saturation_notes(magnetic_flux_density, relative_permeability, volume, centers, regions, region_names, region_materials, *,
                     axes, advice, time=None):
    """One ``Diagnostic`` per region that the constant permeability takes past saturation, at the material's key.

    ``magnetic_flux_density`` (E, d) T, or (K, E, d) at the instants ``time`` (K,) s, of which each region is told at the one with the
    largest part above the limit, and of several such the one with the largest |B|; ``relative_permeability`` ``{region: number}`` of the constant ones alone; ``volume`` (E,), of which
    only the ratios count; ``centers`` (E, d) m, with the names of their coordinates in ``axes``; ``regions`` (E,) into ``region_names``."""
    from physmat.units import Diagnostic
    size, regions, notes = np.linalg.norm(magnetic_flux_density, axis=-1), np.asarray(regions), []
    size = size if size.ndim == 2 else size[None]
    for i, name in enumerate(region_names):
        mu = relative_permeability.get(name, 1.0)
        mine = regions == i
        if mu < PERMEABILITY or not mine.any():
            continue
        v = volume[mine]
        parts = (size[:, mine] > FLUX_DENSITY) @ v / v.sum()
        k = int(np.lexsort((size[:, mine].max(axis=1), parts))[-1])
        b, part = size[k, mine], float(parts[k])
        if part < PART:
            continue
        at = centers[mine][int(np.argmax(b))]
        where = ", ".join(f"{axis} = {x:.4g}" for axis, x in zip(axes, at))
        when = "" if time is None else f" at t = {float(time[k]):.6g} s"
        material = region_materials[name]
        notes.append(Diagnostic(CODE, f"materials.{material}.relative_permeability", (
            f"{100 * part:.3g} % of region {name!r} is above {FLUX_DENSITY:g} T{when} (up to {b.max():.3g} T, at {where} m; {float(b @ v / v.sum()):.3g} T on "
            f"average), but its relative_permeability stays {mu:g}. Almost every ferromagnetic material is saturated at such a flux density, "
            f"so its real field, inductance and force can be far smaller. {advice}")))
    return notes
