# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``I-THIN-LAYER``: a meshed region with fewer than two elements through its thickness (internal).

Internal module, consistent units. The thickness t of a region is the smallest extent of its exact
axis-aligned bounding box, along that axis. On the meshloom route the elements through it are
n = t / l, l the median over the region's tetrahedra of their extent along the axis (one tetrahedron
layer gives n = 1). On the extrude route, when the axis is z, n is the exact number of sub-layers
meshine.extrude gives the region's layers. The diagnostic changes no mesh. It does not see a region
that is thin only in part (an L-shape, a shell) or thin along a direction that is not an axis.
"""
from __future__ import annotations

from fractions import Fraction

import numpy as np

CODE = "I-THIN-LAYER"
#: fewer elements than this through a region's thickness are reported
MIN_THROUGH = 2


def _number(value: Fraction) -> str:
    """A length in the component's unit as the document writes numbers (at most 12 significant)."""
    return f"{float(value):.12g}"


def _message(region: str, thickness: Fraction, unit: str, through: str, layers_only: bool = False) -> str:
    """The words. The hint names what acts on the route: a ``mesh.controls`` size where a control
    acts (the meshloom route), and on a component that holds only a layers feature, which takes no
    control, the two sizes that do, with the largest size that gives two elements through."""
    said = (f"region '{region}' is {_number(thickness)} {unit} thick and the mesh has about {through} "
            f"element(s) through it (fewer than {MIN_THROUGH}); results that vary across "
            "it are under-resolved. ")
    if layers_only:
        return said + ("A 3d component that holds only a layers feature takes no mesh.controls entry: set "
                       "mesh.element_size or the layers feature's element_size to at most half that thickness "
                       f"({_number(thickness / MIN_THROUGH)} {unit}) to add elements through it")
    return said + "Give it a smaller element size (mesh.controls) to add elements through it"


def _diagnostic(comp, region, thickness_pm, through, layers_only=False):
    from physmat.units import Diagnostic
    t = Fraction(thickness_pm) / comp.pm_per_unit
    return Diagnostic(CODE, f"geometry.components.{comp.name}",
                      _message(region, t, str(comp.length_unit), through, layers_only))


def meshloom_route(cx, comp, mesh) -> list:
    """The diagnostics of a meshloom-route mesh (``galerkin.Mesh3D`` in metres) of the complex ``cx``."""
    lo: dict = {}
    hi: dict = {}
    for f in cx.faces:
        regions = {cx.cells[i].region for i in f.minus | f.plus if not cx.cells[i].void}
        for loop in f.loops:
            for p in loop:
                for r in regions:
                    a, b = lo.setdefault(r, list(p)), hi.setdefault(r, list(p))
                    for k in range(3):
                        a[k], b[k] = min(a[k], p[k]), max(b[k], p[k])
    return from_extents(lo, hi, comp, mesh)


def from_extents(lo, hi, comp, mesh) -> list:
    """The diagnostics of a meshloom mesh from each region's exact axis-aligned bounding box (pm):
    ``lo[r]`` and ``hi[r]`` are its smallest and largest coordinates. The general curved route gives
    these from its planar loops, cylinder sides and spheres (``geometry_curved3d.region_extents``)."""
    nodes = np.asarray(mesh.nodes, dtype=np.float64)
    tets = np.asarray(mesh.tets, dtype=np.int64)
    regions = np.asarray(mesh.regions, dtype=np.int64)
    out = []
    for index, region in enumerate(mesh.region_names):
        if region not in lo:
            continue
        extents = [hi[region][k] - lo[region][k] for k in range(3)]
        axis = int(np.argmin(extents))
        mine = tets[regions == index]
        if not len(mine):
            continue
        along = nodes[mine][:, :, axis]
        median = float(np.median(along.max(axis=1) - along.min(axis=1)))
        through = (extents[axis] * 1e-12) / median                # pm to m
        if through < MIN_THROUGH:
            out.append(_diagnostic(comp, region, extents[axis], f"{through:.2g}"))
    return out


def extrude_route(model, comp, mesh, h) -> list:
    """The diagnostics of an extrude-route mesh: the regions of a lone slab ``layers`` feature."""
    from .geometry_document import layer_stack
    stack = layer_stack(model, comp.name)
    levels = list(stack.levels)
    table = stack.table_for(["plate"])["plate"]
    counts = np.maximum(1, np.ceil(np.diff(np.asarray([z * 1e-12 for z in levels], dtype=float)) / float(h)
                                   * (1 - 1e-12))).astype(np.int64)
    d = comp.domain
    footprint = min(d["xmax"] - d["xmin"], d["ymax"] - d["ymin"])
    out = []
    for region in mesh.region_names:
        layers = [k for k, name in enumerate(table) if name == region]
        if not layers:
            continue
        thickness = levels[max(layers) + 1] - levels[min(layers)]
        if footprint < thickness:
            continue                                  # thinnest across the footprint: not a layer count
        through = int(sum(int(counts[k]) for k in layers))
        if through < MIN_THROUGH:
            out.append(_diagnostic(comp, region, thickness, str(through), layers_only=True))
    return out
