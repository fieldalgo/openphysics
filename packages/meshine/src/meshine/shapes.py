# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Ready-made domains for common electromagnetic benchmark geometries."""

from __future__ import annotations

import numpy as np

from .geometry import Circle, Domain, box_sides, rectangle


def rib_waveguide(core_width: float = 3.0, core_thickness: float = 1.0, slab_thickness: float = 0.0,
                  domain_width: float = 18.0, substrate_thickness: float = 10.0,
                  cladding_thickness: float = 3.0, size_core: float = 0.1, size_far: float = 0.5
                  ) -> tuple[Domain, callable]:
    """Hadley (2002) rib waveguide cross-section. Returns (domain, boundary_namer).

    Regions ``core`` (rib + slab), ``box`` (substrate, y<0), ``clad`` (above);
    boundary names left/right/bottom/top.
    """
    w, h, t = core_width / 2, core_thickness, slab_thickness
    W, B, C = domain_width / 2, substrate_thickness, cladding_thickness
    if not 0 <= t < h:
        raise ValueError("slab_thickness must be in [0, core_thickness)")
    d = Domain(size=size_far)
    if t == 0:
        core = [(-w, 0), (w, 0), (w, h), (-w, h)]
        clad = [(-W, 0), (-w, 0), (-w, h), (w, h), (w, 0), (W, 0), (W, C), (-W, C)]
    else:
        core = [(-W, 0), (W, 0), (W, t), (w, t), (w, h), (-w, h), (-w, t), (-W, t)]
        clad = [(-W, t), (-w, t), (-w, h), (w, h), (w, t), (W, t), (W, C), (-W, C)]
    d.add_region("core", core, size=size_core)
    d.add_region("box", rectangle(-W, -B, W, 0), size=size_far)
    d.add_region("clad", clad, size=size_far)
    return d, box_sides(-W, W, -B, C)


def circular_fiber(core_radius: float, domain_radius: float, size_core: float,
                   size_clad: float | None = None, n_core: int = 32) -> Domain:
    """Step-index fiber cross-section: regions ``core`` and ``clad``, boundary ``outer``.
    Both circles are exact: inserted boundary nodes are projected onto them."""
    if not 0 < core_radius < domain_radius:
        raise ValueError("need 0 < core_radius < domain_radius")
    size_clad = 4 * size_core if size_clad is None else size_clad
    core = Circle((0, 0), core_radius, n=n_core)
    outer = Circle((0, 0), domain_radius, n=max(16, n_core // 2))
    d = Domain(size=size_clad)
    d.add_region("core", core, size=size_core)
    d.add_region("clad", outer, holes=[core], size=size_clad)
    return d


def size_graded(size_near: float, size_far: float, dist_max: float, center=(0.0, 0.0)):
    """Radial size function: ``size_near`` at ``center`` growing linearly to ``size_far`` at ``dist_max``."""
    import numpy as np
    cx, cy = center

    def h(x, y):
        r = np.hypot(x - cx, y - cy)
        return size_near + (size_far - size_near) * np.clip(r / dist_max, 0, 1)
    return h


#: the smallest size ``corner_graded`` requests by default, relative to the domain's extent: the
#: per-round Delaunay (scipy's Qhull) stops separating a crowd of points graded toward one point at
#: about 1e-7 of the extent (see the Limits in meshine's documentation), so this keeps a factor 10
QHULL_SAFE_FRACTION = 1e-6


def corner_graded(size: float, corners, *, length: float, alpha=0.5, order: int = 2, floor: float | None = None,
                  domain: Domain | None = None):
    """Size function graded algebraically toward singular corners: ``size * (d / length)**mu``.

    ``d`` is the distance to the nearest of ``corners`` ((K, 2) points: strip edges, re-entrant
    corners), ``mu = 1 - alpha / order`` for a field that behaves as ``r**alpha`` there and elements
    of polynomial ``order`` (the classical grading that restores a singular problem's smooth
    convergence order: alpha 1/2 at a zero-thickness edge, 2/3 at a right-angled exterior corner).
    ``alpha`` is one value or one per corner (the smallest mu then wins). The result is capped at
    ``size`` and floored at ``floor``; by default the floor is where the graded size equals the
    distance, ``length * (size / length)**(1 / (1 - mu))``. With ``domain``, the floor is raised to
    ``QHULL_SAFE_FRACTION`` (1e-6) of ``domain.extent()``: finer points cannot be separated by the
    triangulation. No corners gives ``size`` everywhere. Pass it as ``generate(..., size_fn=...)``.

    The function carries ``.size`` and ``.floor``: compare ``.floor`` with the generated mesh's
    shortest edge (``mesh.edge_lengths().min()``). Where Qhull drops interior points, refinement
    stops short of the requested size without an error, so a shortest edge many times ``.floor``
    shows the limit was met.
    """
    size, length = float(size), float(length)
    if not (np.isfinite(size) and size > 0 and np.isfinite(length) and length > 0):
        raise ValueError("size and length must be finite and > 0")
    if isinstance(order, bool) or not isinstance(order, (int, np.integer)) or order < 1:
        raise ValueError("order must be an integer >= 1")
    pts = np.asarray(corners, dtype=float).reshape(-1, 2)
    alphas = np.broadcast_to(np.asarray(alpha, dtype=float), (len(pts),)) if len(pts) else np.zeros(0)
    if np.any(~np.isfinite(alphas)) or np.any((alphas <= 0) | (alphas > 1)):
        raise ValueError("alpha must lie in (0, 1]")
    if not np.all(np.isfinite(pts)):
        raise ValueError("corners must be finite points")
    mus = 1 - alphas/order
    if not len(pts):
        def uniform(x, y):
            return np.full(np.broadcast(np.asarray(x), np.asarray(y)).shape, size)
        uniform.size, uniform.floor = size, size
        return uniform
    if floor is None:
        floor = float(np.min(length*np.minimum(size/length, 1.0)**(1/np.maximum(1 - mus, 1e-12))))
    floor = float(floor)
    if not (np.isfinite(floor) and 0 < floor <= size):
        raise ValueError("floor must be finite, > 0 and <= size")
    if domain is not None:
        floor = max(floor, QHULL_SAFE_FRACTION*domain.extent())

    def graded(x, y):
        x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        d = np.hypot(x[..., None] - pts[:, 0], y[..., None] - pts[:, 1])
        h = size*(np.maximum(d, floor)/length)**mus
        return np.clip(np.min(h, axis=-1), floor, size)
    graded.size, graded.floor = size, floor
    return graded
