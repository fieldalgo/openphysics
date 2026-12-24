# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""What thermal.conjugate2d and thermal.conjugate3d share: the heat solve with the engine's warning, and the heat
balance of each solid region.

For each solid region S the engine itself is called again on S alone (``region_submesh`` /
``region_submesh_3d``), with every temperature dof of S fixed at the solved temperature, S's conductivity and the
document's source, no velocity: its reactions are then the residuals of S's own cells, R_S = K_S T - F_S, with
(R') or without (R) the inward flux and convection of S's exterior. The heat S gives at a dof is -R'. A dof S shares
with fluid cells counts to the fluid (also where it lies on the exterior); one it shares only with other solids to
the first of them by name; at a prescribed dof of S's exterior only, R' is the heat the prescribed temperature
injects. The intake through the flux and convection data is sum(R - R'). Then

    source + intake + prescribed - to_fluid - to_other_solids = - sum of R' over S's other dofs,

which vanishes only where the solved temperature satisfies S's equations with the document's data (the interior
and free exterior dofs of S): the balance (amendment A2) checks the solve against the document, not an identity.
"""

from __future__ import annotations

import warnings

import numpy as np


def solve_heat(solve, category, mesh, **kwargs):
    """(result, what the engine says about a temperature outside its data, or None).

    ``category`` is the engine's resolution warning. Its other half, linear elements above cell Peclet number 1, has
    the kinds' own codes (W-CELL-PECLET-*). Any other Python warning is passed on."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        heat = solve(mesh, **kwargs)
    outside = None
    for w in caught:
        if issubclass(w.category, category):
            outside = w.message.outside
        else:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    return heat, outside


def _dof_coordinates(mesh, order, dimension):
    """(n_dof, d) coordinates of the temperature dofs the engine numbers on ``mesh``: the vertices, then (P2) the
    edge midpoints in its order."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    if order == 1:
        return nodes
    if dimension == 2:
        from galerkin.kernels import p2_space
        edges = np.asarray(p2_space(mesh).edges, dtype=int)
        return np.concatenate([nodes, 0.5 * (nodes[edges[:, 0]] + nodes[edges[:, 1]])])
    from galerkin import QuadraticMesh3D
    return np.asarray(QuadraticMesh3D(mesh).nodes, dtype=float)


def _dof_cells(mesh, order, dimension):
    """(cells, nb) the temperature dofs of every cell, as the engine numbers them."""
    if dimension == 2:
        if order == 1:
            return np.asarray(mesh.triangles, dtype=int)
        from galerkin.kernels import p2_space
        return np.asarray(p2_space(mesh).cells, dtype=int)
    if order == 1:
        return np.asarray(mesh.tets, dtype=int)
    from galerkin import QuadraticMesh3D
    return np.asarray(QuadraticMesh3D(mesh).tets, dtype=int)


def fixed_dofs(mesh, order, dimension, tags) -> set:
    """The temperature dofs of the exterior edges (2D) or faces (3D) of ``tags``."""
    out = set()
    if dimension == 2:
        from .conjugate_heat2d import _exterior_edges, tag_edge_rows
        exterior = _exterior_edges(mesh.triangles)
        edge_dof = None
        if order == 2:
            from galerkin.kernels import p2_space
            edge_dof = p2_space(mesh).edge_dof
        for tag in tags:
            for a, b, _k in tag_edge_rows(mesh, tag, exterior).tolist():
                out.update([a, b] + ([edge_dof[(min(a, b), max(a, b))]] if order == 2 else []))
        return out
    quad = None
    if order == 2:
        from galerkin import QuadraticMesh3D
        quad = QuadraticMesh3D(mesh)
    for tag in tags:
        faces = np.asarray(mesh.tagged_faces[tag], dtype=int)
        dofs = quad.lift_faces(faces) if order == 2 else faces
        out.update(np.unique(dofs).tolist())
    return out


def sides_held(mesh, tag, fluid_regions, dimension) -> tuple:
    """``(on the fluid, on a solid)``: the exterior edges or faces of ``tag`` by the region they bound."""
    if dimension == 2:
        from .conjugate_heat2d import tag_edge_rows
        cells = tag_edge_rows(mesh, tag)[:, 2]
    else:
        from .conjugate_heat3d import _face_owner
        owner = _face_owner(mesh.tets)
        cells = np.array([owner[f] for f in map(tuple, np.sort(mesh.tagged_faces[tag], axis=1).tolist())], dtype=int)
    fluid = np.isin(np.asarray(mesh.regions)[cells], [mesh.region_names.index(r) for r in fluid_regions])
    return int(fluid.sum()), int((~fluid).sum())


def solid_dofs(mesh, order, dimension, fluid_regions) -> np.ndarray:
    """(n_dof,) True at the temperature dofs of the solid cells."""
    cells = _dof_cells(mesh, order, dimension)
    fluid = np.isin(np.asarray(mesh.regions), [mesh.region_names.index(r) for r in fluid_regions])
    out = np.zeros(int(cells.max()) + 1, dtype=bool)
    out[cells[~fluid].ravel()] = True
    return out


def entering_temperatures(mesh, prescribed, openings, order, fluid_regions, dimension) -> dict:
    """The engine's ``prescribed_temperature`` for ``{tag: K}``. The temperature of a tag in ``openings`` (fluid crosses
    it) that lies on the fluid alone is that of the entering fluid. The points it shares with a solid belong to the
    wall, where no fluid enters, and are left free: a fixed one would take the solid's heat out through a line, which
    has no width, and the more so the better the solid conducts. A tag left with no point keeps them."""
    out, solid = {}, None
    for tag, value in prescribed.items():
        if tag in openings and not sides_held(mesh, tag, fluid_regions, dimension)[1]:
            solid = solid_dofs(mesh, order, dimension, fluid_regions) if solid is None else solid
            dofs = np.array(sorted(fixed_dofs(mesh, order, dimension, [tag])), dtype=int)
            free = solid[dofs]
            if free.any() and not free.all():
                out.update({int(d): value for d in dofs[~free]})
                continue
        out[tag] = value
    return out


def held_only(ids, sizes, tag, held) -> tuple:
    """``(ids, sizes)`` of ``shared_nodes.divided`` for the facets of ``tag``, without the points that
    ``entering_temperatures`` left free, one point a row; as they are for a tag the engine holds whole."""
    if held is None or tag in held:
        return ids, sizes
    keep = np.isin(ids, [d for d in held if not isinstance(d, str)])
    return ids[keep][:, None], np.repeat(sizes, ids.shape[1])[keep.ravel()]


def solid_reactions(mesh, temperature, order, heat_kwargs, fluid_regions, dimension):
    """For each solid region ``(name, submesh, parent dof of each of its dofs, bare, loaded, heat source density, flux)``:
    the heat rate into the region at each dof that its own conduction needs at ``temperature`` (``bare``), and what is left
    of it after the region's own exterior flux and convection (``loaded``). W per metre of depth in 2D, W in 3D."""
    from scipy.spatial import cKDTree
    if dimension == 2:
        from galerkin.conjugate_heat import region_submesh as submesh, solve_conjugate_heat as solve
        zero = (0.0, 0.0)
        tags_of = (lambda m: m.boundary_edges)                                      # noqa: E731
    else:
        from galerkin.conjugate_heat3d import region_submesh_3d as submesh, solve_conjugate_heat_3d as solve
        zero = (0.0, 0.0, 0.0)
        tags_of = (lambda m: m.tagged_faces)                                        # noqa: E731
    T = np.asarray(temperature, dtype=float)
    parent_xyz = _dof_coordinates(mesh, order, dimension)
    tree = cKDTree(parent_xyz)
    source = heat_kwargs["heat_source_density"]
    for rname in mesh.region_names:
        if rname in fluid_regions:
            continue
        sub = submesh(mesh, [rname], "interface")
        sub_xyz = _dof_coordinates(sub, order, dimension)
        distance, parent = tree.query(sub_xyz)
        if np.any(distance > 1e-12 * max(float(np.ptp(parent_xyz, axis=0).max()), 1e-300)):
            raise ValueError(f"the dofs of region {rname!r} do not match the mesh's")
        q = (0.0 if source is None else float(source[rname]) if isinstance(source, dict) else float(source))
        sub_tags = tags_of(sub)
        flux = {t: v for t, v in (heat_kwargs["inward_heat_flux"] or {}).items() if t in sub_tags}
        convection = {t: v for t, v in (heat_kwargs["convection"] or {}).items() if t in sub_tags}
        common_args = dict(thermal_conductivity=float(heat_kwargs["thermal_conductivity"][rname]),
                           volumetric_heat_capacity=0.0, prescribed_velocity=zero,
                           prescribed_temperature={int(i): float(T[p]) for i, p in enumerate(parent.tolist())},
                           heat_source_density=q, element_order=order, stabilization="none")
        bare = solve(sub, **common_args)
        bare = np.asarray(bare.reaction_heat_rate_per_depth if dimension == 2 else bare.reaction_heat_rate, dtype=float)
        loaded = solve(sub, **common_args, inward_heat_flux=flux or None, convection=convection or None)
        loaded = np.asarray(loaded.reaction_heat_rate_per_depth if dimension == 2 else loaded.reaction_heat_rate,
                            dtype=float)
        yield rname, sub, parent, bare, loaded, q, flux


def heat_into_solids(mesh, temperature, order, heat_kwargs, fluid_regions, dimension) -> np.ndarray:
    """(n_dof,) the heat rate that the solids alone take in at each temperature dof (``loaded`` of ``solid_reactions``)."""
    out = np.zeros(len(temperature))
    for _name, _sub, parent, _bare, loaded, _q, _flux in solid_reactions(mesh, temperature, order, heat_kwargs,
                                                                         fluid_regions, dimension):
        np.add.at(out, parent, loaded)
    return out


def holds_solid_dofs(mesh, tags, order, fluid_regions, dimension, shared_points=False) -> list:
    """The tags of ``tags`` that hold points of a solid: those on both the fluid and a solid, and with ``shared_points``
    also those on the fluid alone that touch one, as the buoyant kinds leave them."""
    out, solid = [], None
    for tag in tags:
        if all(sides_held(mesh, tag, fluid_regions, dimension)):
            out.append(tag)
        elif shared_points:
            solid = solid_dofs(mesh, order, dimension, fluid_regions) if solid is None else solid
            if solid[np.array(sorted(fixed_dofs(mesh, order, dimension, [tag])), dtype=int)].any():
                out.append(tag)
    return out


def solid_balances(mesh, temperature, order, heat_kwargs, fluid_regions, dimension) -> dict:
    """``{solid region: {source, inward_flux, convective_in, prescribed_in, exterior_intake, to_fluid,
    to_other_solids, relative_balance}}`` (W per metre of depth in 2D, W in 3D)."""
    names = list(mesh.region_names)
    regions = np.asarray(mesh.regions)
    cells = _dof_cells(mesh, order, dimension)
    dof_regions = [set() for _ in range(len(temperature))]
    for cell, r in zip(cells.tolist(), regions.tolist()):
        for d in cell:
            dof_regions[d].add(names[r])
    fixed = fixed_dofs(mesh, order, dimension, heat_kwargs["prescribed_temperature"])
    fluid = set(fluid_regions)
    out = {}
    for rname, sub, parent, bare, loaded, q, flux in solid_reactions(mesh, temperature, order, heat_kwargs, fluid_regions,
                                                                     dimension):
        to_fluid, to_other, prescribed_in = 0.0, {}, 0.0
        for i, p in enumerate(parent.tolist()):
            others = dof_regions[p] - {rname}
            if others & fluid:
                to_fluid -= loaded[i]
            elif others:
                other = sorted(others)[0]
                to_other[other] = to_other.get(other, 0.0) - loaded[i]
            elif p in fixed:
                prescribed_in += loaded[i]
        volume = _measure(sub, dimension)
        source_rate = q * volume
        intake = float(np.sum(bare - loaded))
        flux_in = sum(float(v) * _tag_measure(sub, t, dimension) for t, v in flux.items())
        terms = [source_rate, intake, prescribed_in, to_fluid, *to_other.values()]
        scale = max(max(abs(x) for x in terms), np.finfo(float).tiny)
        out[rname] = {"source": source_rate, "inward_flux": flux_in, "convective_in": intake - flux_in,
                      "prescribed_in": prescribed_in, "exterior_intake": intake + prescribed_in,
                      "to_fluid": to_fluid, "to_other_solids": to_other,
                      "relative_balance": abs(source_rate + intake + prescribed_in - to_fluid
                                              - sum(to_other.values())) / scale}
    return out


def _measure(mesh, dimension) -> float:
    nodes = np.asarray(mesh.nodes, dtype=float)
    if dimension == 2:
        t = np.asarray(mesh.triangles, dtype=int)
        e1, e2 = nodes[t[:, 1]] - nodes[t[:, 0]], nodes[t[:, 2]] - nodes[t[:, 0]]
        return float(np.sum(0.5 * np.abs(e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0])))
    t = np.asarray(mesh.tets, dtype=int)
    a, b, c, d = (nodes[t[:, k]] for k in range(4))
    return float(np.sum(np.abs(np.einsum("ij,ij->i", b - a, np.cross(c - a, d - a))) / 6.0))


def _tag_measure(mesh, tag, dimension) -> float:
    nodes = np.asarray(mesh.nodes, dtype=float)
    if dimension == 2:
        e = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
        return float(np.linalg.norm(nodes[e[:, 1]] - nodes[e[:, 0]], axis=1).sum())
    f = np.asarray(mesh.tagged_faces[tag], dtype=int).reshape(-1, 3)
    return float(0.5 * np.linalg.norm(np.cross(nodes[f[:, 1]] - nodes[f[:, 0]], nodes[f[:, 2]] - nodes[f[:, 0]]),
                                      axis=1).sum())
