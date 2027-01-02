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
    the kinds' own codes (W-CELL-PECLET-*). Any other Python warning is passed on. The warnings are taken through the
    hook of ``engine_warnings``, which keeps the threads of a process apart."""
    from .engine_warnings import _HOOK
    caught = []
    _HOOK.open(lambda message, of, filename, lineno, file=None, line=None: caught.append((message, of, filename, lineno)))
    try:
        heat = solve(mesh, **kwargs)
    finally:
        _HOOK.close()
    outside = None
    for message, of, filename, lineno in caught:
        if issubclass(of, category):
            outside = message.outside
        else:
            warnings.warn_explicit(message, of, filename, lineno)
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
    if tag in held:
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
        if isinstance(source, np.ndarray):                                          # one per element (a coupling)
            q = source[np.asarray(mesh.regions) == list(mesh.region_names).index(rname)]
        else:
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
        loaded = bare                                                               # without either, the same solve
        if flux or convection:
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
        source_rate = float(q @ sub.volumes()) if isinstance(q, np.ndarray) else q * _measure(sub, dimension)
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


def interface_walls(mesh, temperature, order, fluid_regions, dimension) -> dict:
    """``{solid region: (measure, int T, wall temperatures at the quadrature points)}`` over the faces (3D) or edges
    (2D) that the solid region shares with a fluid region: the measure is the length per depth (2D) or the area
    (3D), int T the integral of the temperature over them, exact for P1 and P2."""
    from collections import defaultdict
    T = np.asarray(temperature, dtype=float)
    nodes = np.asarray(mesh.nodes, dtype=float)
    names = list(mesh.region_names)
    regions = np.asarray(mesh.regions)
    fluid = set(fluid_regions)
    cells = np.asarray(mesh.triangles if dimension == 2 else mesh.tets, dtype=int)
    local = ((0, 1), (1, 2), (2, 0)) if dimension == 2 else ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))
    owners = defaultdict(list)
    for k, cell in enumerate(cells.tolist()):
        for f in local:
            owners[tuple(sorted(cell[i] for i in f))].append(k)
    pieces = defaultdict(list)
    for key, ks in owners.items():
        if len(ks) != 2:
            continue
        r = [names[int(regions[k])] for k in ks]
        if (r[0] in fluid) != (r[1] in fluid):
            pieces[r[1] if r[0] in fluid else r[0]].append(key)
    out = {}
    if dimension == 2:
        s, w = np.polynomial.legendre.leggauss(5)
        s, w = (s + 1) / 2, w / 2
        edge_dof = None
        if order == 2:
            from galerkin.kernels import p2_space
            edge_dof = p2_space(mesh).edge_dof
        for solid, keys in pieces.items():
            e = np.array(keys, dtype=int)
            length = np.linalg.norm(nodes[e[:, 1]] - nodes[e[:, 0]], axis=1)
            if order == 1:
                shape = np.stack([1 - s, s], axis=1)
                values = np.stack([T[e[:, 0]], T[e[:, 1]]], axis=1)
            else:
                shape = np.stack([(1 - s) * (1 - 2 * s), s * (2 * s - 1), 4 * s * (1 - s)], axis=1)
                values = np.stack([T[e[:, 0]], T[e[:, 1]], T[[edge_dof[(a, b)] for a, b in e.tolist()]]], axis=1)
            at = values @ shape.T                                                  # (E, Q)
            out[solid] = (float(length.sum()), float(np.einsum("e,q,eq->", length, w, at)), at)
        return out
    from .conjugate_heat3d import _FACE_BARY, _FACE_WEIGHTS, _p2_triangle
    lift = None
    if order == 2:
        from galerkin import QuadraticMesh3D
        lift = QuadraticMesh3D(mesh).lift_faces
    for solid, keys in pieces.items():
        f = np.array(keys, dtype=int)
        area = 0.5 * np.linalg.norm(np.cross(nodes[f[:, 1]] - nodes[f[:, 0]], nodes[f[:, 2]] - nodes[f[:, 0]]), axis=1)
        if order == 1:
            at = T[f] @ _FACE_BARY.T
        else:
            at = T[np.asarray(lift(f), dtype=int)] @ _p2_triangle(_FACE_BARY).T
        out[solid] = (float(area.sum()), float(np.einsum("f,q,fq->", area, _FACE_WEIGHTS, at)), at)
    return out


HEAT_TRANSFER_COEFFICIENT_DEFINITION = (
    "Q / (A (T_w - T_ref)): Q the heat rate from the solid to the fluid, A the interface length per depth (2D) or "
    "area (3D), T_w the mean interface temperature; T_ref is 'inlet' (the mixing-cup temperature of all entering flow) "
    "or 'bulk_mean' (the mean of that and the mixing-cup temperature of all leaving flow). Both are averages over this interface and depend on its length (against the inlet strongly) "
    "and on the heat other solids give the same fluid upstream: write them as convection only for the same heated "
    "length, flow and neighbours. Not given where the flow enters at more than one temperature")


def interface_readouts(walls, to_fluid, inlet, outlet, entering=None) -> dict:
    """``{solid: {measure, mean_wall_temperature, heat_rate, references, h, notes}}``. An h is ``None`` with a note
    when there is no such reference; when the wall is warmer than the inlet temperature in part and cooler in part
    beyond rounding (the interface heats the fluid in part and cools it in part, so no one coefficient describes it;
    both h); when the flow does not enter at one temperature (``entering`` = (least, largest) beyond 1e-9 |T|: two
    inlets at different temperatures, or flow coming back in through an outlet), since the cup of all entering flow is
    then no temperature this wall sees (both h); when the heat rate to the fluid is at rounding level (1e-9 of the
    largest of the solids'); when the mean wall temperature equals the reference to rounding (1e-9 |T_ref|); or when
    T_w - T_ref and the heat rate have opposite signs. A coefficient also depends on the heat that other solids give
    the same fluid upstream (it raises the reference's fluid less than the wall's)."""
    references = {"inlet": inlet, "bulk_mean": None if inlet is None or outlet is None else 0.5 * (inlet + outlet)}
    out = {}
    largest = max([abs(float(v)) for v in to_fluid.values()] + [0.0])
    spread = None
    if entering is not None and entering[1] - entering[0] > 1e-9 * max(abs(entering[0]), abs(entering[1])):
        spread = (f"the flow enters at {entering[0]:.6g} K to {entering[1]:.6g} K (two inlets at different "
                  "temperatures, or flow coming back in through an outlet), so the mixing cup of all entering flow is "
                  "not a temperature this wall sees; compute h against the temperature of the flow that reaches it")
    for solid, (measure, integral, at) in walls.items():
        mean = integral / measure
        q = float(to_fluid.get(solid, 0.0))
        rec = {"measure": measure, "mean_wall_temperature": mean, "heat_rate": q, "references": references,
               "h": {}, "notes": {}}
        mixed = None
        if inlet is not None:
            diff, tol = at - inlet, 1e-9 * abs(inlet)
            if diff.min() < -tol and diff.max() > tol:
                mixed = (f"the wall is warmer than the inlet temperature in part and cooler in part "
                         f"({diff.min():.4g} K to {diff.max():.4g} K): it heats the fluid in part and cools it in "
                         "part, so one coefficient does not describe it")
        for name, ref in references.items():
            rec["h"][name] = None
            if ref is None:
                rec["notes"][name] = "no entering flow" if name == "inlet" else "no entering or no leaving flow"
            elif spread:
                rec["notes"][name] = spread
            elif abs(q) <= 1e-9 * largest:
                rec["notes"][name] = "the heat rate to the fluid is at rounding level"
            elif mixed:
                rec["notes"][name] = mixed
            elif abs(mean - ref) <= 1e-9 * abs(ref):
                rec["notes"][name] = f"the mean wall temperature equals the {name} temperature to rounding"
            elif (mean - ref) * q <= 0:
                rec["notes"][name] = (f"the mean wall temperature is {mean - ref:.4g} K from the {name} temperature "
                                      f"while the heat rate to the fluid is {q:.4g}: opposite signs")
            else:
                rec["h"][name] = q / (measure * (mean - ref))
        out[solid] = rec
    return out


def interface_summary(readouts, dimension, value_object) -> dict:
    """The summary's ``interface_by_solid`` from ``interface_readouts``."""
    def vo(value, quantity):
        return value_object(value, quantity) if value is not None else {**value_object(0.0, quantity), "value": None}
    measure, rate = ("length", "heat_rate_per_depth") if dimension == 2 else ("area", "heat_rate")
    out = {}
    for solid, r in readouts.items():
        out[solid] = {measure if dimension == 3 else "length_per_depth": vo(r["measure"], measure),
                      "mean_wall_temperature": vo(r["mean_wall_temperature"], "temperature"),
                      ("heat_rate_per_depth" if dimension == 2 else "heat_rate"): vo(r["heat_rate"], rate),
                      "reference_temperatures": {k: vo(v, "temperature") for k, v in r["references"].items()},
                      "heat_transfer_coefficient_against_inlet": vo(r["h"]["inlet"], "heat_transfer_coefficient"),
                      "heat_transfer_coefficient_against_bulk_mean": vo(r["h"]["bulk_mean"],
                                                                        "heat_transfer_coefficient")}
        if r["notes"]:
            out[solid]["heat_transfer_coefficient_note"] = dict(r["notes"])
    return out


def _signs(heat_kwargs) -> set:
    """The signs (+1, -1) of the heat sources and inward heat fluxes; zero entries count as absent."""
    out = set()
    source = heat_kwargs.get("heat_source_density")
    if isinstance(source, np.ndarray):                                              # one per element (a coupling)
        values = [source.min(), source.max()]
    else:
        values = list(source.values()) if isinstance(source, dict) else ([] if source is None else [source])
    values += list((heat_kwargs.get("inward_heat_flux") or {}).values())
    for v in values:
        v = float(v)
        if v != 0.0:
            out.add(1 if v > 0 else -1)
    return out


def temperature_beyond_given(mesh, temperature, order, heat_kwargs, dimension, outside_text=None) -> dict:
    """How far the solution leaves the given temperatures (the prescribed temperatures and the convection ambient
    temperatures): ``{"below_coldest": ..., "above_hottest": ...}``, each ``{"judged": True, "given", "extreme",
    "amount", "share", "warned", "region", "at"}`` or ``{"judged": False, "reason"}``. By the maximum principle, with
    every heat source and inward flux >= 0 no temperature lies below the coldest given one, and with every one <= 0
    none above the hottest; ``amount`` (K, >= 0) is the discretization's excess and ``share`` its part of the range
    max(T_max, hottest given) - min(T_min, coldest given). These are the definitions of the engine's resolution
    warning (W-TEMPERATURE-OUTSIDE-DATA, 1 % of that range); ``warned`` is True where the engine's text
    ``outside_text`` (the run's ``temperature_outside_data``) names that side, so the summary and the warning state
    one fact."""
    said = outside_text or ""
    T = np.asarray(temperature, dtype=float)
    given = [float(v) for v in (heat_kwargs.get("prescribed_temperature") or {}).values()]
    given += [float(a) for h, a in (heat_kwargs.get("convection") or {}).values() if float(h) > 0]
    signs = _signs(heat_kwargs)
    span = (max(float(T.max()), max(given)) - min(float(T.min()), min(given))) if given else 0.0
    xyz = _dof_coordinates(mesh, order, dimension)
    cells = _dof_cells(mesh, order, dimension)
    regions = np.asarray(mesh.regions)
    names = list(mesh.region_names)

    def region_of(dof):
        k = int(np.flatnonzero((cells == dof).any(axis=1))[0])
        return names[int(regions[k])]

    out = {}
    for side, bad, pick, bound in (("below_coldest", 1, np.argmin, min), ("above_hottest", -1, np.argmax, max)):
        if not given:
            out[side] = {"judged": False, "reason": "no prescribed or ambient temperature"}
            continue
        if -bad in signs:
            out[side] = {"judged": False, "reason": "a heat source or inward heat flux " + (
                "removes heat" if bad == 1 else "adds heat") + ", so the solution may lie " + (
                "below the coldest" if bad == 1 else "above the hottest") + " given temperature"}
            continue
        i = int(pick(T))
        limit = bound(given)
        amount = max(0.0, (limit - T[i]) if bad == 1 else (T[i] - limit))
        out[side] = {"judged": True, "given": limit, "extreme": float(T[i]), "amount": amount,
                     "share": amount / span if span > 0 else 0.0, "region": region_of(i),
                     "warned": ("falls to" if bad == 1 else "rises to") in said,
                     "at": [float(c) for c in xyz[i]]}
    return out


ENERGY_ROUNDING = 1e-9         # of the enthalpy the flow carries through its boundaries, as the engine's identities


def energy_rounding_floor(flows, rho_c_by_region, fluid_regions, temperature, interface_tag) -> float:
    """The smallest heat rate the energy balance can resolve: ENERGY_ROUNDING times the enthalpy the flow carries
    through its boundaries, max rho_c (fluid) * max |T| * the sum of each boundary's inflow and outflow. Where the
    water is at one temperature everywhere, every term of the balance is rounding of such sums (8e-12 W/m of 1.9e4)."""
    rho_c = max([float(rho_c_by_region[r]) for r in fluid_regions] + [0.0])
    through = sum(abs(v["inflow"]) + abs(v["outflow"]) for t, v in flows.items() if t != interface_tag)
    return ENERGY_ROUNDING * rho_c * float(np.max(np.abs(temperature))) * through
