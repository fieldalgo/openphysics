# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.elasticity3d``, ``mechanics.thermoelastic3d`` and ``mechanics.modes3d`` on hexahedra
(``mesh.element_type: "hexahedron"``; ``mesh3d_hexahedra`` makes the grid).

The documents, checks, words and results are those of the tetrahedral kinds (``mechanics3d``); the solves are
``galerkin.hexahedra``'s, 8 nodes a cell at ``element_order`` 1 and 27 at 2. The saved mesh is ``hexahedra`` and
``hexahedron_regions`` in place of the tetrahedra, under field layouts of their own.
"""
from __future__ import annotations

import time
from dataclasses import dataclass

import numpy as np

from . import _small_strain, _thermal_buckling, mechanics3d as m3, mesh3d_hexahedra as grid3, stress_maxima, thermal3d as t3, thermal3d_natural as natural_faces
from .diagnostics import DocumentError

#: displacement unknowns (3 x nodes) by element_order: at most this many in a static solve, and at most this many
#: factored; an eigenvalue solve is always factored. Set as the tetrahedral bounds are, on a compact cube
#: (docs/packages/simcase/mechanics_elasticity3d.md, "Hexahedra")
MAXIMUM_UNKNOWNS = {1: 520_000, 2: 310_000}
MAXIMUM_FACTORED_UNKNOWNS = {1: 65_000, 2: 73_000}
#: GiB: a static solve at element_order 2 above that bound may still factor while ``_factored_memory`` is at most this
FACTORED_MEMORY = 3.0


def _factored_memory(unknowns, cuts) -> float:
    """GiB, an estimate of the peak memory of a factored static solve at ``element_order`` 2; measured peaks were up to a fifth
    higher, for blocks and thick bars, which the limit of 3 for a machine of 4 allows for. The factors grow with
    the smallest cross-section of the grid, so a board or a bar needs much less than the cube of the bounds above (fitted to
    four shapes, checked on others: docs/packages/simcase/mechanics_elasticity3d.md, "Hexahedra")."""
    across = sorted(2 * int(np.sum(c)) + 1 for c in cuts)
    return 0.3 + 18e-6 * unknowns + 5e-9 * unknowns * 3 * across[0] * across[1]


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


#: the warning of a stress that is read from too few cells across a body
CELL_MEANS = "W-CELL-MEAN-STRESS"


def _fields(table):
    """A result's field table with the tetrahedra renamed."""
    named = {"tetrahedra": "hexahedra", "tetrahedron_regions": "hexahedron_regions"}
    places = {"tetrahedra": "hexahedra", "tetrahedron_connectivity": "hexahedron_connectivity",
              "tetrahedron_centroids": "hexahedra"}               # a flux is the cell's mean, as its stress
    return {named.get(k, k): (quantity, places.get(place, place), parts) for k, (quantity, place, parts) in table.items()}


CORNER_FIELD = {"corner_stress": ("stress", "hexahedron_corners", m3.FIELDS["stress"][2])}


class _HexResult:
    """What the hexahedral results change of the tetrahedral ones."""

    cells = "hexahedra"

    @property
    def tetrahedra(self):
        raise AttributeError("this result is on hexahedra; read result.hexahedra")

    @property
    def hexahedra(self):
        return self.mesh.hexes

    def cell_count(self) -> int:
        return self.mesh.num_cells

    def cell_arrays(self) -> dict:
        return {"hexahedra": np.asarray(self.mesh.hexes, dtype=np.int64),
                "hexahedron_regions": np.asarray(self.mesh.regions, dtype=np.int64)}

    def _support_centres(self) -> dict:
        def halves(f):                                        # a rectangle's corners come first, in order around it
            return np.concatenate([f[:, [0, 1, 2]], f[:, [0, 2, 3]]])
        return {key: m3.face_centre(self.mesh.nodes, halves(np.asarray(self.support_faces[key]))) for key in self.axes}

    def _support_shares(self, weight) -> dict:
        out = {key: np.zeros(3) for key in self.axes}
        for c in range(3):
            faces = {key: self.support_faces[key] for key, comps in self.axes.items() if c in comps}
            for key, value in grid3.shares_by_name(self.mesh.nodes, faces, self.solid.reaction_force[:, c],
                                                   self.mesh.order, weight).items():
                out[key][c] = value
        return out


class _HexSolid(_HexResult):
    """A hexahedral result with a stress: also at the corners of the cells, where a cell's mean leaves out bending."""

    @property
    def corner_stress(self):
        return self.solid.corner_stress

    @property
    def corner_von_mises_stress(self):
        """(H, 8) Pa at the corners of each cell, ``hexahedra[:, :8]``."""
        stress = np.asarray(self.solid.corner_stress)
        return m3.von_mises(stress.reshape(-1, 3, 3)).reshape(stress.shape[:2])

    def arrays(self) -> dict:
        return {**super().arrays(), "corner_stress": np.asarray(self.solid.corner_stress, dtype=float)}

    def _solid_summary(self, result, arrays):
        from .results_common import value_object
        super()._solid_summary(result, arrays)
        corner, out = self.corner_von_mises_stress, {}
        for key, value in result.items():
            out[key] = value
            if key == "maximum_von_mises_stress_by_region":
                out["maximum_corner_von_mises_stress_by_region"] = {
                    r: value_object(float(corner[self.mesh.regions == j].max(initial=0.0)), "maximum_von_mises_stress")
                    for j, r in enumerate(self.mesh.region_names)}
        result.clear()
        result.update(out)


class _Mesh:
    """The solver's mesh with what the results read of a tetrahedral one."""

    def __init__(self, grid, mesh, order):
        linear = grid.linear
        self.solver, self.linear, self.order = mesh, linear, order
        self.nodes, self.hexes, self.num_nodes = mesh.nodes, mesh.hexes, int(mesh.num_nodes)
        self.regions, self.region_names = linear.regions, linear.region_names
        self.tagged_faces, self.num_cells = linear.tagged_faces, int(linear.num_hexes)
        self.volumes = linear.volumes


class HexElasticity3DRunResult(_HexSolid, m3.Elasticity3DRunResult):
    """A ``mechanics.elasticity3d`` run on hexahedra: ``mesh`` (``nodes``, ``hexes`` (H, 8 | 27)), galerkin's
    ``HexElasticity3DResult`` as ``solid``, and the fields and summary of ``Elasticity3DRunResult``."""

    fields = {**_fields(m3.ELASTIC_FIELDS), **CORNER_FIELD}

    @property
    def strain_energy(self) -> float:
        """J: half the work of the nodal forces. The stress and strain are cell means here, whose product would leave out
        the bending inside a cell."""
        force = np.asarray(self.solid.applied_force) + np.asarray(self.solid.reaction_force)
        return 0.5 * float(np.sum(force * np.asarray(self.solid.displacement)))


class HexThermoelastic3DRunResult(_HexSolid, m3.Mechanics3DRunResult):
    """A ``mechanics.thermoelastic3d`` run on hexahedra: the heat (``HexSteadyHeat3DResult``) and the solid on one mesh."""

    fields = {**_fields(m3.FIELDS), **CORNER_FIELD}
    conductivity = None                 # set by the solve: W/(m K) per region

    def heat_rates_by_boundary(self) -> dict:
        if getattr(self, "_heat_rates", None) is None:
            self._heat_rates = grid3.shares_by_name(self.mesh.nodes, self.heat_faces, self.heat.reaction_heat_rate,
                                                    self.mesh.order)
        return dict(self._heat_rates)


class HexModes3DRunResult(_HexResult, m3.Modes3DRunResult):
    """A ``mechanics.modes3d`` run on hexahedra."""

    fields = _fields(m3.MODES_FIELDS)
    field_layout = None                 # set by the solve: by the order of the cells


def _size(nodes, order, factored, cuts):
    """Refuse a mesh over the size bound before it is built; whether the static solve may factor. ``cuts``: ``Blocks.cuts``."""
    n = 3 * nodes
    bound = MAXIMUM_FACTORED_UNKNOWNS[order] if factored else MAXIMUM_UNKNOWNS[order]
    if n > bound:
        _refuse(f"mesh.element_size: {nodes:,} nodes x 3 = {n:,} displacement unknowns on hexahedra of "
                f"{grid3.NODES[order]} nodes; the limit is {bound:,}. Use a larger mesh.element_size"
                + (" or element_order 1" if order == 2 else "") + "; the solve's memory and time grow quickly with size "
                "and depend on shape.", "mesh.element_size", "E-MESH-COUNT")
    return n <= MAXIMUM_FACTORED_UNKNOWNS[order] or (order == 2 and _factored_memory(n, cuts) <= FACTORED_MEMORY)


@dataclass(frozen=True)
class Hexahedra3DEstimate:
    """``estimate_hexahedra3d``'s result, exact: the component, the ``hexahedra``, the ``nodes`` of the mesh of the document's
    ``element_order`` and the ``nodes_per_cell`` (8 or 27), the limit on the cells in effect (``mesh.element_count_limit``),
    the largest ratio of a cell's sides, and ``diagnostics``: ``I-MESH-ESTIMATE``, and ``W-MESH-ASPECT`` where it applies."""

    component: str
    hexahedra: int
    nodes: int
    nodes_per_cell: int
    limit: int
    longest_over_shortest: float
    diagnostics: tuple
    route: str = grid3.ROUTE


def estimate_hexahedra3d(document) -> Hexahedra3DEstimate:
    """The size of the grid a document with ``mesh.element_type`` "hexahedron" is solved on, without building it.

    Raises the ``DocumentError`` that ``run`` raises before it builds the grid: a shape the grid cannot follow, more cells
    than the limit (``E-MESH-ESTIMATE``), more unknowns than the solve takes (``E-MESH-COUNT``)."""
    from .geometry_engine3d import DEFAULT_ELEMENT_COUNT_LIMIT
    from .schema import Document
    doc = (document if isinstance(document, Document) else Document.from_dict(document)).copy()
    if not grid3.wanted(doc.data):
        _refuse('estimate_hexahedra3d takes a document with mesh.element_type "hexahedron"', "mesh.element_type")
    doc.validate()
    physics = next(iter(doc.si["physics"].values()))
    order = int(physics["element_order"])
    blocks = grid3.Blocks(doc)
    blocks.check()
    nodes = blocks.node_count(order)
    _size(nodes, order, physics["type"] == "mechanics.modes3d", blocks.cuts)
    return Hexahedra3DEstimate(
        doc.component.name, blocks.count(), nodes, grid3.NODES[order],
        int((doc.data.get("mesh") or {}).get("element_count_limit", DEFAULT_ELEMENT_COUNT_LIMIT)), blocks.aspect()[0],
        tuple(d for d in doc.diagnostics if d.code in ("I-MESH-ESTIMATE", "W-MESH-ASPECT")))


def _lift(mesh, quads):
    return mesh.lift_faces(quads) if hasattr(mesh, "lift_faces") else np.asarray(quads, dtype=np.int64)


def _supports(doc, grid, mesh):
    """As ``mechanics3d.displacement_inputs`` of a kind whose supports do not move: ``(prescribed, {support: its (node, component) pairs}, {support: components},
    {support: its faces})``."""
    name, p = next(iter(doc.si["physics"].items()))
    owned, by_key, axes, faces = {}, {}, {}, {}
    holds = [("supports", key, kind) for key, kind in (p.get("supports") or {}).items()]
    holds += [("prescribed_displacement", key, comps) for key, comps in (p.get("prescribed_displacement") or {}).items()]
    for table, key, kind in holds:
        where = f"physics.{name}.{table}.{key}"
        mask = grid.select(key)
        if not mask.any():
            _refuse("selects no mesh face", where, "E-SELECTION-UNKNOWN")
        if table == "prescribed_displacement":
            axes[key] = tuple(sorted(m3.COMPONENTS.index(c) for c in kind))       # held at 0: any other value is refused
        elif kind == "fixed":
            axes[key] = (0, 1, 2)
        else:
            axis = _plane(grid, mask)
            if axis is None:
                _refuse(f"{where}: a roller needs one plane face normal to x, y or z; {key} is not one", where)
            axes[key] = (axis,)
        faces[key] = _lift(mesh, grid.faces[mask])
        by_key[key] = [(node, c) for node in np.unique(faces[key]).tolist() for c in axes[key] if (node, c) not in owned]
        owned.update(dict.fromkeys(by_key[key], key))
    return {pair: 0.0 for pair in sorted(owned)}, by_key, axes, faces


def _plane(grid, mask):
    """The axis normal to the one plane the selected faces lie in, or None."""
    axis, level = grid.axis[mask], grid.level[mask]
    return int(axis[0]) if np.all(axis == axis[0]) and np.all(level == level[0]) else None


def _tractions(doc, grid, by_key):
    """``({name: mask}, {name: [x, y, z] Pa})`` of the loads, with ``mechanics3d._load_inputs``' refusals."""
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    masks, values, paths = {}, {}, {}
    for kind in ("traction", "gauge_pressure"):
        for key, value in (p.get(kind) or {}).items():
            where = paths[key] = f"{path}.{kind}.{key}"
            mask = masks[key] = grid.select(key)
            if not mask.any():
                _refuse("selects no mesh face", where, "E-SELECTION-UNKNOWN")
            if kind == "traction":
                values[key] = [float(v) for v in value]
                continue
            axis = _plane(grid, mask)
            x = grid.linear.nodes[grid.faces[mask]]            # listed around the face, wound outward
            outward = None if axis is None else np.sign(np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0])[:, axis])
            if axis is None or not np.all(outward == outward[0]):
                _refuse(f"{where}: a pressure needs one plane face normal to x, y or z; {key} is not one (give a "
                        "traction)", where)
            values[key] = [-float(value) * float(outward[0]) if c == axis else 0.0 for c in range(3)]
    keys = list(masks)
    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            if np.any(masks[a] & masks[b]):
                _refuse(f"{path}: {a!r} and {b!r} share mesh faces and both carry a traction or gauge pressure; give that "
                        "face one entry", path)
    for c in range(3):
        holder = {node: key for key, pairs in by_key.items() for node, comp in pairs if comp == c}
        for key in keys:
            if values[key][c] == 0:
                continue
            for quad in grid.faces[masks[key]].tolist():
                if all(node in holder for node in quad):
                    owners = [holder[node] for node in quad]
                    _refuse(f"{paths[key]}: loads the {'xyz'[c]} component of a face whose {'xyz'[c]} displacement support "
                            f"{max(dict.fromkeys(owners), key=owners.count)!r} holds", paths[key])
    return masks, values


def _prepare(doc, factored):
    """The mesh and the checks the three kinds share before their loads."""
    order = m3.element_order(doc)
    start = time.perf_counter()
    blocks = grid3.Blocks(doc)
    blocks.check()
    may_factor = _size(blocks.node_count(order), order, factored, blocks.cuts)
    grid = grid3.Grid(doc, blocks)
    mesh = grid.mesh(order)
    fixed, by_key, axes, faces = _supports(doc, grid, mesh)
    route = "extrude" if grid.blocks.lone else "meshloom"      # how the body of a refusal is named, not a mesher
    cut = grid3.Tetrahedra(grid.linear)
    m3.check_rigid_motions(doc, cut, {pair: 0.0 for pair in fixed if pair[0] < cut.num_nodes}, route)
    return order, start, grid, mesh, may_factor, fixed, by_key, axes, faces, route, cut


def _solved(name, solve, nonfinite, what, mesh):
    try:
        return solve()
    except ValueError as exc:
        text = str(exc)
        if "direct_fallback is off" in text:
            raise DocumentError(
                f"mesh.element_size: {int(mesh.num_nodes):,} nodes x 3 = {3 * int(mesh.num_nodes):,} displacement unknowns "
                "are solved by iteration alone, and the iteration did not solve this model. Use a larger "
                "mesh.element_size; very thin or soft layers, and parts far from every support, make the iteration slow.",
                path="mesh.element_size", code="E-MESH-COUNT") from exc
        if "nonfinite" in text or "floating-point range" in text:
            _refuse(nonfinite, f"physics.{name}", "E-DOMAIN")
        raise DocumentError(f"physics.{name}: the {what} failed: {text}", path=f"physics.{name}",
                            code="E-CONTRACT") from exc


def _finite(name, solid, nonfinite):
    with np.errstate(over="ignore", invalid="ignore"):
        fields = (solid.displacement, solid.stress, solid.strain, m3.von_mises(solid.stress), solid.reaction_force,
                  solid.applied_force, solid.corner_stress)
        if not all(np.isfinite(np.asarray(a)).all() for a in fields):
            _refuse(nonfinite, f"physics.{name}", "E-DOMAIN")


def _finish(result, printed, verbose):
    from .thermal import log_lines_03
    result.log = log_lines_03(result.doc, printed)
    if verbose:
        print("\n".join(printed))
    result.summary()                    # validate complete output even without saving raw fields
    return result


def _warn_cell_means(doc, grid, fixed):
    """``W-CELL-MEAN-STRESS`` where few cells lie across a body that bends: the saved stress is each cell's mean."""
    from galerkin.slender_solid3d import MIN_ACROSS, cells_across
    from physmat.units import Diagnostic

    from .diagnostics import acknowledge
    found = cells_across(grid.linear, prescribed_displacement=fixed)
    if found is None or found[0] >= MIN_ACROSS * (1 - 1e-9):
        return
    cells, axis, thickness, reach = found
    comp = doc.component
    unit = 1e-12 * float(comp.pm_per_unit)
    lost = "all of the bending stress" if cells < 1.5 else f"about {100 / cells:.0f} % of the largest bending stress"
    said = (f"the body is {thickness / unit:.4g} {comp.length_unit} thick along {'xyz'[axis]} and reaches {reach / unit:.4g} "
            f"{comp.length_unit} from its supports, with about {cells:.2g} cells across the thickness (fewer than "
            f"{MIN_ACROSS}): stress, strain, von_mises_stress and maximum_von_mises_stress_by_region are the means of cells "
            f"and leave out {lost}. Read corner_stress and maximum_corner_von_mises_stress_by_region, or use a "
            f"mesh.element_size of at most {thickness / unit / MIN_ACROSS:.4g} {comp.length_unit}. Displacements and reactions "
            "are not affected")
    name = next(iter(doc.si["physics"]))
    reason = ((doc.data.get("physics") or {}).get(name, {}).get("accept") or {}).get(CELL_MEANS)
    diagnostic = Diagnostic(CELL_MEANS, "mesh.element_size", said)
    doc.diagnostics.append(diagnostic if reason is None else acknowledge(diagnostic, reason))


def _note_unbounded(doc, cut, kwargs, result, faces=None):
    """``I-STRESS-UNBOUNDED`` from the largest corner stress of each cell, on the grid cut into tetrahedra."""
    from types import SimpleNamespace
    worst = np.asarray(result.corner_von_mises_stress).reshape(len(cut.tets) // len(cut.CUT), -1).max(axis=1)
    stress_maxima.note(doc, cut, kwargs, np.repeat(worst, len(cut.CUT)), None if faces is None else SimpleNamespace(tagged_faces=faces))


def _solid_line(result):
    return (f"maximum_displacement {result.maximum_displacement:.12g} m at node {result.maximum_displacement_node}; "
            f"maximum_von_mises_stress {float(result.von_mises_stress.max(initial=0.0)):.12g} Pa (cell means), "
            f"{float(result.corner_von_mises_stress.max(initial=0.0)):.12g} Pa (cell corners)")


def solve_elastic(doc, verbose):
    from galerkin.hexahedra import solve_elasticity_hex_3d
    name, _p = doc.sole_physics()
    order, start, grid, mesh, may_factor, fixed, by_key, axes, faces, _route, cut = _prepare(doc, False)
    masks, values = _tractions(doc, grid, by_key)
    loaded = grid.mesh(order, {f"load:{key}": mask for key, mask in masks.items()}) if masks else mesh
    kwargs = m3.elastic_inputs(doc, grid.linear, fixed)
    _warn_cell_means(doc, grid, fixed)
    meshed = time.perf_counter()
    nonfinite = (f"physics.{name}: the elastic solve is not finite; check youngs_modulus, the traction, the "
                 "gauge_pressure and the body_force_density")
    solid = _solved(name, lambda: solve_elasticity_hex_3d(
        loaded, traction={f"load:{key}": value for key, value in values.items()} or None, direct_fallback=may_factor,
        **kwargs), nonfinite, "elastic solve", mesh)
    _finite(name, solid, nonfinite)
    m3._check_solved(name, solid, fixed, m3._load_scale(grid.linear, solid))
    timing = {"mesh": meshed - start, "solve": time.perf_counter() - meshed}
    _small_strain.note_hexahedra(doc, mesh, solid.displacement)
    checked = _small_strain.note_stretching(doc, mesh, solid.displacement, kwargs, direct_fallback=may_factor)
    result = HexElasticity3DRunResult(doc, _Mesh(grid, mesh, order), solid, grid3.ROUTE, by_key, {**timing, **checked}, None, axes)
    result.support_faces, result.field_layout = faces, grid3.layout("elasticity3d", order)
    _note_unbounded(doc, cut, {**kwargs, "traction": values}, result, {t: grid3.triangles(loaded.tagged_faces[f"load:{t}"][:, :4]) for t in values})
    return _finish(result, [doc.summary(), _solid_line(result), *_small_strain.note_time(checked)], verbose)


def solve_modes(doc, verbose):
    from galerkin.hexahedra import solve_structural_modes_hex_3d
    name, _p = doc.sole_physics()
    order, start, grid, mesh, _may_factor, fixed, by_key, axes, faces, _route, _cut = _prepare(doc, True)
    m3._check_mode_count(doc, mesh, fixed)
    kwargs = m3.modes_inputs(doc, grid.linear, fixed)
    meshed = time.perf_counter()
    nonfinite = f"physics.{name}: the eigen solve is not finite; check youngs_modulus and mass_density"
    modes = _solved(name, lambda: solve_structural_modes_hex_3d(mesh, **kwargs), nonfinite, "eigen solve", mesh)
    if not (np.isfinite(modes.frequency).all() and np.isfinite(modes.mass_normalized_displacement).all()):
        _refuse(nonfinite, f"physics.{name}", "E-DOMAIN")
    result = HexModes3DRunResult(doc, _Mesh(grid, mesh, order), modes, grid3.ROUTE, by_key,
                                 {"mesh": meshed - start, "solve": time.perf_counter() - meshed}, None, axes)
    result.support_faces, result.field_layout = faces, grid3.layout("modes3d", order)
    return _finish(result, [doc.summary(), "frequencies " + ", ".join(f"{f:.12g}" for f in modes.frequency) + " Hz"],
                   verbose)


def _heat(doc, grid, mesh, order):
    """The heat solve's ``(mesh, keyword arguments, {fixed-temperature name: faces})``, with the refusals of the
    tetrahedral kind (``thermal3d.prescribed_nodes``, ``thermal3d_natural.check``)."""
    name, p = next(iter(doc.si["physics"].items()))
    path = f"physics.{name}"
    fixed, holder, faces, held_by = {}, {}, {}, np.full(len(grid.faces), None, dtype=object)
    for key, value in (p.get("prescribed_temperature") or {}).items():
        where = f"{path}.prescribed_temperature.{key}"
        mask = grid.select(key, f"prescribed_temperature.{key}")
        if not mask.any():
            _refuse("selects no mesh node", where, "E-SELECTION-UNKNOWN")
        faces[key] = _lift(mesh, grid.faces[mask])
        held_by[mask & (held_by == None)] = key                             # noqa: E711 (elementwise)
        for node in np.unique(faces[key]).tolist():
            if fixed.setdefault(node, float(value)) != float(value):
                first, base = holder[node], f"{path}.prescribed_temperature"
                _refuse(f"{where}: {first} and {key} share nodes and fix them at {t3.authored_entry(doc, base, first, 'K')} "
                        f"and {t3.authored_entry(doc, base, key, 'K')}; choose faces that do not touch, or give both the "
                        "same temperature.", where)
            holder.setdefault(node, key)
    claims, natural = {}, {"inward_heat_flux": {}, "convection": {}}
    for group, label in m3.NATURAL.items():
        for key, value in (p.get(group) or {}).items():
            where = f"{path}.{group}.{key}"
            mask = grid.select(key)
            if not mask.any():
                _refuse("selects no mesh face", where, "E-SELECTION-UNKNOWN")
            held = next((k for k in p.get("prescribed_temperature") or {} if k in set(held_by[mask])), None)
            if held is not None:
                natural_faces.refuse_held(key, held, label, where)
            other = next((k for k, (_tag, taken) in claims.items() if np.any(taken & mask)), None)
            if other is not None:
                natural_faces.refuse_shared(other, key, where)
            claims[key] = f"heat:{key}", mask
            natural[group][f"heat:{key}"] = float(value) if group == "inward_heat_flux" else (
                float(value["heat_transfer_coefficient"]), float(value["ambient_temperature"]))
    materials, conductivity = doc.si["materials"], {}
    from .thermal_conductivity_table import is_table
    for region, material in t3._region_materials(doc, grid.linear).items():
        value = materials[material]["thermal_conductivity"]
        if is_table(value):
            _refuse(f"materials.{material}.thermal_conductivity: hexahedra take a constant, not a table over temperature; "
                    "remove mesh.element_type to use the table", f"materials.{material}.thermal_conductivity")
        conductivity[region] = float(value)
    source = p.get("heat_source_density")
    if isinstance(source, dict):
        by_region = {}
        route = "extrude" if grid.blocks.lone else "meshloom"
        for key, names in t3.source_keys(doc.component, route, set(grid.linear.region_names), grid.blocks.complex, source,
                                         path).items():
            by_region.update(dict.fromkeys(names, float(source[key])))
        source = {r: by_region.get(r, 0.0) for r in grid.linear.region_names}
    elif source is not None:
        source = float(source)
    heated = grid.mesh(order, dict(claims.values())) if claims else mesh
    return heated, {"thermal_conductivity": conductivity, "prescribed_temperature": dict(sorted(fixed.items())),
                    "heat_source_density": source, **{group: values or None for group, values in natural.items()}}, faces


def solve_thermoelastic(doc, verbose):
    from galerkin import Mesh3D
    from galerkin.hexahedra import solve_steady_heat_hex_3d, solve_thermoelasticity_hex_3d
    name, _p = doc.sole_physics()
    path = f"physics.{name}"
    order, start, grid, mesh, may_factor, fixed, by_key, axes, faces, route, cut = _prepare(doc, False)
    heated, heat_kwargs, heat_faces = _heat(doc, grid, mesh, order)
    linear = heated if order == 1 else heated.linear_mesh
    t3.check_anchors(doc, grid3.Tetrahedra(linear), route, {**heat_kwargs, "prescribed_temperature": {
        n: t for n, t in heat_kwargs["prescribed_temperature"].items() if n < linear.num_nodes}})
    mech = m3.mechanics_inputs(doc, grid.linear, fixed)
    _warn_cell_means(doc, grid, fixed)
    meshed = time.perf_counter()
    try:
        heat = solve_steady_heat_hex_3d(heated, **heat_kwargs)
    except ValueError as exc:
        raise DocumentError(f"{path}: the steady heat solve failed: {exc}", path=path, code="E-CONTRACT") from exc
    temperature = np.asarray(heat.temperature)
    if not np.isfinite(temperature).all():
        _refuse(f"{path}: the steady temperature is not finite; check the heat flux, sources and convection", path,
                "E-DOMAIN")
    grid3.flag_corners(doc, heated, linear, heat_kwargs, temperature)
    if float(temperature.min()) < 0:
        _refuse(f"{path}: the steady temperature falls to {float(temperature.min()):.6g} K, below 0 K; check the heat "
                "flux, sources and convection", path, "E-DOMAIN")
    nonfinite = (f"{path}: the thermal strain or the elastic solve is not finite; check linear_expansion_coefficient, "
                 "youngs_modulus and the temperatures")
    with np.errstate(over="ignore", invalid="ignore"):
        scale = m3.load_scale(cut, temperature[:cut.num_nodes], mech)
    if not np.isfinite(scale):
        _refuse(nonfinite, path, "E-DOMAIN")
    solid = _solved(name, lambda: solve_thermoelasticity_hex_3d(mesh, temperature=temperature, direct_fallback=may_factor,
                                                                **mech), nonfinite, "elastic solve", mesh)
    _finite(name, solid, nonfinite)
    m3._check_solved(name, solid, fixed, scale)
    _small_strain.note_hexahedra(doc, mesh, solid.displacement)         # the stretching of a heated body is not estimated
    _thermal_buckling.note(doc, Mesh3D(cut.nodes, cut.tets, regions=cut.regions, region_names=cut.region_names),
                           np.repeat(np.asarray(solid.stress), 6, axis=0), mech, temperature)
    result = HexThermoelastic3DRunResult(doc, _Mesh(grid, mesh, order), heat, solid, grid3.ROUTE, heat_kwargs, None, by_key,
                                         {"mesh": meshed - start, "solve": time.perf_counter() - meshed}, None, axes)
    result.support_faces, result.heat_faces = faces, heat_faces
    result.conductivity = np.array([heat_kwargs["thermal_conductivity"][r] for r in grid.linear.region_names])
    result.field_layout = grid3.layout("thermoelastic3d", order)
    _note_unbounded(doc, cut, mech, result)
    from .thermal import hottest_lines, in_celsius, source_lines
    return _finish(result, [doc.summary(), f"temperature: {temperature.min():.12g} K to {temperature.max():.12g} K"
                            + in_celsius(doc, temperature), *hottest_lines(doc, result.hottest_by_region()),
                            *source_lines(grid.linear, grid.linear.hexes, heat_kwargs.get("heat_source_density")),
                            _solid_line(result)], verbose)
