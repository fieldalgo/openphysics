# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Shared tetrahedral thermal loads, boundary assembly and implicit time integration."""
from collections.abc import Mapping
from collections import OrderedDict
import math

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu as _scipy_splu

from .core.solve import DEFAULT_ORDERING, factored, spd_factor


def splu(matrix, **options):
    """SuperLU's factor (``scipy.sparse.linalg.splu``); without options, those of a symmetric positive
    definite matrix (``core.solve.spd_options``: a symmetric ordering, no pivoting), retried with SciPy's
    default ordering and pivoting if exactly singular (``core.solve.spd_factor``). The one place this
    module factors, so that a caller can watch or replace it."""
    return factored(_scipy_splu, matrix, **options) if options else spd_factor(_scipy_splu, matrix)

from .core.factor_notes import note as _note

from ._elimination import Elimination
from ._heat_kernels import source_load_3d as _source_load_3d
from ._public import refuse_text
from ._tetra_materials import conductivity_level, conductivity_property, refuse_live_3d, refuse_tensor, region_property
from ._thermal_contact3d import TransientContact, contact_faces
from .assembly3d import assemble_mass_3d as _assemble_mass_3d
from .assembly3d import assemble_stiffness_3d as _assemble_stiffness_3d
from .core.checks import finite_scalar, real_array
from .core.tets import refuse_subnormal_volumes
from .mesh3d import Mesh3D


RATE_FIELDS = (
    "generated_heat_rate", "outward_prescribed_heat_rate", "outward_convective_heat_rate",
    "reaction_heat_rate", "heat_storage_rate", "residual_heat_rate",
)


def element_source(mesh, heat_source):
    """(T,) W/m^3: scalar, region table, element array or centroid callback."""
    if callable(heat_source) and not isinstance(heat_source, Mapping):
        centroids = mesh.nodes[mesh.tets].mean(axis=1)
        centroids.flags.writeable = False
        values = heat_source(centroids)
        refuse_live_3d(values, "heat_source_density")
        values = np.asarray(values, dtype=float)
        if values.shape != (mesh.num_tets,) or not np.all(np.isfinite(values)):
            raise ValueError("heat_source_density callback must return finite (T,) W/m^3 at the centroids")
        return values
    refuse_live_3d(heat_source, "heat_source_density")
    if not isinstance(heat_source, Mapping) and np.ndim(heat_source) != 0:
        values = np.asarray(heat_source)
        if values.dtype.kind in "fiu" and values.shape == (mesh.num_tets,):
            values = values.astype(float)
            if np.all(np.isfinite(values)):
                return values
        raise ValueError("heat_source_density must contain one finite value per tetrahedron")
    return region_property(mesh, heat_source, "heat_source_density", positive=False)


def prescribed_nodes(mesh, exterior_faces, dirichlet):
    if not isinstance(dirichlet, Mapping):
        raise ValueError("prescribed_temperature must map exterior node indices to temperatures in K")
    boundary = set(np.unique(exterior_faces).tolist())
    prescribed = {}
    for node, value in dirichlet.items():
        if isinstance(node, str) and node in mesh.tagged_faces:
            raise ValueError(f"prescribed_temperature maps node numbers to K, not the face tag {node!r}: give "
                             f"{{int(n): value for n in np.unique(mesh.tagged_faces[{node!r}])}}")
        if isinstance(node, (bool, np.bool_)) or not isinstance(node, (int, np.integer)):
            raise ValueError("Dirichlet node indices must be integers")
        if not 0 <= node < mesh.num_nodes or int(node) not in boundary:
            raise ValueError(f"Dirichlet node {node} must lie on the exterior mesh boundary")
        refuse_live_3d(value, "Dirichlet temperature")
        prescribed[int(node)] = finite_scalar(value, "Dirichlet temperature")
    return prescribed


def fully_prescribed_tag(label) -> str:
    """The refusal of a natural tag whose every face is fully prescribed (the linear and the quadratic
    solvers give the same words)."""
    return (f"{label} lies entirely on prescribed-temperature nodes (every face fully prescribed), so it "
            "changes no temperature; it needs a face with at least one node that is not fixed")


def natural_faces(mesh, exterior_faces, prescribed, inward_heat_flux, convection):
    """Yield validated triangles, areas and constant data for each natural tag."""
    for name, data in (("inward_heat_flux", inward_heat_flux), ("convection", convection)):
        if data is not None and not isinstance(data, Mapping):
            raise ValueError(f"{name} must map exterior face tags to boundary values")
    if not inward_heat_flux and not convection:
        return
    exterior = {tuple(face) for face in exterior_faces}
    for kind, data in (("inward_heat_flux", inward_heat_flux), ("convection", convection)):
        used = set()
        for tag, value in (data or {}).items():
            label = f"{kind} on {tag!r}"
            if tag not in mesh.tagged_faces or not len(mesh.tagged_faces[tag]):
                raise ValueError(f"{label} needs a nonempty exterior face tag")
            faces = mesh.tagged_faces[tag]
            # A triangle whose three nodes are all prescribed (a corner triangle where two
            # fixed faces meet) loads prescribed rows only: it changes the reactions and the
            # rates, never a free temperature, so it is assembled and counted. A tag made only
            # of such triangles (a condition on a fixed face, or on a face one element across
            # between two fixed faces) would change nothing: refused.
            effective = False
            for face in np.sort(faces, axis=1):
                key = tuple(face)
                if key not in exterior:
                    raise ValueError(f"{label} includes a non-exterior face")
                if key in used:
                    raise ValueError(f"{label} includes a duplicate face")
                effective = effective or not all(node in prescribed for node in key)
                used.add(key)
            if not effective:
                raise ValueError(fully_prescribed_tag(label))
            refuse_live_3d(value, label)
            if kind == "inward_heat_flux":
                value = finite_scalar(value, label)
            else:
                if isinstance(value, (str, bytes, Mapping)):
                    raise ValueError(f"{label} must be a (h, ambient_temperature) pair")
                try:
                    h, ambient = value
                except (TypeError, ValueError) as exc:
                    raise ValueError(f"{label} must be a (h, ambient_temperature) pair") from exc
                h = finite_scalar(h, f"{label} coefficient")
                if h < 0:
                    raise ValueError(f"{label} coefficient must be >= 0")
                value = h, finite_scalar(ambient, f"{label} ambient temperature")
            points = mesh.nodes[faces]
            area = 0.5 * np.linalg.norm(np.cross(points[:, 1] - points[:, 0],
                                                points[:, 2] - points[:, 0]), axis=1)
            if not np.all(np.isfinite(area) & (area > 0)):
                raise ValueError(f"{label} requires finite, positive face areas")
            yield kind, faces, area, value


def reference_temperatures(count, labels, prescribed, samples):
    anchored = np.zeros(count, dtype=bool)
    offsets = np.zeros(count)
    for node, value in prescribed.items():
        component = labels[node]
        if not anchored[component]:
            offsets[component] = value
            anchored[component] = True
    for kind, faces, _, value in samples:
        if kind == "convection" and value[0] > 0:
            components = np.unique(labels[faces[:, 0]])
            unanchored = components[~anchored[components]]
            offsets[unanchored] = value[1]
            anchored[unanchored] = True
    return offsets, anchored


def conductivity_regions(num_nodes, tets, pairs, k, links=None):
    """``(regions, labels)`` of the equal-conductivity node regions.

    A node takes the largest conductivity of its tetrahedra, and an edge joins two nodes of the same
    value: a node on an interface belongs to the stiffer side, and an edge between two regions lies
    only in tetrahedra of the lower conductivity. ``links`` (strong thermal contacts) join coincident
    traces the same way: linked nodes take the largest value among them and stay in one region, so a
    strong contact never carries a reference difference. Each region lies in one thermal component
    and one strongly linked contact region."""
    level = np.zeros(num_nodes)
    np.maximum.at(level, tets.ravel(), np.repeat(k, tets.shape[1]))
    if links is not None and links.nnz:
        groups, member = connected_components(links, directed=False)
        top = np.zeros(groups)
        np.maximum.at(top, member, level)
        level = top[member]
        joined = links.tocoo()
        pairs = np.vstack([pairs, np.column_stack([joined.row, joined.col])])
    same = pairs[level[pairs[:, 0]] == level[pairs[:, 1]]]
    graph = sp.coo_matrix((np.ones(len(same)), (same[:, 0], same[:, 1])), shape=(num_nodes,) * 2)
    return connected_components(graph, directed=False)


def regional_references(split, labels, offsets, prescribed, samples=()):
    """Each region's reference temperature; None when that changes nothing.

    ``labels`` and ``offsets`` are the parent partition (components, or contact regions) and its
    references. A region takes its first prescribed value; in a parent without one (anchored by
    convection), the ambient of the first positive convection on the region; else the parent's
    reference. Also returns which regions have their own prescribed value and which are to be
    estimated after a refused solve: those without one, in a parent that has one or that holds
    several regions."""
    regions, local = split
    reference, own = reference_temperatures(regions, local, prescribed, ())
    _, first = np.unique(local, return_index=True)
    parent = labels[first]
    held = np.zeros(len(offsets), dtype=bool)
    held[parent[own]] = True
    ambient, cooled = reference_temperatures(regions, local, {}, samples)
    cooled &= ~held[parent]
    reference[cooled] = ambient[cooled]
    rest = ~own & ~cooled
    reference[rest] = offsets[parent[rest]]
    several = np.bincount(parent, minlength=len(offsets)) > 1
    estimated = ~own & (held[parent] | several[parent])
    if np.array_equal(reference[local], offsets[labels]) and not estimated.any():
        return None
    return local, reference, own, estimated


def refuse_nonconservative(conduction):
    """Refuse a conductance matrix whose rows do not sum to zero within their rounding.

    A P1 conductance annihilates constants, and its assembled rows sum to at most about 2 eps of
    their absolute sum (324 box meshes with jittered nodes, 1e-4 to 1e3 m, conductivities 1e-3 to
    1e8, ratios up to 1e11); the bound here is 64 eps. A diagonal leak, a hidden heat sink, acts on
    the temperature itself, while the solves work on the rise above reference temperatures that
    follow the solution: their heat balance would see only the leak on the rise. This check sees it
    whatever the references."""
    rows = sp.csr_matrix(conduction)
    total = np.asarray(rows.sum(axis=1)).ravel()
    size = np.asarray(abs(rows).sum(axis=1)).ravel()
    if not np.all(np.abs(total) <= 64 * np.finfo(float).eps * size):
        raise ValueError("the assembled conductance fails the heat balance: a row sum exceeds 64 eps of the row "
                         "(a non-conservative conductance, a hidden heat sink or source)")


def convective_subregions(split, conduction_row, convection_row, robin, fixed):
    """``split`` with the nodes whose convection row outweighs their conduction row
    (``sum_j |H_ij| > sum_j |K_ij|``, not prescribed) moved into regions of their own: one per
    connected set of such nodes on convective triangles inside one region. A large h holds those
    nodes near their ambient while the rest of a soft region follows its other boundaries, so one
    reference cannot serve both; the terms between the parts enter by ``cross_region_rates``, whose
    rounding scales with the soft conductance. Returns ``split`` itself when no node moves."""
    count, labels = split
    moved = (convection_row > conduction_row) & ~fixed
    if not moved.any():
        return split
    coo = robin.tocoo()
    keep = moved[coo.row] & moved[coo.col] & (labels[coo.row] == labels[coo.col])
    graph = sp.coo_matrix((np.ones(int(keep.sum())), (coo.row[keep], coo.col[keep])), shape=robin.shape)
    _, parts = connected_components(graph, directed=False)
    relabeled = labels.copy()
    relabeled[moved] = count + parts[moved]
    _, relabeled = np.unique(relabeled, return_inverse=True)
    return int(relabeled.max()) + 1, relabeled


def weighted_region_means(labels, temperature, weight, count):
    """Each region's mean temperature weighted by ``weight`` (each node's conductance row)."""
    return (np.bincount(labels, weights=weight * temperature, minlength=count)
            / np.bincount(labels, weights=weight, minlength=count))


def cross_region_rates(stiffness, node_reference):
    """``K T0`` from the off-diagonal entries, ``sum_j K_ij (T0_j - T0_i)``, and its absolute scale.

    Exact for a conductance matrix whose rows sum to zero; the terms are nonzero only on edges
    between regions, so no product of a large entry and a large temperature is formed."""
    coo = stiffness.tocoo()
    jump = node_reference[coo.col] - node_reference[coo.row]
    crossing = jump != 0
    rows, terms = coo.row[crossing], coo.data[crossing] * jump[crossing]
    n = len(node_reference)
    return np.bincount(rows, weights=terms, minlength=n), np.bincount(rows, weights=np.abs(terms), minlength=n)


def convection_straddle(samples, node_reference):
    """``H T0`` minus what ``boundary_system`` already shifted, on convective triangles whose nodes
    have different references: ``h A / 12 (1 + I) (T0_f - T0_f[0])`` per triangle."""
    rates = np.zeros(len(node_reference))
    for kind, faces, area, value in samples:
        if kind != "convection" or value[0] == 0:
            continue
        jump = node_reference[faces] - node_reference[faces[:, :1]]
        mixed = np.any(jump != 0, axis=1)
        if mixed.any():
            jump = jump[mixed]
            np.add.at(rates, faces[mixed],
                      (value[0] * area[mixed] / 12)[:, None] * (jump + jump.sum(axis=1, keepdims=True)))
    return rates


def convective_ambient(samples, labels, offsets):
    """``h A / 3 (T_amb - T0)`` per convective triangle node, with the reference of the triangle's
    first node; the ambient term of ``boundary_system``."""
    ambient = np.zeros(len(labels))
    for kind, faces, area, value in samples:
        if kind != "convection" or value[0] == 0:
            continue
        h, temperature = value
        np.add.at(ambient, faces, (h * area * (temperature - offsets[labels[faces[:, 0]]]) / 3)[:, None])
    return ambient


class FollowingReferences:
    """Regional reference temperatures that follow a transient solution.

    A fixed reference keeps a conductive region's drift from it in the increments, and K (T - T0)
    then rounds about eps |K| |T - T0| per row: 5e-7 of the heat rate at a conductivity ratio of
    1e8 for a region that warmed 40 K away from its reference. Before each interval, every region
    without its own prescribed value moves its reference to its current mean temperature weighted
    by each node's conductance row, ``sum_j |K_ij| + |H_ij|``: the conductive bulk where the
    region is stiff, the convective face where a large h holds it near its ambient. The terms
    between regions (``cross_region_rates``) and the convective ambient (with
    ``convection_straddle``) follow. Regions with a prescribed value keep it, so prescribed nodes
    keep a zero increment. The move is the representable difference of the two references, so
    ``shifted + reference`` changes only by its own rounding."""

    def __init__(self, conduction, robin, samples, labels, reference, movable, weight):
        self.conduction, self.robin, self.samples, self.labels = conduction.tocoo(), robin, samples, labels
        self.movable, self.weight = movable, weight
        self.total = np.bincount(labels, weights=weight, minlength=len(reference))
        self._set(np.asarray(reference, dtype=float).copy())

    def _set(self, reference):
        self.reference, self.node = reference, reference[self.labels]
        self.cross, self.scale = cross_region_rates(self.conduction, self.node)
        self.ambient = (convective_ambient(self.samples, self.labels, reference)
                        - convection_straddle(self.samples, self.node))

    def conducted(self, stiffness, increment):
        """``stiffness @ increment`` with the weighted mean increment of each region without a
        prescribed value taken out first and its conduction entered by ``cross_region_rates``: a
        conductive region that warms by dT in one interval otherwise rounds about eps |K| |dT| per
        row. A region with a prescribed node keeps it at a zero increment and is left as it is."""
        mean = np.bincount(self.labels, weights=self.weight * increment, minlength=len(self.reference)) / self.total
        uniform = np.where(self.movable, mean, 0.0)[self.labels]
        return stiffness @ (increment - uniform) + self.robin @ uniform + cross_region_rates(
            self.conduction, uniform)[0]

    def drift(self, shifted):
        """Each region's move to the conductance-weighted mean of ``shifted`` (zero where it has a
        prescribed value): the representable difference of the moved and the current reference."""
        mean = np.bincount(self.labels, weights=self.weight * shifted, minlength=len(self.reference)) / self.total
        return np.where(self.movable, self.reference + mean, self.reference) - self.reference

    def move(self, drift):
        """Move each region's reference by ``drift`` (one value per region)."""
        if np.any(drift):
            self._set(self.reference + drift)

    def follow(self, shifted):
        """``shifted`` relative to references moved to the regions' current mean temperatures."""
        drift = self.drift(shifted)
        if not np.any(drift):
            return shifted
        self.move(drift)
        return shifted - drift[self.labels]


def boundary_system(samples, labels, offsets):
    """Exact P1 triangle integrals for constant prescribed flux and convection."""
    n = len(labels)
    outward = np.zeros(n)
    ambient = convective_ambient(samples, labels, offsets)
    robin = sp.csr_matrix((n, n))
    for kind, faces, area, value in samples:
        if kind == "inward_heat_flux":
            np.add.at(outward, faces, (-value * area / 3)[:, None])
            continue
        h, temperature = value
        if h == 0:
            continue
        weighted_area = h * area
        entries = weighted_area[:, None, None] / 12 * (np.ones((3, 3)) + np.eye(3))
        robin += sp.coo_matrix((entries.ravel(), (np.repeat(faces, 3, axis=1).ravel(),
                                                   np.tile(faces, (1, 3)).ravel())), shape=(n, n))
    return robin, outward, ambient


def uniform_shift_terms(mesh, *, thermal_conductivity, volumetric_heat_capacity, prescribed_temperature=None,
                        convection=None):
    """``(1^T M_FF 1 in J/K, 1^T H_FF 1 in W/K, -1^T K_FD 1 in W/K)`` of the system a transient 3D solve
    integrates, from the same capacity M, conductance K and convection H it assembles; F are the free nodes
    and D the prescribed ones. Each is a sum of matrix entries, exactly 0.0 when there is no convection or
    no prescribed node. Raising every free node by 1 K over an interval dt takes the heat rate
    ``1^T M_FF 1 / dt + 1^T H_FF 1 - 1^T K_FD 1``."""
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("volumetric_heat_capacity", volumetric_heat_capacity),
                        ("prescribed_temperature", prescribed_temperature), ("convection", convection)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh3D):
        raise TypeError("uniform_shift_terms takes a galerkin.Mesh3D")
    mesh.check()
    exterior = mesh.boundary_faces()
    prescribed = prescribed_nodes(mesh, exterior, {} if prescribed_temperature is None else prescribed_temperature)
    fixed = np.array(sorted(prescribed), dtype=int)
    free = np.setdiff1d(np.arange(mesh.num_nodes), fixed)
    k = region_property(mesh, thermal_conductivity, "thermal_conductivity", positive=True)
    capacity = region_property(mesh, volumetric_heat_capacity, "volumetric_heat_capacity", positive=True,
                               elements=True)
    samples = list(natural_faces(mesh, exterior, prescribed, None, convection))
    robin, _outward, _ambient = boundary_system(samples, np.zeros(mesh.num_nodes, dtype=int), np.zeros(1))
    mass = _assemble_mass_3d(mesh, capacity)
    conductance = _assemble_stiffness_3d(mesh, k)
    free_capacity = float(mass[free][:, free].sum()) if free.size else 0.0
    free_convective = float(robin[free][:, free].sum()) if free.size and robin.nnz else 0.0
    fixed_coupling = -float(conductance[free][:, fixed].sum()) if free.size and fixed.size else 0.0
    return free_capacity, free_convective, fixed_coupling


# A step reuses a held factorization of step size k when |dt - k| <= _STEP_GROUPING k +
# _TIME_ROUNDING eps max(|t_0|, |t_end|) (the rounding of the times, which follows the grid's
# origin t_0 as well as the step's end), followed by one refinement solve with its own matrix;
# the tolerance is used only while it is at most _GROUPING_CAP k. At most _FRESH factorizations
# that have not been reused are held, and _FACTORIZATIONS in all; a factorization counts as
# reused once a later step uses it, or when its size matches one of the last _SEEN built sizes.
_STEP_GROUPING = 1e-12
_TIME_ROUNDING = 8
_GROUPING_CAP = 1e-8
_FRESH = 4
_FACTORIZATIONS = 8
_SEEN = 64


def time_steps(time):
    """The checked time samples (s) and their step sizes, as the transient 3D solvers take them."""
    times = real_array(time, "time")
    if times.ndim != 1 or times.size < 2:
        raise ValueError("time must contain at least two sample times in seconds")
    with np.errstate(over="ignore"):
        steps = np.diff(times)
    if not np.all(np.isfinite(steps) & (steps > 0)):
        raise ValueError("time intervals must be finite and strictly positive")
    return times, steps


class StepFactorizations:
    """Which step sizes one transient integration factors, and which it holds.

    The integrator passes ``build`` (a step size -> its factorization) and keeps the values;
    the factorization plan passes ``build=None`` and only counts. ``limits=False`` lifts the
    fresh and total limits, so ``made`` is the number of step-size groups.

    Exact keys, as before this cache was changed, with thermal contact (whose interval system
    is built from dt itself) and wherever the grouping tolerance exceeds its cap: such a
    factorization counts as reused, so only the limit of _FACTORIZATIONS applies, least
    recently used first, and the step needs no refinement. Otherwise a held step size k is
    reused within 1e-12 k + 8 eps max(|t_0|, |end_time|): float grids such as
    linspace(0, 7, 201) give step sizes that differ in the last bits, and t + linspace(...)
    segments far from t = 0 give one nominal step a spread of a few ulp(t). A factorization
    is fresh until a later step uses it (a hit) unless its size matches one of the last
    _SEEN built sizes; at most _FRESH fresh factorizations are held, so a grid that never
    repeats a step (a geometric one) keeps at most four alive. Every eviction happens before
    the new factorization is built.
    """

    def __init__(self, origin, contact, build=None, *, limits=True):
        self.origin, self.contact, self.build, self.limits = abs(float(origin)), bool(contact), build, limits
        self.held = OrderedDict()       # step size -> factorization, least recently used first
        self.proven = {}                # held step size -> reused (True) or fresh (False)
        self.built = OrderedDict()      # the last _SEEN step sizes factored (floats only)
        self.made = self.held_at_most = 0

    def tolerance(self, key, end_time):
        """The grouping tolerance for a held step size, or None beyond the cap (exact keys).

        The times' rounding is a few ulp of the larger of the origin and the step's end: a grid
        written as t_0 + ... from a far negative t_0 keeps ulp(t_0) near t = 0."""
        value = _STEP_GROUPING * key + _TIME_ROUNDING * np.finfo(float).eps * max(self.origin, abs(end_time))
        return value if value <= _GROUPING_CAP * key else None

    def match(self, keys, dt, end_time):
        if dt in keys:
            return dt
        if not self.contact:
            for key in keys:
                value = self.tolerance(key, end_time)
                if value is not None and abs(dt - key) <= value:
                    return key
        return None

    def group_count(self, times, steps):
        """The factorizations the steps would build if none were dropped: the step-size groups.

        With nothing dropped a step builds exactly when no size built before matches it, so the
        count does not depend on which matching size the cache's order would return. A match
        needs |dt - k| <= tolerance(k) <= _GROUPING_CAP k, so log2(k) lies in
        [log2(dt) - log2(1 + cap), log2(dt) - log2(1 - cap)] (taken in logarithms, so that no
        step near the largest or the smallest double overflows); the built sizes are bucketed by
        log2 in buckets of width log2(1 + 2 cap), the window's buckets (one more on each side)
        are searched, and each candidate is tested with tolerance() itself. About constant work per step, where
        lifting the limits of factor() compares every miss with every built size.
        """
        built, buckets, count = set(), {}, 0
        cap = _GROUPING_CAP
        width = math.log1p(2 * cap) / math.log(2) if 0 < cap < 0.5 else None
        if width is not None:
            below, above = math.log1p(cap) / math.log(2), -math.log1p(-cap) / math.log(2)
        for i, step in enumerate(steps):
            dt, end_time = float(step), float(times[i + 1])
            if dt in built:
                continue
            match = False
            if not self.contact and cap > 0:
                if width is None:
                    candidates = built
                else:
                    centre = math.log2(dt)
                    low = math.floor((centre - below) / width) - 1
                    high = math.floor((centre + above) / width) + 1
                    candidates = (key for bucket in range(low, high + 1) for key in buckets.get(bucket, ()))
                for key in candidates:
                    value = self.tolerance(key, end_time)
                    if value is not None and abs(dt - key) <= value:
                        match = True
                        break
            if not match:
                built.add(dt)
                if width is not None:
                    buckets.setdefault(math.floor(math.log2(dt) / width), []).append(dt)
                count += 1
        return count

    def factor(self, dt, end_time):
        """The factorization for a step of dt ending at end_time, and the step size it was built for."""
        held, proven = self.held, self.proven
        key = self.match(held, dt, end_time)
        if key is not None:
            held.move_to_end(key)
            proven[key] = True          # used again: no longer fresh
            return key, held[key]
        reused = self.contact or self.tolerance(dt, end_time) is None or self.match(self.built, dt, end_time) is not None
        if self.limits:
            while len(held) >= _FACTORIZATIONS:
                proven.pop(held.popitem(last=False)[0])
            if not reused:
                while sum(not value for value in proven.values()) >= _FRESH:
                    oldest = next(size for size in held if not proven[size])
                    del held[oldest], proven[oldest]
        held[dt] = None if self.build is None else self.build(dt)
        self.made += 1
        self.held_at_most = max(self.held_at_most, len(held))
        proven[dt] = reused
        self.built[dt] = None
        self.built.move_to_end(dt)
        while len(self.built) > _SEEN:
            self.built.popitem(last=False)
        return dt, held[dt]


def solve_transient_fields(mesh, *, thermal_conductivity, volumetric_heat_capacity, time,
                           initial_temperature, prescribed_temperature, heat_source_density,
                           inward_heat_flux, convection, thermal_contact_conductance=None, coupled_step=None,
                           radiation=None, tensors=False):
    """The integrated fields. ``tensors``: the caller takes a tensor thermal_conductivity (it is refused otherwise)."""
    if not tensors:
        refuse_tensor(thermal_conductivity, "thermal_conductivity", "this transient solve")
    for name, value in (("thermal_conductivity", thermal_conductivity),
                        ("volumetric_heat_capacity", volumetric_heat_capacity), ("time", time),
                        ("initial_temperature", initial_temperature),
                        ("prescribed_temperature", prescribed_temperature),
                        ("heat_source_density", heat_source_density),
                        ("inward_heat_flux", inward_heat_flux), ("convection", convection),
                        ("thermal_contact_conductance", thermal_contact_conductance)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh3D):
        raise TypeError("solve_transient_heat_3d takes a galerkin.Mesh3D")
    mesh.check()
    if not mesh.num_tets or np.unique(mesh.tets).size != mesh.num_nodes:
        raise ValueError("mesh must contain tetrahedra and every node must belong to a tetrahedron")
    volumes = mesh.volumes()
    if not np.all(np.isfinite(volumes) & (volumes > 0)):
        raise ValueError("mesh tetrahedra must have finite positive volumes")
    refuse_subnormal_volumes(volumes)

    times, steps = time_steps(time)
    initial = real_array(initial_temperature, "initial_temperature")
    if initial.shape != (mesh.num_nodes,):
        raise ValueError("initial_temperature must have shape (N,)")
    exterior = mesh.boundary_faces()
    prescribed = prescribed_nodes(mesh, exterior, {} if prescribed_temperature is None else prescribed_temperature)
    fixed = np.array(list(prescribed), dtype=int)
    if not np.array_equal(initial[fixed], list(prescribed.values())):
        raise ValueError("initial_temperature must match prescribed_temperature at fixed nodes")
    free = np.setdiff1d(np.arange(mesh.num_nodes), fixed)
    from ._conductivity_law import ConductivityLaw, has_model
    if has_model(thermal_conductivity):
        return _transient_model(mesh, thermal_conductivity, volumetric_heat_capacity, times, steps, initial, exterior,
                                prescribed, fixed, free, heat_source_density, inward_heat_flux, convection,
                                thermal_contact_conductance, coupled_step, ConductivityLaw, radiation)
    if radiation is not None:
        raise ValueError("radiation reaches solve_transient_fields only with a thermal conductivity model")
    k = conductivity_property(mesh, thermal_conductivity)
    capacity = region_property(mesh, volumetric_heat_capacity, "volumetric_heat_capacity", positive=True,
                               elements=True)

    samples = list(natural_faces(mesh, exterior, prescribed, inward_heat_flux, convection))
    contact = contact_faces(mesh, thermal_contact_conductance, samples)
    body = np.zeros(mesh.num_nodes, dtype=int)
    offsets = initial[:1]
    if contact is not None:
        # Each solid can start at a different temperature. Removing its own
        # constant keeps small heat rates across a weak interface resolvable.
        edges = mesh.tets[:, [[0, 1], [0, 2], [0, 3]]].reshape(-1, 2)
        graph = sp.csr_matrix((np.ones(len(edges), dtype=bool), edges.T), shape=(mesh.num_nodes,) * 2)
        _, body = sp.csgraph.connected_components(graph, directed=False)
        _, first = np.unique(body, return_index=True)
        offsets = initial[first]
    conduction = _assemble_stiffness_3d(mesh, k)
    refuse_nonconservative(conduction)
    shift = None
    solid = body
    # One reference stores a highly conductive region's temperature as a large increment, and K u
    # then cancels about eps |K| |u| per row in the reactions (4.9e-7 of the heat rate at a
    # conductivity ratio of 1e8, 3.1e-7 with a thermal contact). With several regions of equal
    # conductivity, each takes its first prescribed value (as the steady solve does); every other
    # region's reference follows its mean temperature from interval to interval (FollowingReferences),
    # since a region held by convection only, or by its neighbours, drifts away from any fixed one.
    # The terms between regions enter by cross_region_rates and convection_straddle. One region keeps
    # the solve of before. The regions lie inside one solid (the conductance has no term between
    # solids); the contact exchange follows absolute jumps and does not see the references, and the
    # contact heat balance stays per solid.
    pairs = mesh.tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2)
    split = conductivity_regions(mesh.num_nodes, mesh.tets, pairs, conductivity_level(k))
    refined = None if split[0] == 1 else regional_references(split, body, offsets, prescribed, samples)
    if refined is not None:
        body, offsets, own, _ = refined
    robin, outward, ambient = boundary_system(samples, body, offsets)
    if refined is not None:
        weight = np.asarray(abs(conduction).sum(axis=1)).ravel() + np.asarray(abs(robin).sum(axis=1)).ravel()
        shift = FollowingReferences(conduction, robin, samples, body, offsets, ~own, weight)
    stiffness = conduction + robin
    mass = _assemble_mass_3d(mesh, capacity)
    if not all(np.all(np.isfinite(a)) for a in (stiffness.data, mass.data, outward, ambient)):
        raise ValueError("assembled heat system exceeds floating-point range")
    if shift is not None:
        # With H T0 on triangles whose nodes have different references, which boundary_system's
        # one reference per triangle leaves out; outward-convective as the ambient term is.
        ambient = shift.ambient
    return _integrate(mesh, times, steps, initial, offsets[body], free, fixed, mass, stiffness,
                      robin, outward, ambient, 0.0 if heat_source_density is None else heat_source_density,
                      coupled_step, contact, solid, shift)


def _transient_model(mesh, conductivity, volumetric_heat_capacity, times, steps, initial, exterior, prescribed,
                     fixed, free, heat_source_density, inward_heat_flux, convection, thermal_contact_conductance,
                     coupled_step, law_class, radiation=None):
    """The transient solve with a ThermalConductivityModel (galerkin._transient_model3d), with surface
    radiation (constant emissivity and ambient) in the same Newton solve when given."""
    from ._transient_model3d import integrate_model, refuse_out_of_range
    if thermal_contact_conductance:
        raise ValueError("a thermal conductivity model is not supported with thermal contact")
    if coupled_step is not None:
        raise ValueError("a thermal conductivity model is not supported in the coupled transient Joule solve")
    law = law_class(mesh, conductivity, cells=mesh.tets)       # a live constant: TypeError
    refuse_out_of_range(law, np.asarray(mesh.tets), prescribed, initial)
    capacity = region_property(mesh, volumetric_heat_capacity, "volumetric_heat_capacity", positive=True,
                               elements=True)
    samples = list(natural_faces(mesh, exterior, prescribed, inward_heat_flux, convection))
    robin, outward, ambient = boundary_system(samples, np.zeros(mesh.num_nodes, dtype=int), initial[:1])
    mass = _assemble_mass_3d(mesh, capacity)
    if not all(np.all(np.isfinite(a)) for a in (robin.data, mass.data, outward, ambient)):
        raise ValueError("assembled heat system exceeds floating-point range")
    source = 0.0 if heat_source_density is None else heat_source_density
    static = None if callable(source) else source_load(mesh, source)

    def load_at(midpoint):
        return source_load(mesh, source(midpoint)) if callable(source) else static

    faces = None
    if radiation is not None:
        from ._radiation3d import surface_radiation_3d, timed_radiation
        if timed_radiation(radiation):
            raise ValueError("a thermal conductivity model takes a constant radiation ambient_temperature in "
                             "transient 3D heat; a callback(time) is not supported with it")
        faces = surface_radiation_3d(mesh, exterior, prescribed, radiation)
        if faces is not None and faces.active:
            if np.any(~(initial[faces.nodes] > 0)):
                raise ValueError("radiation needs absolute temperatures > 0 K on radiating nodes; initial_temperature "
                                 f"gives {float(np.min(initial[faces.nodes]))!r} K")
        else:
            faces = None
    fields = integrate_model(mesh, law, times, steps, initial, free, fixed, mass, robin, outward, ambient, load_at,
                             RATE_FIELDS, faces)
    if radiation is not None and faces is None:          # every emissivity 0: the solve without it, a zero rate
        fields["outward_radiative_heat_rate"] = np.zeros((len(steps), mesh.num_nodes))
        fields["outward_radiative_heat_rate"].setflags(write=False)
    return fields


def source_load(mesh, value):
    if callable(value):
        raise TypeError("heat_source_density(t) must return a scalar, region map or element array")
    refuse_text("heat_source_density", value)
    return _source_load_3d(mesh, element_source(mesh, value))


def free_residual_failed(residual, scale):
    """Whether an interval's free residual exceeds 1e-10 of its nodal scale.

    The scale has the floor of the smallest normal double, as the steady 3D and the electric
    solves have: in a long relaxation the flows decay into the subnormal range, where 1e-10
    of the scale falls below subnormal rounding. The threshold is then 1e-10 * tiny, about
    2.2e-318 W, and above the floor the test is unchanged. A residual below that threshold
    passes whatever the scale, by design: the floor is an absolute power. A nonfinite scale or
    residual fails.
    """
    if not np.isfinite(scale) or not np.all(np.isfinite(residual)):
        return True
    return bool(np.max(np.abs(residual), initial=0.) > 1e-10 * max(scale, np.finfo(float).tiny))


#: An interval system without contact is factored by nested dissection (``_elimination``) from this many couplings in a
#: section on.
DISSECTION_COUPLINGS = 21000


class RefinedSolve:
    """An LU solve followed by one refinement solve against the matrix itself.

    The interval system with thermal contact borders conductance rows (up to 1e8 W/K for a
    conductive solid) with jump rows of order one. Partial pivoting bounds the residual by the
    factors' magnitudes, which the small rows do not share: a conductive solid held by convection
    alone, started 40 K away, left 1e-8 of the jump scale on them and was refused by the jump
    compatibility or the heat balance check. One solve with the residual, in working precision,
    brings each row's residual to its own rounding. With ``conducted`` the residual is the
    product of ``matrix`` assembled without the conductance plus ``conducted(solution)``, the
    conductance rows in the regional form of FollowingReferences: a conductive solid's rows,
    summed with its capacity and contact terms into one matrix, would round about eps |K| |dT|
    again however often the solve is refined."""

    def __init__(self, lu, matrix, conducted=None):
        self.lu, self.matrix, self.conducted = lu, matrix, conducted

    def solve(self, rhs):
        solution = self.lu.solve(rhs)
        residual = rhs - self.matrix @ solution
        if self.conducted is not None:
            residual -= self.conducted(solution)
        return solution + self.lu.solve(residual)


def _integrate(mesh, times, steps, initial, reference, free, fixed, mass, stiffness,
               robin, outward, ambient, source, coupled_step, contact, body, shift=None):
    if contact is not None:
        contact = TransientContact(contact, mass, initial, free, fixed, np.max(steps))

    dissected = Elimination(mesh.nodes[free], DISSECTION_COUPLINGS)

    def step_factor(matrix):
        """The factor of the symmetric positive definite M / dt + K: by nested dissection on a large mesh, else with
        a symmetric ordering; no partial pivoting."""
        lu = dissected(splu, matrix)
        return splu(matrix) if lu is None else lu

    def build(dt):
        matrix = (mass_free / dt + stiffness_free).tocsc()
        weak = None
        if contact is not None:
            matrix, weak = contact.system(dt, matrix)
        if not np.all(np.isfinite(matrix.data)):
            raise ValueError("time interval produces a nonfinite heat matrix")
        try:
            lu = (_note(step_factor(matrix) if contact is None else splu(matrix, permc_spec=DEFAULT_ORDERING))
                  if matrix.shape[0] else None)
        except RuntimeError as exc:
            raise ValueError("singular transient heat system") from exc
        if contact is None or lu is None:
            return lu, weak
        if shift is None or not shift.movable.any():
            return RefinedSolve(lu, matrix), weak
        # The same interval system without the conductance, whose rows regional_rows adds.
        capacity, _ = contact.system(dt, (mass_free / dt).tocsc())
        return RefinedSolve(lu, capacity, regional_rows), weak

    def regional_rows(solution):
        """The conductance rows of the nodal unknowns in the regional form, padded for the contact ones."""
        increment = np.zeros(mesh.num_nodes)
        increment[free] = solution[:len(free)]
        rows = np.zeros(len(solution))
        rows[:len(free)] = shift.conducted(stiffness, increment)[free]
        return rows

    factor = StepFactorizations(times[0], contact is not None, build).factor

    mass_free, stiffness_free = mass[free][:, free], stiffness[free][:, free]
    absolute_mass, absolute_stiffness = abs(mass), abs(stiffness)
    dynamic = callable(source)
    load = None if dynamic or coupled_step is not None else source_load(mesh, source)
    temperature = np.empty((len(times), mesh.num_nodes))
    temperature[0] = initial
    stored = np.empty(len(times))
    stored[0] = (mass @ initial).sum()
    if not np.isfinite(stored[0]):
        raise ValueError("initial stored heat exceeds floating-point range")
    histories = {name: np.empty((len(steps), mesh.num_nodes)) for name in RATE_FIELDS}
    if contact is not None:
        histories["contact_heat_rate"] = np.empty((len(steps), mesh.num_nodes))
    shifted = initial - reference
    row_weight = np.asarray(absolute_stiffness.sum(axis=1)).ravel()
    stiffness_to_fixed = stiffness[free][:, fixed]

    def settle(i, dt, shifted, delta, load, residual, storage, ambient, next_jump, contact_rate):
        """The interval in total form when its increment form rounds above 1e-12 of its heat rates.

        The increment form computes K s0 and K delta, each rounding about eps |K| |.| per row, and
        their sum K s1 keeps that rounding: an interval that brings a stiff region far from its
        reference at the start (40 K from a cold start) close to it at the end left eps |K| |dT|
        in its balance (1.6e-7 of the throughput at a conductivity ratio of 1e8, 3.3e-7 with a
        thermal contact). When eps sum_i |K_i| (|s0_i| + |delta_i|) reaches 1e-12 of the interval's
        absolute heat rates and the end state rounds less, the end state x1 is refined once against
        the interval system (M/dt + K) x1 = f + M x0/dt (bordered by the contact rows, whose rate
        follows the increment as in TransientContact.advance), relative to the references of the
        end state (each region without a prescribed value at its weighted mean temperature,
        FollowingReferences.drift): that residual holds no K s0, and the rates follow from K x1.
        None keeps the increment form, bit for bit. A coupled step (Joule heating) keeps it too."""
        through = (np.abs(load).sum() + np.abs(outward).sum() + np.abs(storage).sum()
                   + np.abs(residual[fixed]).sum() + np.abs(robin @ (shifted + delta) - ambient).sum())
        if contact is not None:
            through += np.abs(contact_rate).sum()
        eps = np.finfo(float).eps
        bound = eps * float(row_weight @ (np.abs(shifted) + np.abs(delta)))
        if not bound >= 1e-12 * through:
            return None
        moved = None if shift is None else shift.drift(shifted + delta)
        drift = 0.0 if moved is None else moved[shift.labels]
        x0, x1 = shifted - drift, (shifted + delta) - drift
        if not eps * float(row_weight @ np.abs(x1)) < bound:
            return None
        if moved is not None:
            shift.move(moved)
        cross = 0.0 if shift is None else shift.cross
        source = load - outward + (ambient if shift is None else shift.ambient) - cross
        _, (lu, weak) = factor(float(dt), float(times[i + 1]))
        known = source[free] + (mass_free @ x0[free]) / dt - stiffness_to_fixed @ x0[fixed]
        bulk = known - (mass_free @ x1[free]) / dt - stiffness_free @ x1[free]
        if contact is None:
            x1[free] += lu.solve(bulk)
        else:
            # The bordered system: the contact's rows and its rate follow the increment as advance does.
            amplitudes = next_jump[1][~weak] / contact.compliance[~weak]          # next_jump: (direct, jump)
            _, next_jump, contact_rate = contact.finish(weak, (x1 - x0)[free], amplitudes, i)
            change, extra = contact.correction(lu, weak, bulk - contact_rate[free], (x1 - x0)[free], amplitudes)
            x1[free] += change
            _, next_jump, contact_rate = contact.finish(weak, (x1 - x0)[free], amplitudes + extra, i)
        delta = x1 - x0
        storage = (mass @ delta) / dt
        residual = storage + stiffness @ x1 - source
        scale = np.abs(source) + absolute_stiffness @ np.abs(x1) + absolute_mass @ np.abs(x0) / dt
        if contact is not None:
            residual += contact_rate
            scale += np.abs(contact_rate)
        return x1, delta, storage, residual, scale, next_jump, contact_rate

    for i, dt in enumerate(steps):
        midpoint = float(times[i] + dt / 2)
        if shift is not None:
            shifted = shift.follow(shifted)
            reference, ambient = shift.node, shift.ambient
        conducted = stiffness @ shifted
        if shift is not None:
            # The rows of K T0 that K (T - T0) leaves out, sum_j K_ij (T0_j - T0_i).
            conducted = conducted + shift.cross

        def solve_increment(load):
            rhs = load - outward + ambient - conducted
            if not np.all(np.isfinite(rhs)):
                raise ValueError(f"nonfinite heat load on interval {i}")
            delta = np.zeros(mesh.num_nodes)
            next_jump, contact_rate = None, None
            if contact is not None:
                _, (lu, weak) = factor(float(dt), float(times[i + 1]))
                delta[free], next_jump, contact_rate = contact.advance(lu, weak, rhs, i)
            elif free.size:
                key, (lu, _) = factor(float(dt), float(times[i + 1]))
                delta[free] = lu.solve(rhs[free])
                if shift is not None and shift.movable.any():
                    # One refinement solve with the residual of the regional form (FollowingReferences),
                    # against this interval's own matrix M/dt + K whatever factorization served it.
                    exact = (mass_free @ delta[free]) / dt + shift.conducted(stiffness, delta)[free]
                    delta[free] += lu.solve(rhs[free] - exact)
                elif key != float(dt):
                    # One refinement solve against this interval's own matrix M/dt + K.
                    exact = (mass_free @ delta[free]) / dt + stiffness_free @ delta[free]
                    delta[free] += lu.solve(rhs[free] - exact)
            return load, delta, rhs, next_jump, contact_rate

        if coupled_step is None:
            if dynamic:
                load = source_load(mesh, source(midpoint))
            step = solve_increment(load)
        else:
            def trial(density):
                trial_load = source_load(mesh, density)
                trial_step = solve_increment(trial_load)
                next_temperature = shifted + trial_step[1] + reference
                next_temperature[fixed] = initial[fixed]
                return next_temperature, trial_step

            step = coupled_step(i, midpoint, temperature[i], trial)
        load, delta, rhs, next_jump, contact_rate = step
        storage = (mass @ delta) / dt
        residual = storage + (stiffness @ delta if shift is None else shift.conducted(stiffness, delta)) - rhs
        if contact is not None:
            residual += contact_rate
        settled = None
        if coupled_step is None and free.size:
            settled = settle(i, dt, shifted, delta, load, residual, storage, ambient, next_jump, contact_rate)
        if settled is None:
            shifted += delta
            rhs_scale = np.abs(rhs)
        else:
            shifted, delta, storage, residual, rhs_scale, next_jump, contact_rate = settled
            if shift is not None:
                reference, ambient = shift.node, shift.ambient
        if contact is not None:
            contact.state = next_jump
            histories["contact_heat_rate"][i] = contact_rate
        temperature[i + 1] = shifted + reference
        temperature[i + 1, fixed] = initial[fixed]
        stored[i + 1] = stored[i] + dt * storage.sum()
        convective = robin @ shifted - ambient
        if not all(np.all(np.isfinite(a)) for a in (temperature[i + 1], stored[i + 1], residual, convective)):
            raise ValueError(f"nonfinite transient heat solution on interval {i}")
        nodal_scale = absolute_mass @ np.abs(delta) / dt + absolute_stiffness @ np.abs(delta) + rhs_scale
        if contact is not None:
            nodal_scale += np.abs(contact_rate)
        if shift is not None:
            nodal_scale += shift.scale
        if free_residual_failed(residual[free], np.max(nodal_scale)):
            raise ValueError(f"transient heat solve failed the free residual tolerance on interval {i}")
        reaction = np.zeros(mesh.num_nodes)
        reaction[fixed] = residual[fixed]
        if contact is not None:
            rates = (load, reaction, -outward, -convective, -contact_rate, -storage)
            imbalance = sum(np.bincount(body, weights=r) for r in rates)
            throughput = sum(np.bincount(body, weights=np.abs(r)) for r in rates)
            roundoff = 32 * np.finfo(float).eps * np.bincount(body, weights=nodal_scale
                                                              + absolute_stiffness @ np.abs(shifted))
            if (not np.all(np.isfinite(imbalance) & np.isfinite(throughput) & np.isfinite(roundoff))
                    or np.any(np.abs(imbalance) > 1e-10 * throughput + roundoff)):
                raise ValueError(f"thermal contact failed the heat balance on a connected solid on interval {i}")
        for name, values in zip(RATE_FIELDS, (load, outward, convective, reaction, storage, residual)):
            histories[name][i] = values
    # All arrays are owned by this solve, including the validated time array.
    for values in (times, temperature, stored, *histories.values()):
        values.setflags(write=False)
    return dict(time=times, temperature=temperature, stored_heat=stored, **histories)
