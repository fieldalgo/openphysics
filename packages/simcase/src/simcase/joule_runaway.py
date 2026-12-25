# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-THERMAL-RUNAWAY`` of the steady Joule documents: an answer where the voltage or current has no steady state, or almost none.

Where the heat of the current grows with the temperature (a resistivity that falls under a voltage, or rises under a current),
the steady states end at some drive: beyond it the temperature runs away. Linear elements lose the rise between the nodes, so their
own end lies higher, and between the two a solve returns a steady state that the body does not have.

The temperature is solved again on the same mesh with an edge function on every edge (quadratic elements), from the state found.
There T = H(T, x), H one electric and one heat solve and x the logarithm of the drive. Newton's method finds T or shows that there is
none near; the largest eigenvalue of dH/dT tells a stable state (< 1) from one on the far side of the end; and the first two
derivatives T' and T'' along x give the distance to the end, x* - x = T'/(2 T''), for a branch that turns like a parabola."""
from __future__ import annotations

from collections.abc import Mapping

import numpy as np

from .diagnostics import SOLVE_FAILED, not_checked

CODE = "W-THERMAL-RUNAWAY"
#: Krylov vectors, their relative residual, Newton steps, halvings of one, and the change of T/its rise that ends them
VECTORS, RESIDUAL, NEWTON, HALVINGS, SETTLED = 40, 1e-4, 25, 7, 1e-6
#: the relative change of the conductivity over the temperature rise below which no end is near, and is not looked for
FEEDBACK = 0.5
#: temperatures further outside a conductivity's range than this share of the rise are no state of the document
OUTSIDE = 0.1
#: the quadratic elements are used where linear ones put the end nearer than this many times what an element can hide of the
#: temperature rise, plus this much
HIDDEN, SPARE = 3.0, 0.01
#: ... or where an element can hide more than this share of the rise
MOST_HIDDEN = 0.2
#: tetrahedra above which the quadratic elements take too much memory, and the linear ones alone are judged
LARGEST = 60_000
#: unknowns of a quadratic mesh of tetrahedra above which its systems are solved by iteration, the residual over the right-hand
#: side that ends it (for H, and for its derivatives, which RESIDUAL bounds anyway), and the steps after which the matrix is factored instead
SPLIT_FROM, SPLIT_RESIDUAL, SPLIT_ROUGH, SPLIT_STEPS = 10_000, 1e-9, 1e-6, 300
#: the distance to the end, in the logarithm of the drive, below which a stable answer is told
NEAR = 0.005


def rule(size):
    """(barycentric points (Q, size + 1), weights (Q,) that sum to 1): Gauss points of a triangle or tetrahedron, exact to degree 4."""
    from scipy.special import roots_jacobi
    ends = [((x + 1) / 2, w / np.sum(w)) for x, w in (roots_jacobi(3, k, 0) for k in range(size - 1, -1, -1))]
    points, weights = [], []
    for index in np.ndindex(*(3,) * size):
        left, weight, here = 1.0, 1.0, []
        for (x, w), i in zip(ends, index):
            here.append(left * x[i])
            left, weight = left * (1 - x[i]), weight * w[i]
        points.append([left, *here])
        weights.append(weight)
    return np.array(points), np.array(weights)


def basis(points, quadratic):
    """(values (Q, B), their derivatives (Q, B, C) by the barycentric coordinates): the linear functions, then 4 l_i l_j."""
    corners = points.shape[1]
    first, second = np.triu_indices(corners, 1)
    slopes = np.zeros((len(points), corners + len(first), corners))
    slopes[:, np.arange(corners), np.arange(corners)] = 1.0
    at = corners + np.arange(len(first))
    slopes[:, at, first], slopes[:, at, second] = 4 * points[:, second], 4 * points[:, first]
    values = np.hstack([points, 4 * points[:, first] * points[:, second]])
    return (values, slopes) if quadratic else (points, slopes[:, :corners])


def factored(matrix):
    from scipy.sparse.linalg import splu
    return splu(matrix.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})


class Split:
    """``solve`` of a matrix whose first ``nodes`` unknowns are at nodes and the rest on edges, by conjugate gradients: the nodes'
    part is factored, and the edges' diagonal stands for theirs. Where that does not converge the whole matrix is factored."""

    def __init__(self, matrix, nodes):
        self.matrix, self.nodes, self.whole = matrix, nodes, None
        self.coarse, self.fine = factored(matrix[:nodes][:, :nodes]), matrix.diagonal()[nodes:]

    def near(self, right):
        return np.concatenate([self.coarse.solve(right[: self.nodes]), right[self.nodes:] / self.fine])

    def solve(self, right, residual=SPLIT_RESIDUAL):
        if self.whole is None:
            size = float(np.linalg.norm(right))
            if not size > 0:
                return np.zeros_like(right)
            out, left = np.zeros_like(right), right / size
            way = ahead = self.near(left)
            slope = float(left @ ahead)
            for _step in range(SPLIT_STEPS):
                image = self.matrix @ way
                length = slope / float(way @ image)
                out, left = out + length * way, left - length * image
                if np.linalg.norm(left) <= residual:
                    return size * out
                ahead = self.near(left)
                slope, last = float(left @ ahead), slope
                way = ahead + slope / last * way
            self.whole = factored(self.matrix)
        return self.whole.solve(right)


def solved(factor, right, rough):
    return factor.solve(right, SPLIT_ROUGH) if rough and isinstance(factor, Split) else factor.solve(right)


class Problem:
    """The map H for the temperature and the potential, on the nodes alone or with an edge function on every edge.

    ``laws`` [(elements, evaluate)]; ``conductivity`` (E,) W/(m K); ``warm`` and ``live``: (mask of the fixed unknowns, their
    values), nodes and then edges; ``heat_faces`` [(faces, coefficient, ambient, flux)] and ``current_faces`` [(faces, density)],
    faces by their unknowns; ``start`` the state to begin from."""

    def __init__(self, nodes, cells, laws, conductivity, warm, live, heat_faces, current_faces, start):
        size = nodes.shape[1]
        self.laws, self.cells, self.count = laws, cells, len(start)
        points, self.weights = rule(size) if cells.shape[1] > size + 1 else (np.full((1, size + 1), 1 / (size + 1)), np.ones(1))
        quadratic = cells.shape[1] > size + 1
        self.values, self.slopes = basis(points, quadratic)
        corner = nodes[cells[:, : size + 1]]
        sides = corner[:, 1:] - corner[:, :1]
        self.volume = np.abs(np.linalg.det(sides)) / (6.0 if size == 3 else 2.0)
        inner = np.swapaxes(np.linalg.inv(sides), 1, 2)
        self.gradient = np.concatenate([-inner.sum(axis=1, keepdims=True), inner], axis=1)
        self.pairs = np.einsum("eid,ejd->eij", self.gradient, self.gradient)
        self.start = start
        heat = self.stiffness(np.repeat(conductivity[:, None], len(points), axis=1))
        load, self.current = np.zeros(self.count), np.zeros(self.count)
        face_points, face_weights = rule(size - 1)
        on_face = basis(face_points, quadratic)[0]
        mass, mean = np.einsum("q,qa,qb->ab", face_weights, on_face, on_face), face_weights @ on_face
        for faces, coefficient, ambient, flux in heat_faces:
            area = self.area(nodes, faces)
            heat = heat + self.assembled(coefficient * area[:, None, None] * mass, faces)
            np.add.at(load, faces, (coefficient * ambient + flux) * area[:, None] * mean)
        for faces, density in current_faces:
            np.add.at(self.current, faces, density * self.area(nodes, faces)[:, None] * mean)
        self.fixed_potential = np.where(live[0], live[1], 0.0)
        self.loose, self.free = np.flatnonzero(~live[0]), np.flatnonzero(~warm[0])
        self.base = np.where(warm[0], warm[1], 0.0)
        self.split = size == 3 and quadratic and len(self.free) > SPLIT_FROM
        self.nodes = len(nodes)
        self.heat = self.solver(heat, self.free)
        self.base[self.free] = self.heat.solve((load - heat @ self.base)[self.free])               # without any current

    def solver(self, matrix, unknown):
        matrix, nodes = matrix[unknown][:, unknown], int(np.count_nonzero(unknown < self.nodes))
        return Split(matrix, nodes) if self.split and nodes else factored(matrix)

    @staticmethod
    def area(nodes, faces):
        x = nodes[faces[:, : nodes.shape[1]]]
        if nodes.shape[1] == 2:
            return np.linalg.norm(x[:, 1] - x[:, 0], axis=1)
        return 0.5 * np.linalg.norm(np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), axis=1)

    def assembled(self, local, rows):
        from scipy.sparse import coo_matrix
        width = rows.shape[1]
        return coo_matrix((local.ravel(), (np.repeat(rows, width, axis=1).ravel(), np.tile(rows, (1, width)).ravel())),
                          shape=(self.count, self.count)).tocsr()

    def stiffness(self, coefficient):
        """The matrix of ``coefficient`` (E, Q) grad . grad."""
        b, c = self.slopes.shape[1:]
        products = np.einsum("q,qbi,qdj->qbdij", self.weights, self.slopes, self.slopes).reshape(len(self.weights), -1)
        out = np.empty((len(self.cells), b, b))
        for at in range(0, len(self.cells), 2000):
            part = slice(at, at + 2000)
            out[part] = np.einsum("ebdij,eij->ebd", (coefficient[part] @ products).reshape(-1, b, b, c, c),
                                  self.pairs[part] * self.volume[part, None, None])
        return self.assembled(out, self.cells)

    def field(self, potential):
        """(E, Q, d) the gradient at the points."""
        q, b, c = self.slopes.shape
        return (potential[self.cells] @ self.slopes.transpose(1, 0, 2).reshape(b, q * c)).reshape(-1, q, c) @ self.gradient

    def at_points(self, state):
        return state[self.cells] @ self.values.T

    def gathered(self, local):
        return np.bincount(self.cells.ravel(), local.ravel(), self.count)

    def sigma(self, temperature):
        out = np.empty(temperature.shape)
        for here, law in self.laws:
            out[here] = np.asarray(law(temperature[here].ravel()), dtype=float).reshape(out[here].shape)
        if not np.all(np.isfinite(out)) or not np.all(out > 0):
            raise ValueError("the conductivity has no positive value there")
        return out

    def passed(self, state):
        """The range (K, K) of a conductivity that ``state`` is outside, or None."""
        there = self.at_points(state)
        for here, law in self.laws:
            low, high = getattr(law, "range", (-np.inf, np.inf))
            if there[here].min() < low or there[here].max() > high:
                return low, high
        return None

    def warmed(self, power, rough=False):
        """The change of the state that ``power`` (E, Q) W/m^3 makes."""
        out = np.zeros(self.count)
        out[self.free] = solved(self.heat, self.gathered((power * self.volume[:, None] * self.weights) @ self.values)[self.free], rough)
        return out

    def at(self, state):
        """Evaluate H at ``state`` and keep what its derivatives need."""
        there = self.at_points(state)
        sigma = self.sigma(there)
        whole = self.stiffness(sigma)
        potential, factor = self.fixed_potential.copy(), None
        if len(self.loose):
            factor = self.solver(whole, self.loose)
            potential[self.loose] = factor.solve((self.current - whole @ self.fixed_potential)[self.loose])
        step = 1e-4 * np.maximum(1.0, np.abs(there))
        above, below = self.sigma(there + step), self.sigma(there - step)
        field = self.field(potential)
        self.now = dict(sigma=sigma, slope=(above - below) / (2 * step), bend=(above - 2 * sigma + below) / step ** 2,
                        factor=factor, field=field, power=sigma * np.sum(field ** 2, axis=2))
        return self.base + self.warmed(self.now["power"])

    def moved(self, sigma, field):
        """The potential's answer to the changes ``sigma`` (E, Q) where its gradient is ``field``, terminals held."""
        out = np.zeros(self.count)
        if self.now["factor"] is not None:
            q, b, c = self.slopes.shape
            flow = (field * (sigma * self.volume[:, None] * self.weights)[..., None]) @ self.gradient.transpose(0, 2, 1)
            load = self.gathered(flow.reshape(-1, q * c) @ self.slopes.transpose(0, 2, 1).reshape(q * c, b))
            out[self.loose] = -solved(self.now["factor"], load[self.loose], True)
        return out

    def first_order(self, change):
        """(dsigma, the gradient of dV, dq) of a change of the state."""
        now = self.now
        sigma = now["slope"] * self.at_points(change)
        field = self.field(self.moved(sigma, now["field"]))
        return sigma, field, sigma * np.sum(now["field"] ** 2, axis=2) + 2 * now["sigma"] * np.sum(now["field"] * field, axis=2)

    def derivative(self, change):
        return self.warmed(self.first_order(change)[2], rough=True)

    def second_order(self, change):
        """d2/de2 of H(T + e change, x + e)."""
        now, e0 = self.now, self.now["field"]
        one, e1, power = self.first_order(change)
        two = 0.5 * now["bend"] * self.at_points(change) ** 2
        e2 = self.field(self.moved(one, e1) + self.moved(two, e0))
        second = (two * np.sum(e0 ** 2, axis=2) + 2 * one * np.sum(e0 * e1, axis=2)
                  + now["sigma"] * (np.sum(e1 ** 2, axis=2) + 2 * np.sum(e0 * e2, axis=2)))
        return self.warmed(2 * (second + 2 * power + 2 * now["power"]))

    def solve(self, right):
        """(y, largest real part of an eigenvalue of dH/dT) with y - dH/dT y = ``right``, by GMRES."""
        size = float(np.linalg.norm(right))
        if not size > 0:
            return np.zeros_like(right), 0.0
        basis, h = [right / size], np.zeros((VECTORS + 1, VECTORS))
        for j in range(VECTORS):
            image = self.derivative(basis[j])
            for _ in range(2):
                for i, vector in enumerate(basis):
                    part = float(vector @ image)
                    h[i, j] += part
                    image = image - part * vector
            h[j + 1, j] = np.linalg.norm(image)
            block = np.eye(j + 2, j + 1) - h[: j + 2, : j + 1]
            target = np.zeros(j + 2)
            target[0] = size
            weights = np.linalg.lstsq(block, target, rcond=None)[0]
            if np.linalg.norm(block @ weights - target) <= RESIDUAL * size or not h[j + 1, j] > 1e-13:
                break
            basis.append(image / h[j + 1, j])
        used = len(weights)
        return sum(w * v for w, v in zip(weights, basis)), float(np.max(np.linalg.eigvals(h[:used, :used]).real))


def distance(problem):
    """``(verdict, x* - x, eigenvalue, state)``: "gone" where Newton finds no state near the start, "outside" where it left the
    range of a conductivity at stable states (the range (K, K) for x* - x), "far side" where the state is unstable, else "stable" with
    the distance to the end of the steady states (inf where the branch does not turn)."""
    state = problem.start
    try:
        defect = problem.at(state) - state
    except ValueError:
        return "gone", 0.0, np.nan, state
    rise = max(float(np.ptp(state + defect)), 1e-300)
    for _step in range(NEWTON):
        if np.max(np.abs(defect)) <= SETTLED * rise:
            break
        step, _top = problem.solve(defect)
        size = np.linalg.norm(defect)
        for halving in range(HALVINGS):
            trial = state + step * 0.5 ** halving
            try:
                found = problem.at(trial) - trial
            except ValueError:
                continue
            if np.linalg.norm(found) < (1 - 0.1 * 0.5 ** halving) * size:
                state, defect = trial, found
                break
        else:
            break
    if np.max(np.abs(defect)) > SETTLED * rise:
        beyond = problem.passed(state)
        if beyond is not None and problem.solve(problem.at(state) - state)[1] < 1:                 # stable as far as it went
            return "outside", beyond, np.nan, state
        return "gone", 0.0, np.nan, state
    slope, top = problem.solve(problem.warmed(2 * problem.now["power"]))
    if top >= 1:
        return "far side", 0.0, top, state
    turn, more = problem.solve(problem.second_order(slope))
    at = int(np.argmax(np.abs(slope)))
    left = slope[at] / (2 * turn[at]) if slope[at] * turn[at] > 0 else np.inf
    return "stable", float(left), max(top, more), state


def problem_of(mesh, laws, temperature, thermal_conductivity, prescribed_temperature, convection, heat_flux, terminals, current,
               quadratic=True):
    """The ``Problem`` of a solve. ``laws`` as it takes them; ``prescribed_temperature`` [(faces, K)], ``terminals`` [(faces, V)];
    ``convection`` {tag: (coefficient, ambient)}, ``heat_flux`` {tag: W/m^2 in}, ``current`` {tag: A/m^2 in}."""
    from .edge_curvature import on_faces
    from .source_resolution import _by_element
    nodes = np.asarray(mesh.nodes, dtype=float)
    size = nodes.shape[1]
    cells = np.asarray(mesh.tets if size == 3 else mesh.triangles, dtype=int)
    n = len(nodes)
    first, second = np.triu_indices(size + 1, 1)

    def key(a, b):
        return np.minimum(a, b) * n + np.maximum(a, b)
    found, place = np.unique(key(cells[:, first], cells[:, second]), return_inverse=True) if quadratic else (np.zeros(0, dtype=int), None)
    ends = np.column_stack([found // n, found % n])

    def held(given):
        mask, value = np.zeros(n + len(found), dtype=bool), np.zeros(n + len(found))
        for some, amount in given:
            here = np.zeros(n, dtype=bool)
            here[np.asarray(some, dtype=int)] = True
            mask[:n] |= here
            mask[n:] |= on_faces(ends, some, size, n)
            value[:n][here] = amount
        return mask, value

    def faces(tag):
        corner = np.asarray((mesh.tagged_faces if size == 3 else mesh.boundary_edges)[tag], dtype=int).reshape(-1, size)
        if not quadratic:
            return corner
        a, b = np.triu_indices(size, 1)
        return np.hstack([corner, n + np.searchsorted(found, key(corner[:, a], corner[:, b]))])
    around = [(faces(tag), float(h), float(ambient), 0.0) for tag, (h, ambient) in convection.items()]
    around += [(faces(tag), 0.0, 0.0, float(q)) for tag, q in heat_flux.items()]
    conductivity = np.array(_by_element(thermal_conductivity, mesh, len(cells), None), dtype=float)
    return Problem(nodes, np.hstack([cells, n + place.reshape(len(cells), -1)]) if quadratic else cells, laws, conductivity, held(prescribed_temperature),
                     held(terminals), around, [(faces(tag), float(j)) for tag, j in current.items()],
                     np.concatenate([np.asarray(temperature, dtype=float), np.zeros(len(found))]))


def _groups(mesh, conductivity, rise):
    """``Problem``'s laws of a conductivity table {region: number or ConductivityModel}, or of one."""
    def law(value):
        if not hasattr(value, "evaluate"):
            return lambda t: np.full(np.shape(t), float(value))
        low, high = value.temperature_range

        def evaluate(t):
            if np.min(t) < low - OUTSIDE * rise or np.max(t) > high + OUTSIDE * rise:
                raise ValueError("a temperature outside the conductivity's range")
            return value.evaluate(t)
        evaluate.range = (float(low), float(high))
        return evaluate
    if not isinstance(conductivity, Mapping):
        return [(slice(None), law(conductivity))]
    regions = np.asarray(mesh.regions, dtype=int)
    return [(here, law(conductivity[name])) for i, name in enumerate(mesh.region_names)
            if name in conductivity and (here := np.flatnonzero(regions == i)).size]


def may_run_away(mesh, conductivity, temperature, lowest, highest, driven):
    """Whether the conductivity changes enough over the temperature rise for the steady states to end near: ``lowest`` the lowest
    given temperature, ``highest`` what an element may hide, ``driven`` whether a current is given. One material whose conductivity falls stays steady under a voltage."""
    laws = conductivity if isinstance(conductivity, Mapping) else {None: conductivity}
    cells = np.asarray(mesh.tets if np.asarray(mesh.nodes).shape[1] == 3 else mesh.triangles, dtype=int)
    rise, most, rising = highest - lowest, 0.0, False
    for name, law in laws.items():
        if not hasattr(law, "evaluate"):
            continue
        some = np.unique(cells if name is None else cells[np.asarray(mesh.regions, dtype=int) == list(mesh.region_names).index(name)])
        if not some.size:
            continue
        low, high = law.temperature_range
        t = np.linspace(max(low, float(np.min(temperature[some]))), min(high, highest), 9)
        step = np.minimum(1e-3 * np.maximum(1.0, t), 0.25 * (high - low))
        above, below = np.minimum(t + step, high), np.maximum(t - step, low)
        slope = (np.log(law.evaluate(above)) - np.log(law.evaluate(below))) / (above - below)
        most, rising = max(most, float(np.max(np.abs(slope)))), rising or bool(np.max(slope) > 0)
    return (rising or driven or len(laws) > 1) and most * rise > FEEDBACK


def check(mesh, arguments, temperature, power, conductivity, warm, live, current):
    """None where no end of the steady states is near, or could not be looked for; else the answer of ``distance``."""
    ambients = [float(ambient) for h, ambient in (arguments.get("convection") or {}).values() if h]
    lowest = min([float(value) for _faces, value in warm] + ambients, default=0.0)
    highest = float(np.max(temperature)) + hidden_rise(mesh, arguments["thermal_conductivity"], power)
    if not may_run_away(mesh, conductivity, temperature, lowest, highest, any(current.values())):
        return None
    rise = highest - lowest

    def problem(quadratic):
        return problem_of(mesh, _groups(mesh, conductivity, rise), temperature, arguments["thermal_conductivity"], warm,
                          arguments.get("convection") or {}, arguments.get("inward_heat_flux") or {}, live, current, quadratic)
    hidden = (highest - float(np.max(temperature))) / rise
    verdict, left, *_rest = distance(problem(False))
    if verdict == "stable" and hidden < MOST_HIDDEN and left > HIDDEN * hidden + SPARE:
        return None
    if np.asarray(mesh.nodes).shape[1] == 3 and len(mesh.tets) > LARGEST:
        return ("unsure" if verdict == "stable" else verdict), left, *_rest
    return distance(problem(True))


def hidden_rise(mesh, conductivity, power):
    """K, the most that ``power`` (E,) W/m^3 can raise the middle of an element above its nodes: q l^2/(8 k), l its longest edge."""
    from .source_resolution import _by_element
    x = np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.tets if np.asarray(mesh.nodes).shape[1] == 3 else mesh.triangles, dtype=int)]
    longest = np.max([np.sum((x[:, i] - x[:, j]) ** 2, axis=1) for i in range(x.shape[1]) for j in range(i)], axis=0)
    return float(np.max(np.asarray(power, dtype=float) * longest / (8.0 * _by_element(conductivity, mesh, len(x), None))))


def named(mesh, table):
    """[(edges, value)] of a 2D document's table of boundary names."""
    from .edge_curvature import sides
    return [(sides(mesh, tag), float(value)) for tag, value in (table or {}).items()]


def flag(doc, mesh, arguments, temperature, power, conductivity, warm, live, current=None):
    """Add the warning to ``doc`` for a Joule solve: ``mesh`` with the tags of its heat, the galerkin ``arguments`` of the heat, the
    nodal ``temperature`` (N,), the Joule ``power`` (E,) W/m^3, the electrical ``conductivity``, the given temperatures ``warm`` and potentials ``live`` [(faces, value)]
    and the inward ``current`` densities {tag: A/m^2}."""
    temperature = np.asarray(temperature, dtype=float)
    try:
        found = check(mesh, arguments, temperature, power, conductivity, warm, live, current or {})
    except SOLVE_FAILED as exc:
        not_checked(doc, f"physics.{next(iter(doc.si['physics']))}", "whether this steady state exists on a finer mesh", exc)
        return
    if found is None:
        return
    verdict, left, _top, state = found
    if verdict == "stable" and left > NEAR:
        return
    from physmat.units import Diagnostic

    from .diagnostics import report_late
    name = next(iter(doc.si["physics"]))
    drive = "current" if current and any(current.values()) else "voltage"
    highest = float(temperature.max())
    if verdict == "outside":
        text = (f"this {drive} may have no steady state: with quadratic elements on the same mesh the temperature leaves the range of the "
                f"electrical conductivity, {left[0]:.5g} to {left[1]:.5g} K, on the way from this answer ({highest:.5g} K at most), so it "
                "was not found whether they have one. Linear elements lose part of the temperature rise between their nodes. Use smaller "
                "elements, or a conductivity that holds in a wider range")
    elif verdict == "unsure":
        end = f"end {100 * left:.2g} % above this {drive}" if np.isfinite(left) else f"have no end in sight above this {drive}"
        text = (f"on this mesh the steady states {end}, but its elements are too coarse to tell whether they really reach this far, and it "
                "is too large to be checked with quadratic elements: beyond an end the heat of the current outgrows the cooling and the "
                "temperature runs away. Use smaller elements, and compare the highest temperature")
    elif verdict == "stable":
        text = (f"the steady states end about {100 * left:.2g} % above this {drive}: beyond it the heat of the current outgrows the "
                f"cooling and the temperature runs away. Small changes of the {drive}, the materials or the mesh change this answer much "
                f"(the highest temperature is {highest:.5g} K here and {float(state[: len(temperature)].max()):.5g} K with quadratic elements)")
    else:
        text = (f"this {drive} probably has no steady state: the heat of the current outgrows the cooling and the temperature runs away. The "
                f"solve found one ({highest:.5g} K at most) only because linear elements lose part of the temperature rise between "
                "their nodes, or because the iteration stopped early; with quadratic elements on the same mesh there is "
                f"none near it. Lower the {drive} or cool the body better; a finer mesh shows where the steady states end")
    report_late(doc, Diagnostic(CODE, f"physics.{name}." + ("inward_current_density" if drive == "current" else
                                                           "prescribed_electric_potential"), text))
