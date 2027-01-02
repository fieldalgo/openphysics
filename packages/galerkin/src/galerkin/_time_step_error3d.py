# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How far the time steps of average acceleration put a structural history off, from the modes that carry it.

The modes come from a few solves with the factor that the steps already used (Lanczos, each vector made orthogonal to all before). Every
mode is then followed twice over the same times: by the method, and exactly. The difference, put together again, is the error of the
displacements and of the support reactions against exact time integration on the same mesh. A load is taken as linear between the times."""
from dataclasses import dataclass

import numpy as np
from scipy import linalg

#: vectors to start with, to add at a time, and at most
FIRST, MORE, MOST = 16, 16, 192
#: the modes are enough when they give the solver's last state to within this, and when more of them change each estimate by less than a
#: quarter of its distance from its limit, within these bounds
CARRIED = 0.01
#: and its own reactions at the times it kept to within this share of the largest
REACTIONS_CARRIED = 0.02
SETTLED = 0.003, 0.01
#: parts that a step is cut in to find the largest reaction between the times
PARTS = 8
#: a deformation smaller than this share of the whole motion is rounding
ROUNDING = 1e-9
#: steps followed at a time
BLOCK = 1024
#: the errors that the advised step aims at: of the displacement and of the largest reaction
AIMS = 0.1, 0.05
#: parts that the present step is cut in, tried for the advice
TRIED = (2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64)
#: steps of the longest path tried for the advice, under a load that does not change and under one that varies, which is followed step by step
TRIED_STEPS = 200_000, 10_000
#: nodes at which shorter steps are tried
TRIED_NODES = 64


@dataclass(frozen=True)
class StepError:
    """``displacement``: the largest error at a node and a time over the largest displacement; ``largest``: the relative error of the largest
    displacement among the times; ``reaction``: the largest error of a support's largest reaction, over the largest of all supports, and
    ``support`` its boundary name, None when the modes do not give the solver's own reactions; ``advised``: what ``_advice`` gives for the two.
    ``vectors``: how many vectors it took."""
    displacement: float
    largest: float
    reaction: float | None
    support: str | None
    advised: tuple
    vectors: int


def _steps_of(omega, damping, h, parts):
    """The matrices of one step h of the method, and of h/parts exactly: (2, 2, m) on displacement and velocity, (2, 2, m) on the modal load at
    the start and at the end."""
    m, part = len(omega), h/parts
    small = np.zeros((m, 4, 4))
    small[:, 0, 1] = part
    small[:, 1, 0], small[:, 1, 1], small[:, 1, 2] = -omega**2*part, -damping*part, part
    small[:, 2, 3] = 1.
    x = linalg.expm(small)
    exact = np.moveaxis(x[:, :2, :2], 0, -1), np.moveaxis(np.stack([x[:, :2, 2] - x[:, :2, 3], x[:, :2, 3]], axis=2), 0, -1)
    size = 1 + h*damping/2 + (h*omega/2)**2
    of_q, of_v, of_p = -(h/2)*omega**2/size, 1/size, h/4/size                          # the velocity at mid-step
    method = (np.array([[1 + h*of_q, h*of_v], [2*of_q, 2*of_v - 1]]), np.array([[h*of_p, h*of_p], [2*of_p, 2*of_p]]))
    return method, exact


def _apply(matrix, x):
    """(n, 2, m) states after the (2, 2, m) ``matrix``."""
    return np.stack([matrix[0, 0]*x[:, 0] + matrix[0, 1]*x[:, 1], matrix[1, 0]*x[:, 0] + matrix[1, 1]*x[:, 1]], axis=1)


def _constant_path(matrix, on_load, load, start, count):
    """(count + 1, 2, m) states under a load that does not change: each pass doubles the steps known."""
    states = np.empty((count + 1,) + start.shape)
    states[0], known = start, 1
    power, gain = matrix, on_load.sum(axis=1)*load
    while known <= count:
        take = min(known, count + 1 - known)
        states[known:known + take] = _apply(power, states[:take]) + gain
        gain = _apply(power, gain[None])[0] + gain
        power = np.einsum("ijm,jkm->ikm", power, power)
        known += take
    return states


class _Modes:
    """The motion in the modes found: their shapes V and the modal data, for loads ``values`` (times, k) of the nodal shapes ``shapes`` (3N, k)."""

    def __init__(self, system, vectors, products, weights, shapes, values, u, v, mass):
        mass_weight, stiffness_weight = weights
        theta, y = linalg.eigh((products + products.T)/2)
        theta = np.clip(theta, 1e-8/mass_weight, 1/mass_weight)
        self.omega = np.sqrt((1/theta - mass_weight)/stiffness_weight)
        self.shape = vectors @ y
        self.start = np.array([self.shape.T @ (mass @ u), self.shape.T @ (mass @ v)])
        free = np.column_stack([system.coordinates.load(s[system.free]) for s in shapes.T]) if shapes.shape[1] else np.zeros((len(u), 0))
        self.push = self.shape.T @ free
        self.values = values                                                            # one row when the load does not change
        self.damping = system.alpha + system.beta*self.omega**2

    def load(self, first, last):
        return self.values[first:last + 1] @ self.push.T if len(self.values) > 1 else (self.values @ self.push.T)

    def follow(self, intervals, parts):
        """Yields (first step, method's states, exact states at the times and ``parts`` - 1 points between, load at those points)."""
        now, true = self.start, self.start
        steps = {}
        uniform = len(intervals) and np.ptp(intervals) <= 1e-9*intervals[0]
        for first in range(0, len(intervals), BLOCK):
            dt = intervals[first:first + BLOCK]
            load = self.load(first, first + len(dt))
            if uniform and len(load) == 1:
                if not steps:
                    steps[0] = _steps_of(self.omega, self.damping, float(intervals.mean()), parts)
                method, exact = steps[0]
                a = _constant_path(*method, load[0], now, len(dt))
                b = _constant_path(*exact, load[0], true, len(dt)*parts)
                fine = load
            else:
                if len(load) == 1:
                    load = np.repeat(load, len(dt) + 1, axis=0)
                at = np.arange(len(dt)*parts + 1)/parts
                low = np.minimum(at.astype(int), len(dt) - 1)
                fine = load[low] + (at - low)[:, None]*(load[low + 1] - load[low])
                a, b = np.empty((len(dt) + 1,) + now.shape), np.empty((len(at),) + now.shape)
                a[0], b[0] = now, true
                for n, h in enumerate(dt):
                    key = 0 if uniform else float(h)
                    if key not in steps:
                        if len(steps) > 64:
                            steps.clear()
                        steps[key] = _steps_of(self.omega, self.damping, float(intervals.mean() if uniform else h), parts)
                    (m, g), (em, eg) = steps[key]
                    a[n + 1] = (m*a[n]).sum(axis=1) + g[:, 0]*load[n] + g[:, 1]*load[n + 1]
                    for k in range(n*parts, (n + 1)*parts):
                        b[k + 1] = (em*b[k]).sum(axis=1) + eg[:, 0]*fine[k] + eg[:, 1]*fine[k + 1]
            yield first, a, b, fine
            now, true = a[-1], b[-1]


def _groups(system):
    """{boundary name: [(component, held numbers)]}: the supports whose reaction is added up, each component that a boundary holds at all its
    nodes; None has what is left."""
    held = np.zeros(3*system.mesh.num_nodes, dtype=bool)
    held[system.fixed] = True
    left = held.copy()
    found = {}
    for name, nodes in system.mesh.boundary.items():
        numbers = [(c, 3*np.asarray(nodes, dtype=np.int64) + c) for c in range(3)]
        parts = [(c, n) for c, n in numbers if len(n) and held[n].all()]
        if parts:
            found[name] = parts
            left[np.concatenate([n for _, n in parts])] = False
    if left.any():
        numbers = np.flatnonzero(left)
        found[None] = [(c, numbers[numbers % 3 == c]) for c in range(3) if np.any(numbers % 3 == c)]
    return found


class _Reactions:
    """Rows that give the summed reactions of every support from modal states."""

    def __init__(self, system, groups, shapes, values):
        self.names = list(groups)
        self.groups, self.system, self.values = groups, system, values
        self.pushed = np.array([[sum(shapes[n].sum(axis=0) for a, n in parts if a == c) + np.zeros(shapes.shape[1]) for c in range(3)]
                                for parts in groups.values()])                          # (supports, 3, k)

    def rows(self, matrix, vectors):
        on = matrix @ vectors
        return np.array([[sum(on[n].sum(axis=0) for a, n in parts if a == c) + np.zeros(vectors.shape[1]) for c in range(3)]
                         for parts in self.groups.values()])

    def prepare(self, modes):
        self.modes = modes
        self.k, self.m = self.rows(self.system.k, modes.shape), self.rows(self.system.m, modes.shape)

    def forces(self, states, load, first, parts):
        """(states, supports, 3)"""
        modes, system = self.modes, self.system
        q, v = states[:, 0], states[:, 1]
        a = load - modes.damping*v - modes.omega**2*q
        force = np.einsum("nm,gcm->ngc", q + system.beta*v, self.k) + np.einsum("nm,gcm->ngc", a + system.alpha*v, self.m)
        if len(self.values) == 1:
            return force - self.pushed @ self.values[0]
        else:
            at = first + np.arange(len(states))/parts
            low = np.minimum(at.astype(int), len(self.values) - 2)
            values = self.values[low] + (at - low)[:, None]*(self.values[low + 1] - self.values[low])
            return force - np.einsum("gck,nk->ngc", self.pushed, values)


def _reaction_error(modes, reactions, intervals, stored=None):
    """(largest error, its support) of the largest reactions, how far the modes are from the solver's own reactions ``stored`` (time indices,
    (times, supports, 3)), the modal error of the displacement, and the last state with the size of the motion."""
    got = true = None
    off = size = apart = 0.
    for first, a, b, fine in modes.follow(intervals, PARTS):
        difference = np.linalg.norm(a[:, 0] - b[::PARTS, 0], axis=1).max()
        off, size = max(off, float(difference)), max(size, float(np.linalg.norm(b[::PARTS, 0]*modes.flexible, axis=1).max()))
        if reactions is not None:
            coarse = fine if len(fine) == 1 else fine[::PARTS]
            forces = reactions.forces(a, coarse, first, 1)
            mine, exact = np.linalg.norm(forces, axis=2).max(axis=0), np.linalg.norm(reactions.forces(b, fine, first, PARTS), axis=2).max(axis=0)
            got, true = (mine, exact) if got is None else (np.maximum(got, mine), np.maximum(true, exact))
            if stored is not None:
                here = (stored[0] >= first) & (stored[0] < first + len(a))
                apart = max(apart, float(np.linalg.norm(forces[stored[0][here] - first] - stored[1][here], axis=2).max(initial=0.)))
    last, off = (a[-1], size), off/size if size else 0.
    if reactions is None or not true.max() > 0:
        return 0., None, 0., off, last
    error = np.abs(got - true)/true.max()
    worst = int(np.argmax(error))
    return float(error[worst]), reactions.names[worst], apart/float(true.max()), off, last


def _displacement_error(modes, system, intervals, nodes=None):
    """(error, error of the largest, the nodes with the largest errors) of the displacement without a body's rigid motion, at the times."""
    shape = np.zeros((system.mesh.num_nodes*3, len(modes.omega)))
    shape[system.free] = np.column_stack([system.coordinates.physical(x) for x in modes.shape.T])
    shape = shape.reshape(-1, 3, len(modes.omega))[slice(None) if nodes is None else nodes]
    shape = shape*modes.flexible
    worst = np.zeros(len(shape))
    largest = most = 0.
    flat = shape.reshape(-1, shape.shape[2])
    for _first, a, b, _fine in modes.follow(intervals, 1):
        for k in range(0, len(a), 128):
            x, y = a[k:k + 128, 0], b[k:k + 128, 0]
            true = np.linalg.norm((y @ flat.T).reshape(len(y), -1, 3), axis=2)
            off = np.linalg.norm(((x - y) @ flat.T).reshape(len(y), -1, 3), axis=2)
            mine = np.linalg.norm((x @ flat.T).reshape(len(y), -1, 3), axis=2)
            worst = np.maximum(worst, off.max(axis=0))
            largest, most = max(largest, float(true.max())), max(most, float(mine.max()))
    moved = max(float(np.abs(x[:, 0]).max()) for _f, x, _b, _l in modes.follow(intervals, 1))
    if not largest > ROUNDING*moved*np.abs(modes.shape).max():                           # a body that only moves as a whole
        return 0., 0., np.arange(0)
    return float(worst.max())/largest, abs(most/largest - 1), np.argsort(worst)[-TRIED_NODES:]


def _refined(intervals, values, parts):
    """The same path with every interval cut in ``parts``."""
    fine = np.repeat(intervals/parts, parts)
    if len(values) == 1:
        return fine, values
    at = np.arange(len(fine) + 1)/parts
    low = np.minimum(at.astype(int), len(intervals) - 1)
    return fine, values[low] + (at - low)[:, None]*(values[low + 1] - values[low])


def step_error(system, shapes, values, intervals, u, v, end, kept, limits):
    """The ``StepError`` of a finished path, or None when the modes found do not carry it.

    ``shapes`` (3N, k) and ``values`` (times or 1, k): the nodal loads; ``u``, ``v`` the start and ``end`` the solver's last (u, v), in the
    system's coordinates; ``kept`` its reactions, (time indices, (times, N, 3)); ``limits`` the errors above which a step is advised."""
    steps, counts = np.unique(np.round(np.log(intervals), 9), return_counts=True)
    usual = float(intervals[np.argmin(np.abs(np.log(intervals) - steps[np.argmax(counts)]))])
    solve, mass_weight, stiffness_weight, _ = system._step_factor(system.nominal or usual)
    mass = system.mf
    vectors, count = np.empty((MOST + MORE + shapes.shape[1] + 2, len(u))), 0
    products = np.zeros((len(vectors),)*2)                                              # V^T M S^-1 M V

    def take(x):
        nonlocal count
        size = np.sqrt(max(float(x @ (mass @ x)), 0.))
        if not size > 0:
            return
        x = x/size
        for _ in range(2):
            x = x - (vectors[:count] @ (mass @ x)) @ vectors[:count]
        left = np.sqrt(max(float(x @ (mass @ x)), 0.))
        if left > 1e-10:
            vectors[count] = x/left
            count += 1
    for s in shapes.T:
        take(solve(system.coordinates.load(s[system.free])))
    take(u)
    take(v)
    if not count:
        return None
    groups = _groups(system)
    reactions = _Reactions(system, groups, shapes, values) if groups else None
    stored = None if reactions is None else (np.asarray(kept[0]), np.array([[sum(r[n].sum() for a, n in parts if a == c) + 0. for c in range(3)]
                                             for r in kept[1].reshape(len(kept[0]), -1) for parts in groups.values()]).reshape(-1, len(groups), 3))
    before = None
    wanted, used = FIRST, 0
    solved = {}                                                                         # of vectors not yet used to find the next

    def image(k):
        """S^-1 M times vector k, whose products with the vectors after the next one are zero."""
        if k not in solved:
            solved[k] = solve(mass @ vectors[k])
        row = vectors[:count] @ (mass @ solved[k])
        products[k, :count] = products[:count, k] = row
    while True:
        while used < count < wanted:
            image(used)
            take(solved[used])
            image(used)
            del solved[used]
            used += 1
        for k in range(used, count):
            image(k)
        modes = _Modes(system, vectors[:count].T, products[:count, :count], (mass_weight, stiffness_weight), shapes, values, u, v, mass)
        modes.flexible = np.ones(len(modes.omega)) if system.coordinates.transform is None else (modes.omega*usual > 1e-5).astype(float)
        if reactions is not None:
            reactions.prepare(modes)
        reaction, support, apart, off, (last, size) = _reaction_error(modes, reactions, intervals, stored)
        missing = end[0] - modes.shape @ last[0]
        carried = float(np.sqrt(max(missing @ (mass @ missing), 0.))) <= CARRIED*max(size, 1e-300)
        now = np.array([off, reaction])
        full = used == count                                                            # there are no more
        known = apart <= REACTIONS_CARRIED
        if carried and (full or (known and before is not None and np.all(np.abs(now - before) <= np.clip(np.abs(now - limits)/4, *SETTLED)))):
            break
        if full or wanted >= MOST:
            if not carried:
                return None
            break
        before, wanted = now, wanted + MORE
    if not known:
        reaction = None
    displacement, largest, nodes = _displacement_error(modes, system, intervals)
    return StepError(displacement, largest, reaction, support, _advice(
        modes, reactions, system, intervals, values, nodes, [displacement > limits[0], reaction is not None and reaction > limits[1]]), count)


def _advice(modes, reactions, system, intervals, values, nodes, asked):
    """For the displacement and for the reactions: the part of the present step that meets their aim, twice in a row so that it is not by
    chance; 1 where not asked, None when no step tried does."""
    found, good = [None if a else 1. for a in asked], [None, None]
    for parts in TRIED:
        if None not in found or parts*len(intervals) > TRIED_STEPS[len(values) > 1]:
            break
        fine, loads = _refined(intervals, values, parts)
        modes.values = loads
        if reactions is not None:
            reactions.values = loads
        for k, error in enumerate((lambda: _displacement_error(modes, system, fine, nodes)[0], lambda: _reaction_error(modes, reactions, fine)[0])):
            if found[k] is None:
                met = error() <= AIMS[k]
                if met and good[k]:
                    found[k] = 1/good[k]
                good[k] = parts if met else None
    return tuple(found)
