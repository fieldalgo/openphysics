# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""What the mesh leaves in the currents, charges, losses and admittances of an electroquasistatics result, estimated.

Each of them is a functional of the potential, so its error is a product of two errors in the form of the operator itself:
``Q - Q_h = int w grad e . grad e_d``, with e the error of the solution and e_d that of a second one: a conductor alone at
1 V for its current, or a solution loaded by the derivative of the loss. The loss is quadratic and adds ``int w_l |grad e|^2 / 2``.
Both errors are taken as the nodal average of the field, region by region, less the field of the element. The second
solutions share one factor. It is an indicator, not a bound: docs/packages/simcase/em_electroquasistatic2d.md has what it
was judged on.
"""

from __future__ import annotations

import numpy as np

#: a charge, a current, a region's loss or a matrix entry below this part of the largest is not judged
SMALL = 0.005
#: a metal's coefficient is taken at most this many times the smallest one, or rounding would set a floating body's potential
CONTRAST = 1e11
#: a voltage across the model below this part of the largest potential is rounding
ROUNDING = 1e-12


class _Estimate:
    """The mesh's part: gradients, region-wise smoothing and the product of two smoothed differences."""

    def __init__(self, result):
        self.x, self.cells, self.measure = result.node_coordinates, result.cells, result._measure()
        self.regions, self.names = np.asarray(result.mesh.regions), list(result.mesh.region_names)
        corners = self.cells.shape[1]
        p = np.concatenate([np.ones((len(self.cells), corners, 1)), self.x[self.cells]], axis=2)
        self.gradient = np.linalg.inv(p)[:, 1:, :].transpose(0, 2, 1)
        self.conductors = {n: np.asarray(ids) for n, (ids, _v) in result.solver_arguments["conductors"].items()}
        held = np.unique(np.concatenate(list(self.conductors.values())))
        self.free = np.setdiff1d(np.arange(len(self.x)), held)

    def table(self, values) -> np.ndarray:
        """(M,) the elements' values of ``{region: value}``."""
        return np.array([values[n] for n in self.names])[self.regions]

    def field(self, potential):
        return -np.einsum("mad,ma->md", self.gradient, potential[self.cells])

    def off(self, field):
        """(M, corners, axes) the nodal average of ``field`` in each region less ``field``."""
        return self.less(self.averages(field), field)

    def averages(self, field):
        """[(N, axes) the nodal average of ``field`` in a region, 0 away from it] of every region."""
        out = []
        for i in range(len(self.names)):
            mine = self.regions == i
            t, w = self.cells[mine], self.measure[mine]
            total, share = np.zeros((len(self.x), field.shape[1]), dtype=field.dtype), np.zeros(len(self.x))
            np.add.at(total, t, (field[mine] * w[:, None])[:, None, :])
            np.add.at(share, t, w[:, None])
            out.append(np.divide(total, share[:, None], out=np.zeros_like(total), where=share[:, None] > 0))
        return out

    def less(self, averages, field):
        """(M, corners, axes) the ``averages`` less ``field``."""
        out = np.empty((*self.cells.shape, field.shape[1]), dtype=field.dtype)
        for i, average in enumerate(averages):
            mine = self.regions == i
            out[mine] = average[self.cells[mine]] - field[mine][:, None, :]
        return out

    def product(self, one, other, weight):
        """(R,) the integral of ``weight one . other`` over each region, both linear in each element, without a conjugation."""
        corners = self.cells.shape[1]
        each = np.einsum("mad,mad->m", one, other) + np.einsum("md,md->m", one.sum(axis=1), other.sum(axis=1))
        out = np.zeros(len(self.names), dtype=np.result_type(each, weight))
        np.add.at(out, self.regions, each * self.measure * weight)
        return out / (corners * (corners + 1))

    def system(self, weight):
        """``(K, solve)`` of the operator with the coefficient ``weight`` per element; ``solve`` holds the conductors at 0 V."""
        import scipy.sparse as sp
        from scipy.sparse.csgraph import connected_components
        from scipy.sparse.linalg import splu
        n, corners = len(self.x), self.cells.shape[1]
        rows, columns = np.repeat(self.cells, corners, axis=1).ravel(), np.tile(self.cells, corners).ravel()
        local = np.einsum("mad,mbd->mab", self.gradient, self.gradient) * self.measure[:, None, None]
        k = sp.csc_matrix(((local * weight[:, None, None]).ravel(), (rows, columns)), (n, n))
        # a part of the model that touches no conductor floats: one of its nodes is held too
        parts, label = connected_components(k, directed=False)
        loose = np.setdiff1d(np.arange(parts), label[np.concatenate(list(self.conductors.values()))])
        free = np.setdiff1d(self.free, [np.flatnonzero(label == part)[0] for part in loose])
        factor = splu(k[free][:, free], permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True}) \
            if len(free) else None

        def solve(load):
            out = np.zeros(n, dtype=k.dtype)
            if factor is not None:
                out[free] = factor.solve(load[free].astype(k.dtype))
            return out
        return k, solve


def _judged(e, potentials, weight, loss, pairs=()):
    """``([{conductor: (current, its error)}], [{region or None: (loss, its error)}], {pair: (entry, its error)})`` of each of
    ``potentials`` under one coefficient, an error as what each region adds to it; ``loss`` is the loss's own, or None."""
    size = np.abs(weight)
    weight = weight * np.minimum(1.0, CONTRAST * size.min() / size)
    k, solve = e.system(weight)
    alone, smooth = {}, {}
    for name, ids in e.conductors.items():
        v = np.zeros(len(e.x), dtype=k.dtype)
        v[ids] = 1.0
        v = v + solve(-(k @ v))
        alone[name], smooth[name] = v, e.off(e.field(v))
    currents, losses = [], []
    for potential in potentials:
        field = e.field(potential)
        off = e.off(field)
        flux = k @ potential
        currents.append({n: (flux @ v, e.product(off, smooth[n], weight)) for n, v in alone.items()})
        found = {}
        for i, name in ([] if loss is None else [(None, None), *enumerate(e.names)]):
            mine = loss if i is None else np.where(e.regions == i, loss, 0.0)
            value = float((mine * e.measure) @ np.sum(np.abs(field) ** 2, axis=1)) / 2
            # the field that makes the loss: in a floating metal it is rounding
            drop = np.sqrt(2.0 * value / (mine @ e.measure)) * np.ptp(e.x, axis=0).max() if value > 0 else 0.0
            if not (value > SMALL * found.get(None, (0.0,))[0] and drop > ROUNDING * np.abs(potential).max()):
                continue
            error = (e.product(off.real, off.real, mine) + e.product(off.imag, off.imag, mine)) / 2
            # |E|^2 is that of the real part and that of the imaginary part: one second solution for each
            for part, of in ((field.real, np.real), (field.imag, np.imag)):
                if np.any(part):
                    load = np.zeros(len(e.x))
                    np.add.at(load, e.cells, -np.einsum("mad,md->ma", e.gradient, part) * (mine * e.measure)[:, None])
                    error += of(e.product(off, e.off(e.field(solve(load))), weight))
            found[name] = (value, np.real(error))
        losses.append(found)
    entries = {(a, b): (alone[a] @ (k @ alone[b]), e.product(smooth[a], smooth[b], weight)) for a, b in pairs}
    return currents, losses, entries, max(abs(v @ (k @ v)) for v in alone.values())


def _size(error) -> float:
    """The size of an error that the regions add up to."""
    return float(abs(error.sum()))


def _worst(found, kind, parts, where, names):
    for part, name, error in parts:
        if part > found.get(kind, (0.0, ""))[0]:
            share = np.abs(error) / np.abs(error).sum()
            found[kind] = (float(part), name + where, names[int(share.argmax())], float(share.max()))


def _currents(row, scale):
    """[(relative error, conductor, error)] of the currents that are not small, nor rounding against ``scale``."""
    top = max(abs(value) for value, _error in row.values())
    return [(_size(error) / abs(value), n, error) for n, (value, error) in row.items() if abs(value) > max(SMALL * top, 1e-9 * scale)]


def _region(name):
    return "the loss" if name is None else f"the loss in region {name!r}"


def harmonic_mesh_errors(result) -> dict:
    """``{"current" | "loss" | "admittance": (the largest estimated relative error, what it is of, the region that adds most to it,
    that region's share)}``, at the lowest, the middle and the highest frequency."""
    from scipy.constants import epsilon_0
    e, found, a = _Estimate(result), {}, result.solver_arguments
    sigma, eps = e.table(a["electrical_conductivity"]), epsilon_0 * e.table(a["relative_permittivity"])
    order = np.argsort(result.frequency)
    volts = max(abs(v) for v in result.voltages.values())
    names = result.matrix_conductors
    for i in sorted({int(order[0]), int(order[len(order) // 2]), int(order[-1])}):
        f = float(result.frequency[i])
        weight, where = sigma - 2j * np.pi * f * eps, f" at {f:.6g} Hz"
        (row,), (loss,), entries, scale = _judged(e, [np.asarray(result.electric_potential[i])], weight, weight.real,
                                                  [(p, q) for j, p in enumerate(names) for q in names[j:]])
        _worst(found, "current", [(part, f"the current of {n!r}", error) for part, n, error in _currents(row, scale * volts)], where, e.names)
        _worst(found, "loss", [(_size(error) / value, _region(n), error) for n, (value, error) in loss.items()], where, e.names)
        _worst(found, "admittance", [
            (_size(error) / abs(value), f"the admittance matrix's entry {p!r}, {q!r}", error) for (p, q), (value, error) in entries.items()
            if abs(value) > SMALL * np.sqrt(abs(entries[p, p][0] * entries[q, q][0]))], where, e.names)
    return found


def transient_mesh_errors(result) -> dict:
    """``{"charge" | "current" | "loss": (the largest estimated error over the largest value in time, what it is of, the region
    that adds most to it, that region's share)}``.

    The first instant, at which the loss is often the largest, is judged with the permittivity alone. The last, and those of the largest energy and the largest loss, are
    judged with ``sigma + eps / T`` for the whole time T: polarization in a run that is short against the relaxation times,
    conduction in a long one."""
    from scipy.constants import epsilon_0
    e, found, a = _Estimate(result), {}, result.solver_arguments
    sigma, eps = e.table(a["electrical_conductivity"]), epsilon_0 * e.table(a["relative_permittivity"])
    v, energy, loss = result.electric_potential, result.stored_energy, result.joule_power
    top = float(energy.max())
    volts = max(float(np.max(np.abs(x))) for x in result.voltages.values())
    each = result.region_joule_power

    def loss_part(name):
        """The first loss over the largest in time."""
        if result.metal_start[0] and name in (None, *result.metal_start[0]):
            return 0.0                                          # means nothing (W-METAL-START)
        series = loss if name is None else each[:, e.names.index(name)]
        return float(series[0] / series.max())
    if energy[0] > SMALL * top:
        (row,), (lost,), _entries, scale = _judged(e, [v[0]], eps, sigma if loss[0] > 0 else None)
        _worst(found, "charge", [(part, f"the charge of {n!r}", error) for part, n, error in _currents(row, scale * volts)],
               " at the first time", e.names)
        _worst(found, "loss", [(_size(error) / value * loss_part(n), _region(n), error) for n, (value, error) in lost.items()],
               " at the first time", e.names)
    at = [k for k in sorted({len(v) - 1, max(1, int(energy.argmax())), 1 + int(loss[1:].argmax())}) if energy[k] > SMALL * top]
    if not at:
        return found
    rows, losses, _entries, scale = _judged(e, [v[k] for k in at], sigma + eps / float(result.time[-1] - result.time[0]),
                                            sigma if loss.max() > 0 else None)
    kind = "current" if loss.max() > 0 else "charge"
    largest = {n: max(abs(row[n][0]) for row in rows) for n in e.conductors}
    most = {n: max(found_loss.get(n, (0.0,))[0] for found_loss in losses) for n in [None, *e.names]}
    for k, row, lost in zip(at, rows, losses):
        where = f" at {float(result.time[k]):.4g} s"
        _worst(found, kind, [(part * abs(row[n][0]) / largest[n], f"the {kind} of {n!r}", error)
                             for part, n, error in _currents(row, scale * volts)], where, e.names)
        _worst(found, "loss", [(_size(error) / most[n], _region(n), error) for n, (_value, error) in lost.items()], where, e.names)
    return found


def electrostatic_mesh_errors(result, alone) -> dict:
    """``{"charge" | "capacitance" | "energy": (the largest estimated relative error, what it is of, the region that adds most to it,
    that region's share)}`` of an ``em.electrostatics3d`` result.

    ``alone(name)`` is the potential (N,) with one conductor at 1 V and the others at 0 V, by the factor or the iteration of the
    solve; None: the energy alone is judged. The energy of the mesh is too large by the energy of the error itself. What is kept of
    each conductor is of the nodes' size, as an array of the elements for each would take more memory than the solve."""
    from scipy.constants import epsilon_0
    e, found = _Estimate(result), {}
    weight = epsilon_0 * e.table(result.solver_arguments["relative_permittivity"])
    off = e.off(e.field(result.electric_potential))
    energy = result.stored_energy
    if not energy > 0:
        return found
    error = e.product(off, off, weight) / 2
    _worst(found, "energy", [(_size(error) / energy, "the stored energy", error)], "", e.names)
    if alone is None:
        return found
    *others, last = e.conductors
    kept, rest = {}, np.zeros(len(e.x))
    for n in others:
        potential = alone(n)
        kept[n] = potential, e.averages(e.field(potential))
        rest -= potential
    kept[last] = rest, e.averages(e.field(rest))            # all of them at 1 V make no field

    def smooth(name):
        potential, averages = kept[name]
        return e.less(averages, e.field(potential))
    row = {n: (float(result.solved.charge[n]), e.product(off, smooth(n), weight)) for n in e.conductors}
    del off
    _worst(found, "charge", [(part, f"the charge of {n!r}", error) for part, n, error in _currents(row, 0.0)], "", e.names)
    names, matrix = result.matrix_conductors, result.capacitance_matrix
    parts = []
    for i, a in enumerate(names):
        one = smooth(a)
        for j, b in enumerate(names[i:], i):
            if abs(matrix[i, j]) > SMALL * np.sqrt(abs(matrix[i, i] * matrix[j, j])):
                error = e.product(one, one if a == b else smooth(b), weight)
                parts.append((_size(error) / abs(matrix[i, j]), f"the capacitance matrix's entry {a!r}, {b!r}", error))
    _worst(found, "capacitance", parts, "", e.names)
    return found
