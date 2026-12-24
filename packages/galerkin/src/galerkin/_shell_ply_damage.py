# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Damage of the plies of corotational facets, for galerkin.shell_damage_path. Internal module, consistent units.

Every facet, sublayer (a ply cut into equal parts) and family, fibre 0 and matrix 1, has one stiffness factor. The failure
index r of a family is its present stress over its own factor: a broken fibre no longer strains the matrix through Poisson's
ratio, nor the other way round, so the two are solved together (mean squares over the sublayer's thickness and the facet's
three points, of tension and compression apart). With kappa the largest r so far, the factor is

    f = (last - kappa) / (kappa (last - 1))   from kappa = 1 to last,   last = G / (l g0),

g0 the energy density stored at kappa = 1, l the facet's extent across the crack. That is a stress that falls linearly to zero
and dissipates G per crack area. ``respond`` gives the facets' local forces and their exact derivative, which is not
symmetric.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ._plate_common import MID_RULE, bending_operator, shear_operator

#: stiffness left to a family that is broken
RESIDUAL = 1e-3
#: a family with this fraction left is broken: it carries nothing to speak of, and its stiffness changes too fast to follow
BROKEN = RESIDUAL
#: how closely below the end of its softening a family counts as broken
NEAR = 5e-6
#: the two families of a sublayer agree after at most this many turns
SETTLE = 60
FIBER, MATRIX = 0, 1
_GAUSS = 0.5 / np.sqrt(3.0)


@dataclass
class History:
    """What a state remembers, each (facets, sublayers, 2): the largest index, its value at the end of softening and the
    energy per volume that softening costs (both only meaningful above 1)."""
    kappa: np.ndarray
    last: np.ndarray
    cost: np.ndarray


class PlyDamage:
    """``plies``: laminate_crack_band.Plies of the sublayers; ``strength`` (T, P, 5), ``energy`` (P, 5) in the order of
    laminate_crack_band.MODES; ``length`` (T, P, 2) across fibre and matrix cracks; ``axis``: cosine and sine of the material
    axis in each facet; ``drilling`` (T, 33, 33): the stiffness that ties the rotation about the normal."""

    def __init__(self, geo, axis, plies, strength, energy, length, criterion, drilling):
        self.plies, self.strength, self.energy, self.length = plies, strength, energy, length
        self.maximum_stress = criterion == "maximum_stress"
        self.drilling, self.area = drilling, geo.area
        c, s = axis
        lam = MID_RULE[0]
        bend = bending_operator(geo.p2_gradients(lam))                       # (T, 3, 3, 12)
        to_material = np.stack([np.stack([c * c, s * s, c * s], 1), np.stack([s * s, c * c, -c * s], 1),
                                np.stack([-2 * c * s, 2 * c * s, c * c - s * s], 1)], axis=1)
        turn = np.stack([np.stack([c, s], 1), np.stack([-s, c], 1)], axis=1)
        operator = np.einsum("tab,tqbi->tqai", to_material, bend)
        # generalised strains [membrane, curvature, transverse shear] in material axes at the three points
        self.strain = np.zeros((len(c), 3, 8, 33))
        self.strain[:, :, :3, 15:27], self.strain[:, :, 3:6, 3:15] = operator, operator
        self.strain[:, :, 6:, :15] = np.einsum("tab,tqcb,tci->tqai", turn, geo.whitney(lam), shear_operator(geo))
        t = plies.thickness
        self.z = 0.5 * (plies.z[:-1] + plies.z[1:])[:, None] + t[:, None] * np.array([-_GAUSS, _GAUSS])
        self.volume = geo.area[:, None] * t                                  # (T, P)
        whole = np.ones((1, len(t)))
        whole = plies.stiffness(whole, whole)[0]
        # stress of the undamaged ply by its own strain, and by the strain across, which counts as far as the other family holds
        self.own = np.stack([whole[:, 0, 0], whole[:, 1, 1], whole[:, 2, 2]], axis=1)
        self.cross = whole[:, 0, 1]
        self.modulus = np.stack([plies.e1, plies.e1, plies.e2, plies.e2, plies.g12], axis=1)
        across = np.einsum("pia,pi,pib->pab", plies.turn_shear, np.stack([plies.g13, plies.g23], 1), plies.turn_shear)
        self.transverse = plies.k * across                                   # (P, 2, 2), times the matrix factor

    def start(self):
        shape = (*self.volume.shape, 2)
        return History(np.zeros(shape), np.full(shape, np.inf), np.zeros(shape))

    @staticmethod
    def ends(last):
        """The index at which a family is broken."""
        with np.errstate(invalid="ignore"):
            return np.where(np.isfinite(last), last / (1.0 + BROKEN * (last - 1.0)), np.inf)

    # -- the law ---------------------------------------------------------------------------------------------------
    def broken(self, h):
        return h.kappa >= self.ends(h.last) * (1.0 - NEAR)

    def factors(self, h, keep=None):
        """``keep``: families that go on softening even past their end, for a step that ends there."""
        k = np.maximum(h.kappa, 1.0)
        with np.errstate(invalid="ignore"):
            f = np.where(np.isfinite(h.last), (h.last - k) / (k * (h.last - 1.0)), 1.0)
        gone = self.broken(h) if keep is None else self.broken(h) & ~keep
        return np.maximum(np.where(gone, RESIDUAL, f), RESIDUAL)

    def spent(self, h):
        """Energy that the softening so far has cost, by the largest indices alone."""
        with np.errstate(invalid="ignore"):
            part = np.where(np.isfinite(h.last), (np.clip(h.kappa, 1.0, self.ends(h.last)) - 1.0) / (h.last - 1.0), 0.0)
        return float((self.volume[..., None] * h.cost * part).sum())

    def ply_strain(self, g):
        """(T, P, 3, 2, 3) strain in ply axes at the points and two heights of each sublayer, from g (T, 3, 8)."""
        flat, bent = (np.einsum("pia,tqa->tpqi", self.plies.turn, g[..., cut]) for cut in (slice(0, 3), slice(3, 6)))
        return flat[:, :, :, None] - self.z[:, None, :, None] * bent[:, :, :, None]

    def stresses(self, eps, f):
        """(T, P, 3, 2, 3) stress of each family over its own factor."""
        fib, mat = f[..., FIBER, None, None], f[..., MATRIX, None, None]
        own, cross = self.own[:, None, None], self.cross[:, None, None]
        return np.stack([own[..., 0] * eps[..., 0] + mat * cross * eps[..., 1],
                         own[..., 1] * eps[..., 1] + fib * cross * eps[..., 0], own[..., 2] * eps[..., 2]], axis=4)

    def measure(self, stress):
        """The failure indices r (T, P, 2), the mean squares m (T, P, 5) of the stresses in the order of laminate_crack_band.MODES,
        their weights in r^2 (T, P, 5) and the leading mode of each family (T, P, 2)."""
        m = np.stack([(np.maximum(stress[..., c] * sign, 0.0) ** 2).mean(axis=(2, 3)) for c, sign in ((0, 1), (0, -1), (1, 1), (1, -1))]
                     + [(stress[..., 2] ** 2).mean(axis=(2, 3))], axis=2)
        w = self.strength ** -2.0
        terms = w * m
        if self.maximum_stress:                                              # the larger of the two stresses alone
            sheared = terms[..., 4] > terms[..., 2] + terms[..., 3]
            w = w * np.stack([sheared | True, sheared | True, ~sheared, ~sheared, sheared], axis=2)
            terms = w * m
        r = np.sqrt(np.stack([terms[..., :2].sum(axis=2), terms[..., 2:].sum(axis=2)], axis=2))
        return r, m, w, np.stack([terms[..., :2].argmax(axis=2), 2 + terms[..., 2:].argmax(axis=2)], axis=2)

    def grown(self, r, m, before, failing):
        """The history after indices r, which families grow, which of them start, and the slope of an onset (or None)."""
        grows = r > np.maximum(before.kappa, 1.0) if failing is None else failing
        fresh = grows & ~np.isfinite(before.last)
        last, cost, slope = before.last, before.cost, None
        if fresh.any():
            new_last, new_cost, slope = self.onset(r, m)
            last, cost = np.where(fresh, new_last, last), np.where(fresh, new_cost, cost)
        kappa = np.where(grows, np.maximum(np.maximum(r, 1.0), before.kappa), before.kappa)
        return History(kappa, last, cost), grows, fresh, slope

    def settle(self, eps, before, failing=None):
        """The factors at which stresses and histories agree, and all that led to them."""
        f = self.factors(before)
        for _ in range(SETTLE):
            stress = self.stresses(eps, f)
            r, m, w, mode = self.measure(stress)
            after, grows, fresh, slope = self.grown(r, m, before, failing)
            new = self.factors(after, failing)
            change = float(np.abs(new - f).max())
            f = new
            if change <= 1e-15:
                break
        return f, after, grows, fresh, slope, stress, r, m, w, mode

    def index(self, eps, before):
        return self.settle(eps, before)[6]

    def onset(self, r, m):
        """(last, cost) of a family that starts to soften now with these stresses, and the relative change of ``last`` by each
        mean square (T, P, 5), without that of r^2."""
        stored = m / (2.0 * self.modulus)
        cost, last, slope = np.empty(r.shape), np.empty(r.shape), np.empty(m.shape)
        for family, cut in enumerate((slice(0, 2), slice(2, 5))):
            all_ = np.maximum(stored[..., cut].sum(axis=2), 1e-300)
            paid = np.maximum((self.energy[:, cut] * stored[..., cut]).sum(axis=2), 1e-300)
            cost[..., family] = paid / all_ / self.length[..., family]
            last[..., family] = cost[..., family] * np.maximum(r[..., family], 1e-150) ** 2 / all_
            slope[..., cut] = (self.energy[:, cut] / paid[..., None] - 2.0 / all_[..., None]) / (2.0 * self.modulus[:, cut])
        return np.maximum(last, 1.0 + 1e-9), cost, slope

    def respond(self, d, before, *, stiffness=True, failing=None):
        """The local forces (T, 33) at the local unknowns d and, with ``stiffness``, their derivative. ``before``: the history of
        the last state. ``failing`` (T, P, 2) instead of the comparison with it: the families taken to go on failing.
        Also a dict of what else is known: the new history, factors, indices, the slope of the spent energy (T, 33), ..."""
        plies, n = self.plies, len(d)
        g = np.einsum("tqai,ti->tqa", self.strain, d)                        # (T, 3, 8)
        eps = self.ply_strain(g)
        f, after, grows, fresh, slope, stress, r, m, w, mode = self.settle(eps, before, failing)
        kappa, last, cost = after.kappa, after.last, after.cost
        fib, mat = f[..., FIBER], f[..., MATRIX]
        q = plies.stiffness(fib, mat)                                        # (T, P, 3, 3)
        weight = self.volume / 6.0

        def pulled(q_):
            """(T, P, 3, 6) force on membrane strain and curvature at each point of every sublayer with the stiffness q_."""
            s = np.einsum("tpij,tpqhj->tpqhi", q_, eps)
            s = np.einsum("pia,tpqhi->tpqha", plies.turn, s)
            return weight[..., None, None] * np.concatenate([s.sum(axis=3), -np.einsum("ph,tpqha->tpqa", self.z, s)], axis=3)

        gamma = g[..., 6:]
        across = np.einsum("pab,tqb->tpqa", self.transverse, gamma) * (self.volume / 3.0)[..., None, None]     # per matrix factor
        force = np.zeros((n, 3, 8))
        force[..., :6] = pulled(q).sum(axis=1)
        force[..., 6:] = np.einsum("tp,tpqa->tqa", mat, across)
        share = plies.thickness / plies.thickness.sum()
        tie = RESIDUAL + (1.0 - RESIDUAL) * (share * fib * mat).sum(axis=1)
        held = np.einsum("tij,tj->ti", self.drilling, d)
        s = np.einsum("tqai,tqa->ti", self.strain, force) + tie[:, None] * held
        known = dict(history=after, factors=f, index=r, mode=mode, grows=grows, strain=eps, gamma=gamma, tie=tie,
                     tied=0.5 * np.einsum("ti,ti->t", held, d))
        if not stiffness:
            return s, None, known
        k = self.secant(f, q)
        # derivative of the factors: by the mean squares m, which are quadratic in the strain
        hot = grows & ~self.broken(after) if failing is None else failing     # taken to fail up to the end itself
        family = np.array([0, 0, 1, 1, 1])
        with np.errstate(all="ignore"):
            by_r2 = 0.5 * w / kappa[..., family]                             # d kappa / d m
            la, ka = last[..., family], kappa[..., family]
            slow = -la / (ka ** 2 * (la - 1.0)) * by_r2
            if slope is not None:                                            # an onset inside the step: its end moves as well
                turn = (ka - 1.0) / (ka * (la - 1.0) ** 2) * la * (slope + w / ka ** 2)
                slow = slow + np.where(fresh[..., family], turn, 0.0)
            pay = (self.volume[..., None] * cost[..., family]) / (la - 1.0) * by_r2
        active = hot[..., family]
        rate, spend = np.where(active, slow, 0.0), np.where(active, pay, 0.0)
        some = np.flatnonzero(active.any(axis=(1, 2)))
        known["spend"] = np.zeros((n, 33))
        if len(some):
            e = eps[some]
            # each mean square falls or rises with the part of its stress that has its sign; summed over the modes of a family
            parts = stress[some]
            parts = np.stack([np.maximum(parts[..., 0], 0), np.minimum(parts[..., 0], 0), np.maximum(parts[..., 1], 0),
                              np.minimum(parts[..., 1], 0), parts[..., 2]], axis=4)                       # (n, P, 3, 2, 5)
            own, cross, turn = self.own, self.cross, plies.turn
            b = self.strain[some][:, :, :6]                                  # (n, 3, 6, 33)

            def by_strain(by_square):
                """The slopes of both families by the local unknowns (n, P, 2, 33) at fixed factors, and by the factor of the other
                family (n, P, 2), from those by the mean squares."""
                pull = parts * by_square[:, :, None, None, :] / 3.0
                pull = np.stack([pull[..., :2].sum(axis=4), pull[..., 2:4].sum(axis=4), pull[..., 4]], axis=4)     # by the stresses
                other = np.stack([(pull[..., 0] * e[..., 1]).sum(axis=(2, 3)), (pull[..., 1] * e[..., 0]).sum(axis=(2, 3))], axis=2)
                g, h = f[some][..., FIBER, None, None], f[some][..., MATRIX, None, None]
                along = np.zeros((*pull.shape[:4], 2, 3))                    # by the strains in ply axes, for each family
                along[..., 0, 0], along[..., 0, 1] = own[:, None, None, 0] * pull[..., 0], h * cross[:, None, None] * pull[..., 0]
                along[..., 1, 0], along[..., 1, 1] = g * cross[:, None, None] * pull[..., 1], own[:, None, None, 1] * pull[..., 1]
                along[..., 1, 2] = own[:, None, None, 2] * pull[..., 2]
                along = np.einsum("tpqhfi,pia->tpqhfa", along, turn)
                both = np.concatenate([along.sum(axis=3), -np.einsum("ph,tpqhfa->tpqfa", self.z, along)], axis=4)
                return np.einsum("tpqfa,tqai->tpfi", both, b, optimize=True), other * cross[:, None]

            direct, coupled = by_strain(rate[some])
            loop = 1.0 - coupled[..., 0] * coupled[..., 1]
            by = np.stack([direct[:, :, 0] + coupled[..., 0, None] * direct[:, :, 1],
                           direct[:, :, 1] + coupled[..., 1, None] * direct[:, :, 0]], axis=2) / loop[..., None, None]   # d factor
            paid, more = by_strain(spend[some])
            known["spend"][some] = (paid + more[..., None] * by[:, :, ::-1]).sum(axis=(1, 2))
            dq = self.stiffness_slopes(fib[some], mat[some])
            push = np.zeros((len(some), len(share), 2, 3, 8))
            for a in (FIBER, MATRIX):
                t = np.einsum("tpij,tpqhj,pia->tpqha", dq[a], e, plies.turn)
                push[:, :, a, :, :3], push[:, :, a, :, 3:6] = t.sum(axis=3), -np.einsum("ph,tpqha->tpqa", self.z, t)
            push[..., :6] *= weight[some][:, :, None, None, None]
            push[:, :, MATRIX, :, 6:] = across[some]
            left = np.einsum("tpfqa,tqai->tpfi", push, self.strain[some])
            by_tie = (1.0 - RESIDUAL) * share[:, None] * np.stack([mat[some], fib[some]], axis=2)
            left = left + by_tie[..., None] * held[some][:, None, None]
            k[some] += np.einsum("tpfi,tpfj->tij", left, by, optimize=True)
        return s, k, known

    def stiffness_slopes(self, fib, mat):
        """Derivatives of ``Plies.stiffness`` by the fibre and by the matrix factor."""
        p = self.plies
        c = p.nu ** 2 * p.e2 / p.e1
        den2 = (1.0 - fib * mat * c) ** 2
        out = np.zeros((2, *fib.shape, 3, 3))
        out[0, ..., 0, 0], out[0, ..., 1, 1] = p.e1 / den2, mat ** 2 * c * p.e2 / den2
        out[0, ..., 0, 1] = out[0, ..., 1, 0] = mat * p.nu * p.e2 / den2
        out[1, ..., 1, 1], out[1, ..., 0, 0] = p.e2 / den2, fib ** 2 * c * p.e1 / den2
        out[1, ..., 0, 1] = out[1, ..., 1, 0] = fib * p.nu * p.e2 / den2
        out[1, ..., 2, 2] = p.g12
        return out

    def secant(self, f, q=None):
        """The facets' local stiffness (T, 33, 33) at fixed factors, symmetric."""
        p, fib, mat = self.plies, f[..., FIBER], f[..., MATRIX]
        q = p.stiffness(fib, mat) if q is None else q
        bar = np.einsum("pia,tpij,pjb->tpab", p.turn, q, p.turn, optimize=True)
        a, b, d = (np.einsum("p,tpab->tab", v, bar) for v in p.moments)
        section = np.zeros((len(f), 8, 8))
        section[:, :3, :3], section[:, 3:6, 3:6], section[:, :3, 3:6], section[:, 3:6, :3] = a, d, -b, -b
        section[:, 6:, 6:] = np.einsum("p,tp,pab->tab", p.thickness, mat, self.transverse)
        share = p.thickness / p.thickness.sum()
        tie = RESIDUAL + (1.0 - RESIDUAL) * (share * fib * mat).sum(axis=1)
        s = self.strain
        pulled = ((self.area / 3.0)[:, None, None, None] * (section[:, None] @ s)).reshape(len(f), 24, 33)
        return np.swapaxes(s.reshape(len(f), 24, 33), 1, 2) @ pulled + tie[:, None, None] * self.drilling

    def release(self, known):
        """(T, P, 2) energy that a unit loss of each factor would free at the strains of a response."""
        f, eps, gamma = known["factors"], known["strain"], known["gamma"]
        dq = self.stiffness_slopes(f[..., FIBER], f[..., MATRIX])
        out = np.stack([0.5 * np.einsum("tpqhi,tpij,tpqhj->tp", eps, dq[a], eps, optimize=True) / 6.0 for a in (0, 1)], axis=2)
        out[..., MATRIX] += 0.5 * np.einsum("tqa,pab,tqb->tp", gamma, self.transverse, gamma, optimize=True) / 3.0
        return out * self.volume[..., None]
