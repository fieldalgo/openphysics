# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The bilinear mixed-mode cohesive law and the load-path solver of zero-thickness interfaces, for any dimension.

A separation is ``[sliding components..., opening]``: one sliding component on an interface line, two in the
tangent plane of an interface surface. The law depends on the sliding only through its length, so it is the same
in both and does not depend on the tangent axes. Formulas and references: docs/packages/galerkin/cohesive_zone2d.md.
"""
from __future__ import annotations

import copy
import warnings

import numpy as np
import scipy.sparse as sp
import scipy.sparse.csgraph as csgraph
import scipy.sparse.linalg as spla

from ._public import refuse_text
from .core.checks import contains_live
from .core.solve import splu

#: halvings of a load step's displacement increment before the dissipation-controlled fallback
MAX_STEP_HALVINGS = 10
#: Newton iterations of a load step solved with the damage held fixed (tried before the dissipation control)
FIXED_DAMAGE_ITERATIONS = 200
#: dissipation-controlled substeps of one load step before CohesiveConvergenceError
MAX_ARC_LENGTH_SUBSTEPS = 2000
#: a residual of this many rounding units of the summed force magnitudes counts as zero
ROUNDING_UNITS = 4.0
#: a load step gets a RuntimeWarning when it moves external work minus strain and dissipated energy by more than
#: WORK_BALANCE_WARNING of the energy dissipated up to that step and by more than WORK_BALANCE_WORK_SHARE of the largest
#: external work up to it
WORK_BALANCE_WARNING = 0.1
WORK_BALANCE_WORK_SHARE = 0.05
#: fewer interface elements than this across the softening zone (``elements_across_the_zone``) get a RuntimeWarning
MINIMUM_ZONE_ELEMENTS = 2.0
#: a dissipation-controlled substep counts only if its damage releases at least this fraction of the energy asked for
RELEASED_FRACTION = 0.1
#: a point that can still carry less than this fraction of its strength does not hold a part of the body
HOLDING_FRACTION = 1e-6
#: an increment in which sound points begin to soften is halved if its work, less the stored and the dissipated energy, is
#: more than this fraction of the dissipated energy
LOST_ENERGY = 0.02
#: relative difference of the loads that one increment and its two halves lead to, at which it is halved
SAME_LOAD = 1e-3
#: with fewer elements across the softening zone than this, such an increment is repeated in two halves
CHECKED_FRONT = 4.0
#: the first dissipation-controlled substep asks for this fraction of the smallest energy of an integration point
FIRST_ARC = 0.1
#: an increment that dissipates less than this fraction of the smallest energy of an integration point passes over nothing
NEXT_TO_NOTHING = 1e-9
#: a softening point is let go when no substep can be taken and the energy it still has to release is at most this
#: fraction of the smallest energy of an integration point
LAST_ENERGY = 1e-4
#: a point this close to its damage surface, as a fraction of the separation there, is on it
ON_SURFACE = 1e-12
#: half-width of the band, as a fraction of the mode I onset separation N/K, over which the closing
#: (contact) traction of a damaged point is smoothed
CONTACT_BAND = 1e-2


class CohesiveConvergenceError(RuntimeError):
    """Newton's method did not converge in load step ``step_index`` under displacement or dissipation control.

    ``partial``: the result of the steps before it, or None (nothing converged, or the solver does not keep it).
    ``separated``: the step has an equilibrium, but it separates a part that nothing else holds."""

    def __init__(self, message, step_index):
        super().__init__(message)
        self.step_index = step_index
        self.separated = False
        self.partial = None


def cohesive_scalar(name, value, module, *, positive=True, lower=None):
    refuse_text(name, value)
    if contains_live(value):
        raise TypeError(f"{name}: {module} takes NumPy numbers only (JAX/PyTorch values are not supported)")
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise TypeError(f"{name}: a real number")
    v = float(value)
    if not np.isfinite(v) or (positive and v <= 0) or (lower is not None and v < lower):
        raise ValueError(f"{name}: must be finite and {'> 0' if positive else f'>= {lower}'}")
    return v


def law_parameters(law):
    """(K, delta_n0, delta_s0, delta_nf, delta_sf, eta) of a cohesive law record."""
    k = law.cohesive_stiffness
    n0, s0 = law.cohesive_normal_strength / k, law.cohesive_shear_strength / k
    nf = 2 * law.mode_i_fracture_energy / law.cohesive_normal_strength
    sf = 2 * law.mode_ii_fracture_energy / law.cohesive_shear_strength
    return k, n0, s0, nf, sf, law.mixed_mode_exponent


def closing(n, band):
    """The C1 closing function c(n) of a damaged point's normal traction (1 - d) K n + d K c(n), its slope
    and its potential: min(n, 0), 1 or 0 and n^2/2 + band^2/6 or 0 outside |n| < band; inside
    -(band - n)^2/(4 band), (band - n)/(2 band) and (band - n)^3/(12 band)."""
    inside = np.abs(n) < band
    low = n <= -band
    gap = band - n
    value = np.where(low, n, np.where(inside, -gap * gap / (4 * band), 0.0))
    slope = np.where(low, 1.0, np.where(inside, gap / (2 * band), 0.0))
    potential = np.where(low, 0.5 * n * n + band * band / 6, np.where(inside, gap ** 3 / (12 * band), 0.0))
    return value, slope, potential


def secant_law(params, delta, damage):
    """(traction, tangent) at separations (P, D) with the damage held fixed."""
    k = params[0]
    value, slope, _ = closing(delta[:, -1], CONTACT_BAND * params[1])
    traction = (1 - damage)[:, None] * k * delta
    traction[:, -1] += damage * k * value
    size = delta.shape[1]
    tangent = np.zeros((len(delta), size, size))
    axes = np.arange(size)
    tangent[:, axes, axes] = ((1 - damage) * k)[:, None]
    tangent[:, -1, -1] += damage * k * slope
    return traction, tangent


def bilinear_law(params, delta, hist, surface_softens=True, onset=None):
    """(traction, damage, tangent, delta_0, delta_f) of the bilinear law at separations (P, D).

    onset (P,): points that take the softening tangent although they may still be just below the damage surface."""
    k, n0, s0, nf, sf, eta = params
    s, n = delta[:, :-1], delta[:, -1]
    npos = np.maximum(n, 0.0)
    s2 = np.sum(s * s, axis=1)
    lam2 = s2 + npos * npos
    lam = np.sqrt(lam2)
    safe = lam > 0
    b = np.where(safe, s2 / np.where(safe, lam2, 1.0), 0.0)
    be = b ** eta
    d0 = np.sqrt(n0 * n0 + (s0 * s0 - n0 * n0) * be)
    df = (n0 * nf + (s0 * sf - n0 * nf) * be) / d0
    with np.errstate(divide="ignore", invalid="ignore"):
        trial = np.where(lam > d0, df * (lam - d0) / (np.where(safe, lam, 1.0) * (df - d0)), 0.0)
    trial = np.clip(trial, 0.0, 1.0)
    growing = trial > hist
    d = np.where(growing, trial, hist)
    traction, tangent = secant_law(params, delta, d)
    # a point on the damage surface (trial = history, as after a converged loading step) takes the
    # softening tangent when surface_softens (the start of a dissipation-controlled substep needs it);
    # otherwise the secant one (the elastic predictor of a displacement-controlled step)
    on_surface = (trial >= hist) if surface_softens else growing
    softens = on_surface & (trial > 0.0) & (trial < 1.0) & safe
    i = np.flatnonzero(softens if onset is None else softens | onset)
    if len(i):
        li, bi, d0i, dfi, ni, si = lam[i], b[i], d0[i], df[i], npos[i], s[i]
        dd_dlam = dfi * d0i / (li * li * (dfi - d0i))
        dd_dd0 = dfi * (li - dfi) / (li * (dfi - d0i) ** 2)
        dd_ddf = -d0i * (li - d0i) / (li * (dfi - d0i) ** 2)
        bem1 = bi ** (eta - 1)
        dd0_db = (s0 * s0 - n0 * n0) * eta * bem1 / (2 * d0i)
        ddf_db = ((s0 * sf - n0 * nf) * eta * bem1 - dfi * dd0_db) / d0i
        dd_db = dd_dd0 * dd0_db + dd_ddf * ddf_db
        n_ratio, s_ratio = ni / li, si / li[:, None]             # ratios: lam^4 underflows at nanometre scales
        grad = np.column_stack([s_ratio * (dd_dlam + dd_db * 2 * n_ratio ** 2 / li)[:, None],
                                n_ratio * (dd_dlam - dd_db * 2 * bi / li)])
        value = closing(n[i], CONTACT_BAND * n0)[0]
        damaged = np.column_stack([si, n[i] - value])            # -d(traction)/dd divided by K
        tangent[i] -= k * damaged[:, :, None] * grad[:, None, :]
    return traction, d, tangent, d0, df


def dissipated_density(params, d0, df, d_old, d_new):
    """Exact integral of (K lam^2 / 2) dd from d_old to d_new on the loading branch at a fixed mixity (J/m^2)."""
    k = params[0]
    span = df - d0
    return 0.5 * k * d0 * d0 * df * df / span * (1.0 / (df - d_new * span) - 1.0 / (df - d_old * span))


def evaluate_law(law, interface_separation, damage, size):
    """The checked public evaluation: (traction (P, size), damage (P,), tangent (P, size, size))."""
    refuse_text("interface_separation", interface_separation)
    refuse_text("damage", damage)
    delta = np.asarray(interface_separation, dtype=float).reshape(-1, size)
    hist = np.asarray(damage, dtype=float).reshape(-1)
    if hist.shape != (len(delta),):
        raise ValueError("damage: one value per separation")
    if not (np.all(np.isfinite(delta)) and np.all(np.isfinite(hist))):
        raise ValueError("interface_separation and damage must be finite")
    if np.any((hist < 0) | (hist > 1)):
        raise ValueError("damage: values in [0, 1]")
    return bilinear_law(law_parameters(law), delta, hist)[:3]


def rigid_motions(nodes, cells):
    """(D N, M): the rigid motions of every connected part of the mesh, one part after the other, each part's
    translations and then its rotations about its middle, scaled to a largest displacement of about 1."""
    count, dim = nodes.shape
    corner = np.repeat(cells[:, :1], cells.shape[1] - 1, axis=1).ravel()
    graph = sp.coo_matrix((np.ones(len(corner)), (corner, cells[:, 1:].ravel())), shape=(count, count))
    parts, part = csgraph.connected_components(graph, directed=False)
    out = []
    for k in range(parts):
        mine = np.flatnonzero(part == k)
        x = nodes[mine] - nodes[mine].mean(axis=0)
        x = x / (np.abs(x).max() or 1.0)
        for axis in range(dim):
            motion = np.zeros((count, dim))
            motion[mine, axis] = 1.0
            out.append(motion.ravel())
        for a in range(dim):
            for b in range(a + 1, dim):
                motion = np.zeros((count, dim))
                motion[mine, a], motion[mine, b] = -x[:, b], x[:, a]
                out.append(motion.ravel())
    return np.column_stack(out)


def warn_of_work_defect(steps, work, strain_energy, dissipated, stacklevel):
    """Warn of the load step that breaks the work balance most, if any does by enough (WORK_BALANCE_WARNING).

    Both shares are of what the path has reached by that step, so later steps cannot silence it. The share of the work
    keeps a small step quiet. A first step that already damages the interface moves the balance by
    all it dissipates, however small it is: its trapezoidal work from the origin equals the strain energy."""
    work, dissipated = np.asarray(work, dtype=float), np.asarray(dissipated, dtype=float)
    moved = np.abs(np.diff(work - strain_energy - dissipated, prepend=0.0))
    flagged = ((dissipated > 0) & (moved > WORK_BALANCE_WARNING * dissipated)
               & (moved > WORK_BALANCE_WORK_SHARE * np.maximum.accumulate(np.abs(work))))
    if not flagged.any():
        return
    worst = int(np.argmax(np.where(flagged, moved, 0.0)))
    first = ("; this first step already damages the interface, so begin with a step that stays elastic"
             if worst == 0 else "")
    warnings.warn(f"load step {worst} (control_displacement {float(steps[worst])!r} m) moves external work minus strain "
                  f"and dissipated energy by {100 * moved[worst] / dissipated[worst]:.0f} % of the energy dissipated so "
                  "far: the step is too large for the work integral, or the solution left the loading path; compare the force and the "
                  f"damage with a run in smaller steps{first}", RuntimeWarning, stacklevel=stacklevel)


def softened_fraction(damage, surface, params):
    """How far each point has softened: 0 at the peak traction, 1 at the final separation, linear in the separation.

    The damage itself is no measure of it: with a stiff interface it is 0.99 just past the peak. surface (P, 2) holds
    the onset and final separations at the mixity where the damage last grew, nan where it never has."""
    ratio = np.where(np.isnan(surface[:, 0]), params[1] / params[3], surface[:, 0] / surface[:, 1])
    return ratio * damage / (1 - damage * (1 - ratio))


def elements_across_the_zone(corner_fraction, damage, area, separated=False):
    """The number of interface elements across the softening zone, or inf while nothing softens.

    corner_fraction (E, C): the softened fraction, linear over an element, at its corners; damage (E, P); area (E,).
    An element that spans the share v of the fall from the peak traction to zero stands for 1/v elements across the
    zone; the result is 1 over the area mean of v over the elements that hold part of the fall: a point of
    0 < damage < 1, or points of damage 0 and of damage 1. Before the crack grows the zone holds only part of the fall
    and the number is larger. separated: a point has just reached damage 1. If no element holds part of the fall
    then, while sound interface is left, the whole zone is shorter than an element and the number is 0."""
    zone = np.any((damage > 0) & (damage < 1), axis=1) | (np.any(damage <= 0, axis=1) & np.any(damage >= 1, axis=1))
    share = np.ptp(corner_fraction[zone], axis=1) @ area[zone]
    if share > 0:
        return float(area[zone].sum() / share)
    return 0.0 if separated and np.any(damage < 1) else np.inf


def warn_of_coarse_interface(steps, counts, stacklevel):
    """Warn of the load step with the fewest elements across the softening zone, if below MINIMUM_ZONE_ELEMENTS."""
    worst = int(np.argmin(counts))
    if counts[worst] >= MINIMUM_ZONE_ELEMENTS:
        return
    number = f"about {counts[worst]:.1f}" if counts[worst] >= 0.5 else "less than one"
    warnings.warn(f"load step {worst} (control_displacement {float(steps[worst])!r} m) has {number} "
                  f"interface element{'s' if counts[worst] >= 0.5 else ''} across the zone where the traction falls to zero, fewer than "
                  f"{MINIMUM_ZONE_ELEMENTS:g}: the force can then depend on the element size and on the steps; make "
                  "the interface elements shorter in the direction of growth", RuntimeWarning, stacklevel=stacklevel)


def _separate_fronts(faces):
    """The front (0, 1, ...) of each interface element (E, C): elements that share a node are of one."""
    elements, corners = faces.shape
    nodes, inverse = np.unique(faces, return_inverse=True)
    touch = sp.csr_matrix((np.ones(faces.size), (np.repeat(np.arange(elements), corners), inverse.ravel())), shape=(elements, len(nodes)))
    return csgraph.connected_components(touch @ touch.T, directed=False)[1]


def release_beyond_the_crack(path, steps, loads, faces):
    """(load step, energy release rate, fracture energy, largest separation over that at the strength) next to a crack that never grew.

    None when anything softened on the path or no crack was there at the start. The stress ahead of a crack reaches the strength
    over the length of the softening zone only. Its mean over a much longer element can stay below the strength at any load, and
    ``warn_of_coarse_interface`` counts only elements that soften. So, at the step with the largest load, the cracks are lengthened
    by the row of elements next to them: half the squared load times the change of the compliance f . u / P is the energy released.
    It is divided among the fronts in proportion to half the traction before times the separation after under the same load (crack
    closure), as a crack without load releases nothing. A front's part over the area of its row is its mean energy release rate, to be
    compared with the fracture energy of the law at the mode mixity its row had before. The front with the largest ratio is given.
    faces (E, C): the nodes of the interface elements on one side. A path without damage costs two more linear solves."""
    if path.dissipated > 0:
        return None
    damage = path.d_hist.reshape(len(path.area), -1)
    cracked, sound = np.all(damage >= 1, axis=1), np.all(damage <= 0, axis=1)
    row = sound & np.any(np.isin(faces, faces[cracked]), axis=1)
    worst = int(np.argmax(np.abs(loads)))
    if not np.all(cracked | sound) or not row.any() or loads[worst] == 0:
        return None
    ahead, compliance, states = np.repeat(row, damage.shape[1]), [], []
    for grown in (False, True):
        trial = copy.copy(path)
        trial.d_hist = np.where(np.repeat(cracked | row & grown, damage.shape[1]), 1.0, 0.0)
        trial.u, trial.lam = np.zeros_like(path.u), 0.0
        solved = trial.newton_at_fixed_damage(steps[worst], may_soften=True)
        if solved is None or solved[1] == 0:
            return None
        compliance.append(float(path.f @ solved[0]) / solved[1])
        states.append([part[ahead] for part in solved[2]])
    (separation, traction, _, _, onset, final), (opened, *_) = states
    front = np.repeat(_separate_fronts(faces[row]), damage.shape[1])
    total = lambda values: np.bincount(front, path.weight[ahead] * values)                        # noqa: E731
    stored = np.abs(np.sum(separation * traction, axis=1))
    closure = total(np.sum(traction * opened, axis=1))
    if closure.sum() == 0:
        return None
    released = 0.5 * loads[worst] ** 2 * (compliance[1] - compliance[0]) * closure / closure.sum() / total(np.ones(len(front)))
    size = np.sqrt(np.sum(separation[:, :-1] ** 2, axis=1) + np.maximum(separation[:, -1], 0.0) ** 2) / onset
    loaded = total(stored) > 0
    if not loaded.any():
        return None
    toughness = np.full(len(loaded), np.inf)
    toughness[loaded] = total(stored * 0.5 * path.params[0] * onset * final)[loaded] / total(stored)[loaded]
    most = int(np.argmax(released / toughness))
    return worst, float(released[most]), float(toughness[most]), float(size[front == most].max())


def warn_of_unseen_crack(path, steps, loads, faces, stacklevel):
    """Warn when nothing softened although, on this mesh, a crack releases more than the fracture energy."""
    found = release_beyond_the_crack(path, steps, loads, faces)
    if found is None or not found[1] > found[2]:
        return
    worst, rate, toughness, share = found
    warnings.warn(f"nothing of the interface softens, but at load step {worst} (control_displacement {float(steps[worst])!r} m) a "
                  f"crack would release {rate / toughness:.2g} times the fracture energy on this mesh if it grew by one row of interface "
                  f"elements: it should have grown by then, and the force is too large. The elements are too long to show it: averaged "
                  f"over one, the stress ahead of the crack reaches only {100 * share:.2g} % of the strength. Make them shorter in the "
                  f"direction of growth, about {share ** 2 / 4:.1g} times as long", RuntimeWarning, stacklevel=stacklevel)


class LoadPath:
    """Equilibrium of a linear body with a cohesive interface under a controlled displacement.

    stiffness (n, n): the body. jump (D P, n): separation of point p in rows D p ... D p + D - 1. weight (P,):
    the points' integration weights. The applied force is P f with P unknown; c . u is prescribed step by step.
    area (E,): the interface elements', whose points follow each other in ``weight``. corners (C, P / E): the corner
    values of a field that is linear over an element, from its values at the points. rigid: ``rigid_motions``.
    """

    def __init__(self, stiffness, jump, weight, params, load, control, free, damage, *, relative_tolerance,
                 iteration_limit, point_energy, area, corners, rigid):
        self.k, self.jump, self.weight, self.params = stiffness, jump, weight, params
        self.f, self.c, self.free = load, control, free
        self.rtol, self.limit = relative_tolerance, iteration_limit
        self.size = jump.shape[0] // len(weight)
        self.k_free, self.jump_free = stiffness[free][:, free], jump[:, free]
        self.ff = load[free]
        self.k_abs, self.jump_abs = abs(stiffness), abs(jump)
        self.points = np.arange(len(weight))
        self.d_hist = damage.copy()
        # onset and final separations at the mixity where each point's damage last grew (nan: it never has)
        self.surface = np.full((len(weight), 2), np.nan)
        self.u, self.lam = np.zeros(len(load)), 0.0
        self.work = self.dissipated = 0.0
        self.point_energy = point_energy
        self.area, self.corners = area, corners
        self.across = np.inf                        # fewest elements across the softening zone in this load step
        self.state = self.interface_state(self.u, self.d_hist)
        self.factorizations = 0
        self.loose = False                          # the last Newton solve ended with a part that nothing holds
        held = np.ones(len(load), dtype=bool)
        held[free] = False
        self.support_rows = np.linalg.qr(rigid[held], mode="r")
        self.point_rows = (jump @ rigid).reshape(len(weight), self.size, -1)
        self.needs_interface = not self.restrained(self.support_rows)

    # ------------------------------------------------------------------ parts that nothing holds
    @staticmethod
    def restrained(rows):
        """No rigid motion of the parts leaves every row at zero."""
        return np.linalg.matrix_rank(rows, tol=1e-9 * max(np.linalg.norm(rows), 1e-300)) == rows.shape[1]

    def leaves_a_loose_part(self, state, contact=True):
        """The supports, the points that still hold and the faces in contact leave a part a rigid motion.

        Such a state is no solution: any position of that part balances, with forces of rounding errors. Newton can
        reach one from far below the separation, by turning the part away, so it halves the step like a divergence.
        A point with next to no strength left does not hold either: whether the damage of a separating point ends at 1
        or a rounding error below it depends on the order of the additions. Contact holds along the normal only;
        contact=False leaves it out."""
        _, _, damage, _, onset, final = state
        apart = (1.0 - damage) * final < HOLDING_FRACTION * (final - damage * (final - onset))
        if not self.needs_interface or not apart.any():
            return False
        touching = apart & (state[0][:, -1] < CONTACT_BAND * self.params[1]) & contact
        motions = self.point_rows.shape[2]
        return not self.restrained(np.vstack([self.support_rows, self.point_rows[~apart].reshape(-1, motions),
                                              self.point_rows[touching][:, -1]]))

    # ------------------------------------------------------------------ interface and linear algebra
    def separation(self, u):
        return (self.jump @ u).reshape(-1, self.size)

    def interface_state(self, u, hist, surface_softens=True, onset=None):
        """(separation, traction, damage, tangent, delta_0, delta_f)"""
        sep = self.separation(u)
        return (sep, *bilinear_law(self.params, sep, hist, surface_softens, onset))

    def below_surface(self):
        """How far each point is below the separation where its damage would grow, as a fraction of it; inf for a point
        that has separated or carries nothing."""
        separation, _, damage, _, onset, final = self.state
        size = np.sqrt(np.sum(separation[:, :-1] ** 2, axis=1) + np.maximum(separation[:, -1], 0.0) ** 2)
        surface = onset * final / (final - damage * (final - onset))
        return np.where((damage < 1.0) & (size > 0.0), 1.0 - size / surface, np.inf)

    def next_to_soften(self):
        """The points the first predictor of a dissipation-controlled substep lets soften, or None.

        While every point is below its damage surface, no direction dissipates and the bordered system of the
        dissipation control is singular: its solution is rounding error, and whether the iteration then finds the
        softening branch depends on the order of the additions. The halved steps have brought the path just below
        the surface, so the points nearest to it soften next. Where points are on the surface, those are the nearest."""
        left = self.below_surface()
        nearest = left.min()
        return left <= max(1.5 * nearest, ON_SURFACE) if np.isfinite(nearest) else None

    def internal(self, u, traction):
        return self.k @ u + self.jump.T @ (traction * self.weight[:, None]).ravel()

    def solve(self, tangent, residual, row_u, row_lam, gap):
        """[[K_t, -f], [row_u, row_lam]] [du, dP] = -[residual, gap] on the free unknowns, or None."""
        n = len(self.weight)
        blocks = sp.bsr_matrix((tangent * self.weight[:, None, None], self.points, np.arange(n + 1)),
                               shape=(self.size * n,) * 2)
        matrix = (self.k_free + self.jump_free.T @ (blocks @ self.jump_free)).tocsc()
        self.factorizations += 1
        try:
            with np.errstate(all="ignore"):
                lu = splu(matrix, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.01,
                               options={"SymmetricMode": True})
                y, z = lu.solve(-residual), lu.solve(self.ff)
                dlam = -(gap + row_u @ y) / (row_u @ z + row_lam)
                du = y + dlam * z
        except RuntimeError:
            return None
        return (du, dlam) if np.all(np.isfinite(du)) and np.isfinite(dlam) else None

    def balanced(self, u, fi, lam):
        """The residual is within the tolerance, or is the rounding error of the internal forces: once an
        interface has separated, those can be far below the terms they are the sum of."""
        residual = np.linalg.norm(fi[self.free] - lam * self.ff)
        scale = max(np.linalg.norm(fi[self.free]), abs(lam) * np.linalg.norm(self.ff))
        if scale == 0.0 or residual <= self.rtol * scale:
            return True
        size = np.abs(u)
        terms = self.k_abs @ size + self.jump_abs.T @ (np.repeat(self.weight, self.size) * self.params[0]
                                                       * (self.jump_abs @ size))
        return residual <= ROUNDING_UNITS * np.finfo(float).eps * np.linalg.norm(terms[self.free])

    # ------------------------------------------------------------------ one substep
    def newton(self, row_u, row_lam, rhs, predictor_softens, onset=None):
        """Equilibrium with row_u . u + row_lam P = rhs from the current state: (u, P, state, iterations) or None."""
        u, lam, ru = self.u.copy(), float(self.lam), row_u[self.free]
        self.loose = False
        for it in range(1, self.limit + 1):
            state = self.interface_state(u, self.d_hist, predictor_softens or it > 1, onset if it == 1 else None)
            r = self.internal(u, state[1])[self.free] - lam * self.ff
            step = self.solve(state[3], r, ru, row_lam, row_u @ u + row_lam * lam - rhs)
            if step is None:
                return None
            u[self.free] += step[0]
            lam += step[1]
            state = self.interface_state(u, self.d_hist)
            if self.balanced(u, self.internal(u, state[1]), lam):
                self.loose = self.leaves_a_loose_part(state)
                return None if self.loose else (u, lam, state, it)
        return None

    def newton_at_fixed_damage(self, target, may_soften=False):
        """Solve c . u = target with the damage held, or None when the solution would add damage, unless it ``may_soften``.

        With the damage held the potential is convex (the closing slope lies in [0, 1]), and each Newton direction
        descends the potential less the work of the updated load P f . u. A line search on that does not cycle
        where the plain iteration does: a step that opens faces lying inside the closing band."""
        u, lam, hist, free = self.u.copy(), float(self.lam), self.d_hist, self.free
        du = np.zeros(len(u))

        def forces(v):
            traction, tangent = secant_law(self.params, self.separation(v), hist)
            return self.internal(v, traction), tangent

        fi, tangent = forces(u)
        for it in range(1, FIXED_DAMAGE_ITERATIONS + 1):
            step = self.solve(tangent, fi[free] - lam * self.ff, self.c[free], 0.0, self.c @ u - target)
            if step is None:
                return None
            du[free] = step[0]
            lam += step[1]
            size = 1.0
            if it > 1:                                  # the first step meets the constraint; later ones keep it
                def slope_at(a):                        # of the potential less the work of the new load
                    return (forces(u + a * du)[0] - lam * self.f) @ du

                start, end = (fi - lam * self.f) @ du, slope_at(1.0)
                if abs(end) > 0.5 * abs(start):
                    low, high = 0.0, 1.0
                    while end < 0 and high < 64:
                        low, high = high, 2 * high
                        end = slope_at(high)
                    for _ in range(40):
                        size = 0.5 * (low + high)
                        middle = slope_at(size)
                        if abs(middle) <= 0.1 * abs(start):
                            break
                        low, high = (size, high) if middle < 0 else (low, size)
            u += size * du
            fi, tangent = forces(u)
            if self.balanced(u, fi, lam):
                state = self.interface_state(u, hist)
                self.loose = self.leaves_a_loose_part(state)
                return (u, lam, state, it) if (may_soften or np.array_equal(state[2], hist)) and not self.loose else None
        return None

    def released(self, state):
        """Energy the damage growth from the current state to ``state`` dissipates, and the points that grew.

        The mean of the integrals at the mixity where the damage last grew and at the end of the substep: second
        order where the mixity changes, the end alone is first order."""
        grew = state[2] > self.d_hist
        end = np.column_stack([state[4][grew], state[5][grew]])
        start = np.where(np.isnan(self.surface[grew]), end, self.surface[grew])
        energy = float(np.sum(self.weight[grew] * 0.5 * sum(
            dissipated_density(self.params, *mix.T, self.d_hist[grew], state[2][grew]) for mix in (start, end))))
        return energy, grew, end

    def zone_after(self, state, grew, end):
        """(onset and final separations where the damage last grew, elements across the softening zone) in ``state``."""
        surface = self.surface.copy()
        surface[grew] = end
        shape = (len(self.area), -1)
        softened = softened_fraction(state[2], surface, self.params).reshape(shape) @ self.corners.T
        return surface, elements_across_the_zone(softened, state[2].reshape(shape), self.area,
                                                 np.any((state[2] >= 1) & (self.d_hist < 1)))

    def passes_over(self, solved, softening=None, smallest=False):
        """The increment may have passed over a snap-back or an elastic stretch, into another equilibrium: halve it.

        A snap-back releases energy that no point dissipates, so the work of an increment in which sound points begin to
        soften must balance. The defect of the trapezoidal work can hide that, but hardly in one increment and in its two
        halves. softening: the points that soften at the start of a dissipation-controlled substep; if they have all
        separated and others grew, the path was perhaps elastic in between, and if the control displacement advanced
        while sound points began to soften, it perhaps went further ahead and back. An increment of the control displacement
        (None) is also too large if a sound point separates in it, except in the smallest one, or if it ends on the
        returning part of a snap-back. With enough elements across the softening zone the front moves on smoothly:
        there only an increment in which points separate too has to balance."""
        u, lam, state, _ = solved
        if softening is not None and np.all(state[2][softening] >= 1) and np.any((state[2] > self.d_hist) & ~softening):
            return True
        begins = np.any((self.d_hist <= 0) & (state[2] > 0))
        separates = np.any((self.d_hist < 1) & (state[2] >= 1))
        dissipated, grew, end = self.released(state)
        if softening is not None:
            ahead = self.direction * (self.c @ (u - self.u)) > 0
            return bool(begins) and (ahead and dissipated > FIRST_ARC * self.point_energy
                                     or abs(self.unbalanced(u, lam, state, dissipated)) > LOST_ENERGY * dissipated)
        if dissipated <= NEXT_TO_NOTHING * self.point_energy:
            return False                                # also the last increment of a step when it is a rounding error
        coarse = self.zone_after(state, grew, end)[1] < CHECKED_FRONT
        if coarse and self.goes_back(state, grew):
            return True
        if not begins or not (separates or coarse):
            return False
        if not smallest and np.any((self.d_hist <= 0) & (state[2] >= 1)):
            return True
        if abs(self.unbalanced(u, lam, state, dissipated)) > LOST_ENERGY * dissipated:
            return True
        return coarse and not self.halves_agree(solved)

    def goes_back(self, state, grew):
        """The state lies on the returning part of a snap-back: the damage would grow with a falling control displacement.

        Newton can converge there, past the turning point, although no controlled displacement leads to it."""
        softening = grew & (state[2] < 1)
        if not softening.any():
            return False
        rate = self.solve(state[3], np.zeros(len(self.free)), self.c[self.free], 0.0, -self.direction)
        if rate is None:
            return True
        du = np.zeros(len(self.u))
        du[self.free] = rate[0]
        opening = state[0].copy()
        opening[:, -1] = np.maximum(opening[:, -1], 0.0)
        growth = np.sum(opening * self.separation(du), axis=1)[softening] / np.linalg.norm(opening[softening], axis=1)
        onset, final = state[4][softening], state[5][softening]
        return float(np.sum(self.weight[softening] * onset * final / (final - onset) * growth)) < 0

    def unbalanced(self, u, lam, state, dissipated):
        """Trapezoidal work of an increment to ``state``, less what is stored and dissipated in it."""
        work = 0.5 * (lam + self.lam) * (self.f @ u - self.f @ self.u)
        return work - self.stored(u, state) + self.strain_energy() - dissipated

    def halves_agree(self, solved):
        """Two halves of an increment of the control displacement balance too and lead to the same load."""
        kept = {name: getattr(self, name) for name in ("u", "lam", "d_hist", "state", "surface", "across", "work", "dissipated")}
        end, defect, total = self.c @ solved[0], 0.0, 0.0
        try:
            for target in (0.5 * (self.c @ self.u + end), end):
                half = self.newton(self.c, 0.0, target, False)
                if half is None:
                    return False
                dissipated = self.released(half[2])[0]
                defect, total = defect + self.unbalanced(*half[:3], dissipated), total + dissipated
                self.accept(half)
            return abs(defect) <= LOST_ENERGY * total and abs(self.lam - solved[1]) <= SAME_LOAD * abs(solved[1])
        finally:
            for name, value in kept.items():
                setattr(self, name, value)

    def let_go(self):
        """The state in which the softening points with next to no energy left have separated, or None.

        The dissipation control approaches the end of a softening point in ever smaller substeps, without reaching it:
        no state releases more than what is left."""
        damage, onset, final = self.state[2], self.state[4], self.state[5]
        last = (damage > 0) & (self.below_surface() <= ON_SURFACE)
        left = self.weight * dissipated_density(self.params, onset, final, damage, np.ones(len(damage)))
        if not last.any() or left[last].max() > LAST_ENERGY * self.point_energy:
            return None
        before = self.d_hist
        self.d_hist = np.where(last, 1.0, before)
        try:
            return self.newton_at_fixed_damage(self.c @ self.u)
        finally:
            self.d_hist = before

    def accept(self, solved):
        u, lam, state, _ = solved
        energy, grew, end = self.released(state)
        self.dissipated += energy
        self.surface, across = self.zone_after(state, grew, end)
        self.across = min(self.across, across)
        self.work += 0.5 * (lam + self.lam) * (self.f @ u - self.f @ self.u)
        self.u, self.lam, self.d_hist, self.state = u, lam, state[2], state

    # ------------------------------------------------------------------ one load step
    def advance(self, index, start, target):
        """Take load step ``index`` from c . u = start to target; return (iterations, substeps, arc substeps)."""
        iters, subs, arcs = 0, 0, 0
        self.across = np.inf
        self.direction = 1.0 if target >= start else -1.0
        at, ds = start, target - start
        smallest = abs(target - start) / 2 ** MAX_STEP_HALVINGS
        while at != target:
            trial = target if abs(ds) >= abs(target - at) else at + ds
            solved = self.newton(self.c, 0.0, trial, False)
            if solved is not None and not self.passes_over(solved, smallest=abs(trial - at) < 2 * smallest):
                self.accept(solved)
                iters, subs, at = iters + solved[3], subs + 1, trial
                ds *= 2.0
                continue
            ds /= 2.0
            if abs(ds) >= smallest:
                continue
            loose = self.loose
            # reopening faces that lie inside the closing band: no damage grows, but plain Newton cycles
            # in the rest of the step, or, when damage would grow there, in the largest halved part where none does
            trial = target
            solved = self.newton_at_fixed_damage(trial)
            while solved is None and abs(trial - at) / 2 >= smallest:
                trial = at + (trial - at) / 2
                solved = self.newton_at_fixed_damage(trial)
            if solved is not None:
                self.accept(solved)
                iters, subs, at, ds = iters + solved[3], subs + 1, trial, target - trial
                continue
            more = self._dissipation_control(index, target, arcs, loose, smallest)
            iters, arcs = iters + more[0], more[1]
            at = float(self.c @ self.u)
            ds = target - at
        return iters, subs, arcs

    def _dissipation_control(self, index, target, arcs, loose, smallest):
        """A snap-back of the controlled displacement itself: dissipation-based arc length until the damage grows with
        the control displacement again, or until no point is left on its damage surface (those that softened have
        separated; the response is elastic up to the next onset and nothing dissipates). The displacement control then
        takes over again. Returns (iterations, arc substeps so far).

        The constraint (P0 f . u - P f . u0) / 2 = tau also holds near the origin, where the interface has only
        unloaded: a substep counts only if its damage releases the energy asked for (at least a tenth, the
        constraint being exact for secant unloading and vanishing increments). A substep that passes the target is
        not taken either, since going back to the target from there would be an unloading of a state more damaged
        than the path's. loose: the smallest increment of the control displacement already set a part loose."""
        iters, tau = 0, FIRST_ARC * self.point_energy
        tau_min, tau_max = 1e-6 * self.point_energy, 10.0 * self.point_energy
        while True:
            if arcs >= MAX_ARC_LENGTH_SUBSTEPS:
                raise CohesiveConvergenceError(
                    f"load step {index} (control_displacement {float(target)!r} m) did not reach its control value "
                    f"in {MAX_ARC_LENGTH_SUBSTEPS} dissipation-controlled substeps", index)
            softening = self.next_to_soften()
            solved = self.newton(0.5 * self.lam * self.f, -0.5 * (self.f @ self.u), tau, True, softening)
            if (solved is None or softening is not None and self.passes_over(solved, softening) or self.released(solved[2])[0] < RELEASED_FRACTION * tau
                    or self.direction * (self.c @ solved[0] - target) > 0):
                tau /= 2.0
                if tau >= tau_min:
                    continue
                solved = self.let_go()
                if solved is not None:
                    self.accept(solved)
                    return iters + solved[3], arcs + 1
                # a part came loose here or at the smallest increment of the control displacement, or it was loose, or
                # rested on the other one, before this step
                loose = loose or self.loose or self.leaves_a_loose_part(self.state, contact=False)
                if not loose:
                    at = self.c @ self.u
                    self.newton(self.c, 0.0, at + np.clip(target - at, -smallest, smallest), False)
                    loose = self.loose
                if loose:
                    error = CohesiveConvergenceError(
                        f"load step {index} (control_displacement {float(target)!r} m) separates a part of the body "
                        "that no support holds: its position is undetermined from there on", index)
                    error.separated = True
                    raise error
                holds = float(self.weight[self.d_hist < 1.0].sum() / self.weight.sum())
                raise CohesiveConvergenceError(
                    f"load step {index} (control_displacement {float(target)!r} m) did not converge under "
                    f"displacement or dissipation control. In the last state that did, {100 * holds:.3g} % of the interface "
                    "still holds: see whether it comes apart in this step", index)
            ahead = self.direction * (self.c @ (solved[0] - self.u)) > 0
            again = ahead and not self.goes_back(solved[2], solved[2][2] > self.d_hist)
            self.accept(solved)
            iters, arcs, loose = iters + solved[3], arcs + 1, False
            tau = min(1.5 * tau, tau_max)
            if again or self.below_surface().min() > ON_SURFACE:
                return iters, arcs

    def strain_energy(self):
        """Energy of the body and of the elastic interface at the current state."""
        return self.stored(self.u, self.state)

    def stored(self, u, state):
        """``strain_energy`` of another state."""
        sep, d, k = state[0], state[2], self.params[0]
        potential = closing(sep[:, -1], CONTACT_BAND * self.params[1])[2]
        surface = 0.5 * (1 - d) * k * np.sum(sep * sep, axis=1) + d * k * potential
        return float(0.5 * u @ (self.k @ u) + np.sum(self.weight * surface))
