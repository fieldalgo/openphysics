# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Crack cases of the phase-field fracture validation (not a test module): the opening bar (G2b), the surfing
strip (G3), the edge-cracked plate against galerkin.fracture's J-integral (G4) and single-edge-notched shear (G6).
tests/galerkin/test_phase_field_fracture2d_cracks.py runs the CI-sized cases; studies/phase_field_fracture2d_gates.py
runs the registered ones by hand.
"""
import numpy as np

from galerkin.elasticity import solve_elasticity
from galerkin.fracture import crack_tip_integrals
from galerkin.mesh import Mesh
from galerkin.phase_field_fracture2d import solve_phase_field_fracture_2d
from phase_field_meshes import C_W, E, GC, NU, crack_tip_x, graded, nodes_on, tensor_mesh

E_PRIME = E / (1 - NU ** 2)
MU = E / (2 * (1 + NU))
KAPPA = 3 - 4 * NU


#: the scheme and damage tolerance the documented gates were run with (the defaults before over-relaxation)
GATE_SCHEME = dict(staggered_scheme="alternate", damage_tolerance=1e-4)


def _solve(mesh, ell, **kw):
    base = dict(youngs_modulus=E, poisson_ratio=NU, plane="strain", critical_energy_release_rate=GC,
                length_scale=ell, **GATE_SCHEME)
    base.update(kw)
    return solve_phase_field_fracture_2d(mesh, **base)


class Path:
    """Load steps of a non-proportional path, one solve per step, chained through the damage (irreversible:
    each step starts from the previous damage, which then only grows). Keeps the energies and the external work
    (trapezoidal rule over the steps, from the zero-load state with the initial crack)."""

    def __init__(self, mesh, ell, held_damage, **kw):
        self.mesh, self.ell, self.held, self.kw = mesh, ell, held_damage, kw
        # the zero-load start: node 0 held, and a far node in y so the rotation is held too (the support check)
        far = int(np.argmax(np.hypot(*(mesh.nodes - mesh.nodes[0]).T)))
        start = _solve(mesh, ell, prescribed_displacement={(0, 0): 0.0, (0, 1): 0.0, (far, 1): 0.0},
                       load_factors=[0.0], prescribed_damage=held_damage, **kw)
        self.damage = start.damage.copy()
        self.u = np.zeros((len(mesh.nodes), 2))
        self.force = np.zeros((len(mesh.nodes), 2))
        self.fracture0 = float(start.fracture_energy_per_depth[-1])
        self.work, self.history = 0.0, []

    def step(self, prescribed, **extra):
        r = _solve(self.mesh, self.ell, prescribed_displacement=prescribed, load_factors=[1.0],
                   prescribed_damage=self.held, initial_damage=self.damage, **self.kw, **extra)
        force = r.reaction_force_per_depth_history[-1]
        self.work += 0.5 * float(np.sum((force + self.force) * (r.displacement - self.u)))
        self.u, self.force, self.damage = r.displacement.copy(), force.copy(), r.damage.copy()
        entry = dict(elastic=float(r.strain_energy_per_depth[-1]), fracture=float(r.fracture_energy_per_depth[-1]),
                     work=self.work, damage=self.damage, force=force, iterations=int(r.staggered_iterations[-1]),
                     damage_change=float(r.staggered_damage_change[-1]))
        self.history.append(entry)
        return entry

    def balance(self, entry):
        return abs(entry["elastic"] + entry["fracture"] - self.fracture0 - entry["work"]) / max(entry["work"], 1e-300)


# ------------------------------------------------------------------------------------------------ G2b
G2B_ELL = 1e-3


def g2b_run(model, cells, residual_stiffness=1e-6):
    """The bar 8 l x 20 l pulled apart from a d = 1 seed line at cell c = l / cells: the excess Gc_eff / Gc - 1 and
    the last reaction over the peak."""
    ell = G2B_ELL
    mesh = tensor_mesh(np.linspace(0, 8 * ell, 8 * cells + 1), np.linspace(-10 * ell, 10 * ell, 20 * cells + 1))
    seed = nodes_on(mesh, 1, 0.0, scale=ell)
    ec = np.sqrt(3 * GC / (8 * E * ell))
    corner = int(np.argmin(np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1] + 10 * ell)))
    r = _solve(mesh, ell, model=model, prescribed_displacement={("bottom", 1): 0.0, (corner, 0): 0.0,
                                                                ("top", 1): 20 * ec * 20 * ell},
               load_factors=list(np.linspace(0, 1, 201)[1:]), prescribed_damage={int(n): 1.0 for n in seed},
               residual_stiffness=residual_stiffness)
    reaction = np.array([h[mesh.boundary["top"], 1].sum() for h in r.reaction_force_per_depth_history])
    return dict(excess=r.fracture_energy_per_depth[-1] / (8 * ell) / GC - 1,
                reaction_ratio=abs(reaction[-1]) / np.abs(reaction).max())


# ------------------------------------------------------------------------------------------------ G3
def williams_mode_one(points, center, k_one):
    """Mode I near-tip displacement (plane strain) of a crack along -x ending at center."""
    rel = points - center
    r, theta = np.hypot(rel[:, 0], rel[:, 1]), np.arctan2(rel[:, 1], rel[:, 0])
    factor = k_one / (2 * MU) * np.sqrt(r / (2 * np.pi)) * (KAPPA - np.cos(theta))
    return np.column_stack([factor * np.cos(theta / 2), factor * np.sin(theta / 2)])


def surfing_case(ell, steps, model):
    c = ell / 4
    xs = np.arange(0.0, 4.0 + c / 2, c)
    ys = graded(-0.5, 0.5, -6 * ell, 6 * ell + c, c, 0.05)
    mesh = tensor_mesh(xs, ys)
    crack = np.concatenate([nodes_on(mesh, 1, 0.0, hi=1.0, scale=ell), nodes_on(mesh, 1, c, hi=1.0, scale=ell)])
    return mesh, c, crack


def run_surfing(ell, steps, model, toughness):
    mesh, c, crack = surfing_case(ell, steps, model)
    boundary = np.unique(np.concatenate([mesh.boundary[t] for t in ("left", "right", "bottom", "top")]))
    k_one = np.sqrt(E_PRIME * GC * toughness)
    path = Path(mesh, ell, {int(n): 1.0 for n in crack}, model=model)
    times = np.linspace(0, 2, steps + 1)[1:]
    tips, balance = [], []
    for t in times:
        u = williams_mode_one(mesh.nodes[boundary], np.array([1.0 + t, c / 2]), k_one)
        entry = path.step({(int(n), comp): float(u[i, comp]) for i, n in enumerate(boundary) for comp in (0, 1)})
        tips.append(crack_tip_x(mesh, entry["damage"], (0.0, c), scale=ell))
        balance.append(path.balance(entry))
    fracture = np.array([h["fracture"] for h in path.history])
    damaged = path.damage >= 0.95
    off = float(np.abs(mesh.nodes[damaged, 1] - c / 2).max())
    return dict(times=times, tips=np.array(tips), fracture=fracture, balance=np.array(balance), off_line=off)


# ------------------------------------------------------------------------------------------------ G4
PLATE_A = 0.3
DELTA = 1e-9


def plate_grid(ell):
    c = ell / 4
    xs = graded(0.0, 1.0, 0.0, 1.0, c, c)
    ys = graded(-1.0, 1.0, -6 * ell, 6 * ell + c, c, 0.05)
    return xs, ys, c


def notched_reference(ell):
    """The same plate with a sharp notch on y = c/2 (faces DELTA apart, sharing the tip) for crack_tip_integrals."""
    xs, ys, c = plate_grid(ell)
    ys = np.sort(np.append(ys, c / 2))
    mesh = tensor_mesh(xs, ys)
    p = mesh.nodes.copy()
    line = nodes_on(mesh, 1, c / 2, hi=PLATE_A - c / 2, scale=ell)
    tri = mesh.triangles.copy()
    upper = p[tri].mean(axis=1)[:, 1] > c / 2
    copies = {int(n): len(p) + k for k, n in enumerate(line)}
    p = np.vstack([p, p[line] + [0.0, DELTA]])
    for t in np.flatnonzero(upper):
        tri[t] = [copies.get(int(n), int(n)) for n in tri[t]]
    boundary = {k: v for k, v in mesh.boundary.items()}
    edges = {k: v for k, v in mesh.boundary_edges.items()}
    tip = int(nodes_on(mesh, 1, c / 2, lo=PLATE_A, hi=PLATE_A, scale=ell)[0])
    return Mesh(p, tri, boundary, edges), tip


def griffith_displacement(ell, toughness, unit=1e-4):
    mesh, tip = notched_reference(ell)
    supports = {("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 1): unit}
    result = solve_elasticity(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", prescribed_displacement=supports)
    j = crack_tip_integrals(result, mesh, position=tuple(mesh.nodes[tip]), crack_direction=(1.0, 0.0),
                            youngs_modulus=E, poisson_ratio=NU, plane="strain",
                            integration_annulus_radii=[(0.05, 0.15)]).j_integral[0]
    return unit * np.sqrt(GC * toughness / j), j


def plate_case(ell):
    xs, ys, c = plate_grid(ell)
    mesh = tensor_mesh(xs, ys)
    crack = np.concatenate([nodes_on(mesh, 1, 0.0, hi=PLATE_A, scale=ell), nodes_on(mesh, 1, c, hi=PLATE_A, scale=ell)])
    return mesh, c, {int(n): 1.0 for n in crack}


def plate_advance(ell, model, split, displacement, mesh=None):
    """Crack-tip advance (in l) of the edge-cracked plate loaded in one step from zero to `displacement`."""
    if mesh is None:
        mesh, c, held = plate_case(ell)
    else:
        mesh, c, held = mesh
    r = _solve(mesh, ell, model=model, split=split, prescribed_displacement={
        ("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 1): displacement}, load_factors=[1.0], prescribed_damage=held,
        staggered_iteration_limit=20000)
    return (crack_tip_x(mesh, r.damage, (0.0, c), scale=ell) - PLATE_A) / ell, int(r.staggered_iterations[-1])


def initiation(ell, model, split, u_c, probes=None):
    """The load factor (of u_c) at which the crack tip first advances 2 l, bracketed in steps of 0.1 then 0.02 and
    bisected to 1e-3; the energy balance of the steps below it. probes, a list, gets (factor, staggered iterations,
    last damage change, advanced) of every solve."""
    xs, ys, c = plate_grid(ell)
    mesh = tensor_mesh(xs, ys)
    crack = np.concatenate([nodes_on(mesh, 1, 0.0, hi=PLATE_A, scale=ell), nodes_on(mesh, 1, c, hi=PLATE_A, scale=ell)])
    held = {int(n): 1.0 for n in crack}
    # near the critical load alternate minimisation slows down: the probes take a larger iteration limit
    path = Path(mesh, ell, held, model=model, split=split, staggered_iteration_limit=20000)

    def load(s):
        return {("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 1): s * u_c}

    def grown(entry):
        return crack_tip_x(mesh, entry["damage"], (0.0, c), scale=ell) >= PLATE_A + 2 * ell

    low, high, balance = 0.0, None, []
    for s in list(np.arange(0.1, 0.81, 0.1)) + list(np.arange(0.82, 1.6, 0.02)):
        saved = (path.damage.copy(), path.u.copy(), path.force.copy(), path.work, len(path.history))
        entry = path.step(load(s))
        if probes is not None:
            probes.append((float(s), entry["iterations"], entry["damage_change"], bool(grown(entry))))
        if grown(entry):
            high = s
            path.damage, path.u, path.force, path.work = saved[:4]
            del path.history[saved[4]:]
            break
        low = s
        balance.append(path.balance(entry))
    assert high is not None, "no initiation up to 1.6 U_c"
    while (high - low) > 1e-3 * high:
        mid = (low + high) / 2
        saved = (path.damage.copy(), path.u.copy(), path.force.copy(), path.work, len(path.history))
        entry = path.step(load(mid))
        if probes is not None:
            probes.append((float(mid), entry["iterations"], entry["damage_change"], bool(grown(entry))))
        if grown(entry):
            high = mid
            path.damage, path.u, path.force, path.work = saved[:4]
            del path.history[saved[4]:]
        else:
            low = mid
            balance.append(path.balance(entry))
    return high, np.array(balance)


# ------------------------------------------------------------------------------------------------ G6
MM = 1e-3


def sens_mesh(ell):
    """1 x 1 mm, cells c = l/4 for y <= 0.55 mm (all x), graded above; node lines at x = 0.5 mm and y = 0.5 mm."""
    c = ell / 4
    n = int(np.floor(0.5 * MM / c))
    xs = graded(0.0, MM, 0.5 * MM - n * c, 0.5 * MM + n * c, c, c)
    ys = graded(0.0, MM, 0.5 * MM - n * c, 0.5 * MM + int(np.ceil(0.05 * MM / c)) * c, c, 0.05 * MM)
    mesh = tensor_mesh(xs, ys)
    notch = np.concatenate([nodes_on(mesh, 1, 0.5 * MM, hi=0.5 * MM, scale=ell),
                            nodes_on(mesh, 1, 0.5 * MM + c, hi=0.5 * MM, scale=ell)])
    return mesh, c, notch


def run_sens(ell, *, steps=2000, total=0.02 * MM, model="AT2", split="spectral", chunk=50, every=None):
    """The registered path in chunks of load factors per solve (warm-started within a chunk; each chunk starts
    from the previous damage). External work by the trapezoidal rule over all steps."""
    mesh, c, notch = sens_mesh(ell)
    held = {int(n): 1.0 for n in notch}
    top = mesh.boundary["top"]
    supports = {("bottom", 0): 0.0, ("bottom", 1): 0.0, ("top", 0): total, ("top", 1): 0.0}
    start = _solve(mesh, ell, model=model, split=split, prescribed_displacement=supports, load_factors=[0.0],
                   prescribed_damage=held)
    damage, u_prev, f_prev, work = start.damage.copy(), np.zeros((len(mesh.nodes), 2)), np.zeros((len(mesh.nodes), 2)), 0.0
    fracture0 = float(start.fracture_energy_per_depth[-1])
    loads, forces, record = [], [], []
    factors = np.arange(1, steps + 1) / steps
    for first in range(0, steps, chunk):
        part = factors[first:first + chunk]
        r = _solve(mesh, ell, model=model, split=split, prescribed_displacement=supports, load_factors=list(part),
                   prescribed_damage=held, initial_damage=damage)
        for k, s in enumerate(part):
            u, f = r.displacement_history[k], r.reaction_force_per_depth_history[k]
            work += 0.5 * float(np.sum((f + f_prev) * (u - u_prev)))
            u_prev, f_prev = u, f
            loads.append(s * total)
            forces.append(float(f[top, 0].sum()))
            entry = dict(elastic=float(r.strain_energy_per_depth[k]), fracture=float(r.fracture_energy_per_depth[k]),
                         work=work, iterations=int(r.staggered_iterations[k]), damage=r.damage_history[k],
                         force=forces[-1], ux=loads[-1], balance=None)
            entry["balance"] = abs(entry["elastic"] + entry["fracture"] - fracture0 - work) / max(work, 1e-300)
            record.append({key: v for key, v in entry.items() if key != "damage"})
            if every is not None:
                every(first + k + 1, entry, mesh)
        damage = r.damage.copy()
    return mesh, c, damage, np.array(loads), np.array(forces), record


def sens_path(mesh, damage):
    """The crack below the notch: nodes with d >= 0.95 and y < 0.5 mm; kink angle (degrees from +x) of those
    within 0.1 mm of the tip, the x range where it reaches y <= 0.02 mm, and y(x) on 0.5 to 0.9 mm."""
    p = mesh.nodes
    crack = (damage >= 0.95) & (p[:, 1] < 0.5 * MM - 1e-9 * MM)
    rel = p[crack] - [0.5 * MM, 0.5 * MM]
    near = np.hypot(rel[:, 0], rel[:, 1]) <= 0.1 * MM
    angle = float(np.degrees(np.arctan2(rel[near, 1].mean(), rel[near, 0].mean()))) if near.any() else np.nan
    bottom = crack & (p[:, 1] <= 0.02 * MM)
    exit_x = (float(p[bottom, 0].min()), float(p[bottom, 0].max())) if bottom.any() else (np.nan, np.nan)
    xs = np.linspace(0.5 * MM, 0.9 * MM, 9)
    ys = []
    for x in xs:
        column = crack & (np.abs(p[:, 0] - x) <= 1e-2 * MM)
        ys.append(float(p[column, 1].mean()) if column.any() else np.nan)
    return angle, exit_x, xs, np.array(ys)
