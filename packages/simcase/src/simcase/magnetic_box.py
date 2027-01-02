# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Internal module, consistent units: ``W-MAGNETIC-BOX``, a domain too small for the magnetic field around its sources.

A run of ``em.magnetostatics2d`` or ``em.eddy_current_axisymmetric`` stands for a field in open space only when its
domain reaches far enough. The outer sides are flux walls (A = 0, no normal B) or natural (no tangential H). For
linear materials the two bracket open space: flux walls make the energy too low, natural sides too high (a potential
held on more of the boundary lowers the energy). Open space lies a share S of the way from one to the other.

The check solves again on the same mesh with the other condition on the outer sides (both conditions when the
document mixes them), and once more with both conditions in a box shrunk inside the same mesh: each side moves
``SHRINK`` of its distance to the parts inward. With S taken the same in both boxes, the two give it:
``S = (q_walls - q_walls_shrunk) / (gap_shrunk - gap)``, ``gap = q_natural - q_walls``. That is exact for a far field
of one multipole in boxes of one shape (S = 1/2 for a planar multipole in a circle, 2/3 for a dipole in a sphere, 1 for
a long coil in a tight radius, whose natural outer radius is right). The run is then ``|q_run - q_open| / |q_open|``
off, ``q_open = q_walls + S gap``, and the check warns above ``LIMIT``.

The box: every domain side but the axis. A part (a conductor, a coil, a magnetic or a conducting region) that touches
a side along a mesh edge takes that side out of the check: it is a symmetry plane or part of the device, and keeps its
condition. The outer radius of a body of revolution is never a symmetry plane and always stays in. A document cannot
say that an untouched side is a symmetry plane (a natural side is written by leaving it out, a zero-potential one like
a box wall), so the message names the sides it took.

Judged are the quantities the bracket holds for: the energy, the flux linkage of a conductor that alone carries a
current, and a coil's own inductance (at 0 Hz; above it the same estimate is used, without a theorem). Mutual
linkages, the linkages of a planar component (they depend on where A is 0), fields at a point and losses are not
judged. A planar net current has no open-space energy (it grows with the logarithm of the domain): nothing is judged
there. What was judged, and why anything was not, is the summary's ``domain_check``. The run's own answer is never
changed.
"""

from __future__ import annotations

import copy

import numpy as np

CODE = "W-MAGNETIC-BOX"
#: the largest difference from the open-space estimate that passes without a warning, relative
LIMIT = 0.02
#: how far each side of the shrunk box moves inward, as a share of its distance to the parts
SHRINK = 0.25
#: the share taken when the shrunk box cannot tell it (planar, axisymmetric): the images of a far multipole
SHARE = {False: 0.5, True: 2.0 / 3.0}
#: how the error falls with the size of the box (dipole far field): (planar, axisymmetric)
ORDER = {False: 2.0, True: 3.0}
#: the error the size advice aims at
AIM = 0.005
_TAG = "__magnetic_box_check__"
_SIDE = {"left": (0, 1), "right": (0, -1), "bottom": (1, 1), "top": (1, -1)}


# ----------------------------------------------------------------------------- the box

def exterior_edges(triangles) -> np.ndarray:
    """``(E, 3)``: the node pairs (sorted) of the edges that one triangle holds, and that triangle."""
    t = np.asarray(triangles, dtype=np.int64)
    pairs = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
    owner = np.tile(np.arange(len(t)), 3)
    keys = pairs[:, 0] * (int(pairs.max()) + 1) + pairs[:, 1]
    _u, first, count = np.unique(keys, return_index=True, return_counts=True)
    once = first[count == 1]
    return np.column_stack([pairs[once], owner[once]])


def box_sides(mesh, active, axisymmetric):
    """``({side: (E, 2) edges}, touched sides)``. ``active`` is a boolean per triangle: a conductor, a coil, a magnetic
    or a conducting part. The sides are those of the rectangle the nodes span; ``left`` at r = 0 is the axis."""
    nodes = np.asarray(mesh.nodes, dtype=float)
    edges = exterior_edges(mesh.triangles)
    lo, hi = nodes.min(axis=0), nodes.max(axis=0)
    tol = 1e-9 * float(np.max(hi - lo))
    a, b = nodes[edges[:, 0]], nodes[edges[:, 1]]
    lines = {"left": (0, lo[0]), "right": (0, hi[0]), "bottom": (1, lo[1]), "top": (1, hi[1])}
    sides, touched = {}, set()
    for side, (k, at) in lines.items():
        on = (np.abs(a[:, k] - at) <= tol) & (np.abs(b[:, k] - at) <= tol)
        if side == "left" and axisymmetric and abs(lo[0]) <= tol:
            continue
        # the outer radius of a body of revolution is never a symmetry plane: a part on it does not take it out
        if np.any(on & active[edges[:, 2]]) and not (axisymmetric and side == "right"):
            touched.add(side)
        elif np.any(on):
            sides[side] = edges[on, :2]
    return sides, touched


def _keys(edges, size) -> np.ndarray:
    e = np.sort(np.asarray(edges, dtype=np.int64).reshape(-1, 2), axis=1)
    return e[:, 0] * size + e[:, 1]


def plan(mesh, prescribed, active, axisymmetric, currents):
    """What the check solves, as a dict. ``{"why": reason}`` when it does not apply; ``{"net": total}`` for a planar net
    current; else ``{"written": "walls" | "natural" | "mixed", "sides", "touched", "value", "box", "kept"}``: the box
    edges, the edges the document holds outside the box (at ``value``), and which condition the run already is.

    ``prescribed`` is ``{tag: constant}`` as written (the run's own flux walls), ``currents`` the total currents (or
    turns: only their signs and sum are read)."""
    if not currents or not any(i != 0 for i in currents):
        return {"why": "no conductor carries a current"}
    values = {float(v) for v in prescribed.values()}
    if len(values) > 1:
        return {"why": "the outer boundaries hold different potentials, which drive a flux of their own"}
    value = values.pop() if values else 0.0
    if axisymmetric and value != 0.0:
        return {"why": "a potential other than 0 Wb/m on the outer boundary drives a flux of its own"}
    if not axisymmetric:
        total = float(np.sum(currents))
        if abs(total) > 1e-12 * float(np.sum(np.abs(currents))):
            return {"net": total}
    sides, touched = box_sides(mesh, active, axisymmetric)
    if not sides:
        return {"why": "a part touches every side of the domain, so no side is left to judge"}
    size = len(mesh.nodes) + 1
    box = np.concatenate(list(sides.values()))
    box_keys = set(_keys(box, size).tolist())
    held = {}
    for tag in prescribed:
        edges = np.sort(np.asarray(mesh.boundary_edges[tag], dtype=np.int64).reshape(-1, 2), axis=1)
        held.update(zip(_keys(edges, size).tolist(), edges))
    on_box = box_keys & set(held)
    written = "walls" if on_box == box_keys else "natural" if not on_box else "mixed"
    kept = np.array([e for k, e in held.items() if k not in box_keys], dtype=np.int64).reshape(-1, 2)
    return {"written": written, "sides": sorted(sides), "touched": sorted(touched), "value": value, "box": box,
            "kept": kept}


def with_tag(mesh, edges):
    """A shallow copy of ``mesh`` whose boundary edges also hold ``edges`` under the check's own tag."""
    other = copy.copy(mesh)
    other.boundary_edges = {**mesh.boundary_edges, _TAG: np.asarray(edges, dtype=np.int64).reshape(-1, 2)}
    return other


def shrunk(mesh, active, found):
    """``(mesh, box edges, kept edges)`` of the box shrunk inside ``mesh``: each box side moves ``SHRINK`` of its
    distance to the nearest node of a part inward; the triangles whose centroid is inside stay, and every part. ``None``
    when a side cannot move (a part reaches it at a node)."""
    from galerkin.mesh import Mesh
    nodes = np.asarray(mesh.nodes, dtype=float)
    tri = np.asarray(mesh.triangles, dtype=np.int64)
    parts = nodes[np.unique(tri[active])]
    lo, hi = nodes.min(axis=0), nodes.max(axis=0)
    plo, phi = parts.min(axis=0), parts.max(axis=0)
    inner_lo, inner_hi = lo - 1.0, hi + 1.0
    for side in found["sides"]:
        k, sign = _SIDE[side]
        gap = (plo[k] - lo[k]) if sign > 0 else (hi[k] - phi[k])
        if not gap > 0:
            return None
        if sign > 0:
            inner_lo[k] = lo[k] + SHRINK * gap
        else:
            inner_hi[k] = hi[k] - SHRINK * gap
    centres = nodes[tri].mean(axis=1)
    keep = np.all((centres >= inner_lo) & (centres <= inner_hi), axis=1) | active
    used = np.unique(tri[keep])
    number = -np.ones(len(nodes), dtype=np.int64)
    number[used] = np.arange(len(used))
    inner = Mesh(nodes[used], number[tri[keep]], {}, {}, np.asarray(mesh.regions)[keep], list(mesh.region_names))
    size = len(nodes) + 1
    outside = set(_keys(exterior_edges(tri)[:, :2], size).tolist()) - set(_keys(found["box"], size).tolist())
    kept = set(_keys(found["kept"], size).tolist())
    box, held = [], []
    for e in exterior_edges(inner.triangles)[:, :2]:
        key = int(_keys(used[e], size)[0])
        if key in kept:
            held.append(e)
        elif key not in outside:                                # a cut edge, or a box edge the shrink left
            box.append(e)
    if not box:
        return None
    return inner, np.array(box, dtype=np.int64).reshape(-1, 2), np.array(held, dtype=np.int64).reshape(-1, 2)


def share(walls, natural, walls_shrunk, natural_shrunk, axisymmetric):
    """S per value, from the box and the shrunk box; ``SHARE`` where the two gaps do not tell it, clipped to [0, 1]."""
    walls, natural = np.asarray(walls, dtype=float), np.asarray(natural, dtype=float)
    if walls_shrunk is None:
        return np.full(walls.shape, SHARE[axisymmetric])
    walls_shrunk = np.asarray(walls_shrunk, dtype=float)
    gap, gap_shrunk = natural - walls, np.asarray(natural_shrunk, dtype=float) - walls_shrunk
    grows = gap_shrunk - gap
    told = np.abs(grows) > 1e-9 * np.maximum(np.abs(natural), np.abs(walls))
    s = np.where(told, (walls - walls_shrunk) / np.where(told, grows, 1.0), SHARE[axisymmetric])
    return np.clip(s, 0.0, 1.0)


def off(run, walls, natural, s):
    """``(relative difference of each value of the run from the open-space estimate, the estimate)``."""
    walls, natural, run = (np.asarray(v, dtype=float) for v in (walls, natural, run))
    guess = walls + np.asarray(s, dtype=float) * (natural - walls)
    scale = np.abs(guess)
    return np.where(scale > 0, np.abs(run - guess) / np.where(scale > 0, scale, 1.0), 0.0), guess


def times_larger(part, axisymmetric) -> float:
    """How many times larger the box about should be for an error ``part`` to reach ``AIM``."""
    return float((part / AIM) ** (1.0 / ORDER[axisymmetric]))


# ----------------------------------------------------------------------------- the two kinds

def _active(mesh, regions):
    """A boolean per triangle: in one of ``regions``."""
    names = list(mesh.region_names)
    ids = [names.index(r) for r in regions if r in names]
    return np.isin(np.asarray(mesh.regions), ids)


def _magnetic(mu):
    """The regions whose relative permeability differs from the background's."""
    if not isinstance(mu, dict):
        return set()
    around = float(mu.get("background", 1.0))
    return {r for r, v in mu.items() if r != "background" and float(v) != around}


def _static(arguments, axisymmetric, value, carrying=()):
    """``solve(mesh, box, kept, condition) -> [energy, linkages...]`` of galerkin's magnetostatics with
    ``arguments``: the box at flux walls (``"walls"``) or natural, the kept edges at ``value``."""
    from galerkin.magnetostatics import solve_magnetostatics

    def solve(mesh, box, kept, condition):
        held = np.concatenate([box, kept]) if condition == "walls" else kept
        reference = None
        if not len(held) and not axisymmetric:
            reference = {int(box[0, 0]): value}                  # currents add up to zero: one node fixes A
        solved = solve_magnetostatics(with_tag(mesh, held) if len(held) else mesh, **{
            **arguments, "prescribed_magnetic_vector_potential": {_TAG: value} if len(held) else None,
            "reference_magnetic_vector_potential": reference})
        energy = solved.magnetic_energy if axisymmetric else solved.magnetic_energy_per_depth
        linkage = (solved.flux_linkage if axisymmetric else solved.flux_linkage_per_depth) or {}
        return [float(energy)] + [float(linkage[c]) for c in carrying]
    return solve


def _four(found, mesh, active, solve, run):
    """``(values, solves)``: the values with the box at flux walls and natural, in the box and in the shrunk box
    (``None`` there when it cannot shrink); the run stands for the condition it was written with."""
    values, solves = {}, 0
    for condition in ("walls", "natural"):
        if found["written"] == condition:
            values[condition] = run
        else:
            values[condition] = solve(mesh, found["box"], found["kept"], condition)
            solves += 1
    inner = shrunk(mesh, active, found)
    values["walls_shrunk"] = values["natural_shrunk"] = None
    if inner is not None:
        small, box, kept = inner
        for condition in ("walls", "natural"):
            values[condition + "_shrunk"] = solve(small, box, kept, condition)
            solves += 1
    return values, solves


_MUTUAL = "another conductor carries a current: a mutual flux linkage has no bracket, and is not judged"
_GAUGE = "on a planar component it depends on where A is 0, and is not judged"
_FIELD = "a field at a point has no bracket between the two conditions, and is not judged"
_NO_OPEN = ("no open-space value: the energy of a net current grows with the logarithm of the domain; this is the energy "
            "with the return current along the flux walls of this domain")


def measure_magnetostatics(doc, mesh, arguments, run_energy, run_linkage):
    """The check of an ``em.magnetostatics2d`` run (``_entry`` of ``check``). Judged: the energy and, on a body of
    revolution, the flux linkage of a conductor that is the only one carrying a current."""
    from .em_axisymmetric import entry
    _name, p, _path = entry(doc)
    axisymmetric = arguments["coordinate_system"] == "axisymmetric"
    conductors = arguments["conductors"] or {}
    energy_key = "magnetic_energy" if axisymmetric else "magnetic_energy_per_depth"
    linkage_key = "flux_linkage" if axisymmetric else "flux_linkage_per_depth"
    carrying = [c for c, (_r, amps) in conductors.items() if amps != 0]
    not_judged = {"maximum_magnetic_flux_density": _FIELD}
    for c in conductors:
        if not axisymmetric:
            not_judged[f"{linkage_key}.{c}"] = _GAUGE
        elif carrying != [c]:
            not_judged[f"{linkage_key}.{c}"] = _MUTUAL
    parts = {region for region, _i in conductors.values()} | _magnetic(arguments["relative_permeability"])
    prescribed = {tag: float(v) for tag, v in (p.get("prescribed_magnetic_vector_potential") or {}).items()}
    active = _active(mesh, parts)
    found = plan(mesh, prescribed, active, axisymmetric, [amps for _r, amps in conductors.values()])
    if "net" in found:
        not_judged[energy_key] = _NO_OPEN
    if "written" not in found:
        return {"plan": found, "not_judged": not_judged, "axisymmetric": axisymmetric}
    own = carrying if axisymmetric and len(carrying) == 1 else []
    keys = [energy_key] + [f"{linkage_key}.{c}" for c in own]
    names = ["the magnetic energy" + ("" if axisymmetric else " per metre of depth")] + \
            [f"the flux linkage of {c!r}" for c in own]
    units = ["J" if axisymmetric else "J/m"] + ["Wb"] * len(own)
    solve = _static(arguments, axisymmetric, found["value"], own)
    run = [float(run_energy)] + [float(run_linkage[c]) for c in own]
    values, solves = _four(found, mesh, active, solve, run)
    s = share(values["walls"], values["natural"], values["walls_shrunk"], values["natural_shrunk"], axisymmetric)
    return _result(found, keys, names, units, run, values, s, solves, axisymmetric, not_judged)


def measure_eddy(doc, mesh, arguments, run_inductance):
    """The check of an ``em.eddy_current_axisymmetric`` run: each coil's own inductance at each frequency. The other
    condition is solved at every frequency; S of each coil comes from its static field alone (no eddy current)."""
    from galerkin.eddy_current_axisymmetric import coil_impedance_matrix
    coils = arguments["coils"]
    sigma = arguments["electrical_conductivity"]
    mu = arguments["relative_permeability"]
    not_judged = {"resistance": "the loss has no bracket between the two conditions, and is not judged"}
    if len(coils) > 1:
        not_judged["inductance[f][i][j], i != j"] = "a mutual inductance has no bracket, and is not judged"
    parts = {region for region, _n in coils.values()} | {r for r, v in sigma.items() if float(v) > 0} | _magnetic(mu)
    prescribed = dict(arguments["prescribed_magnetic_vector_potential"] or {})
    active = _active(mesh, parts)
    found = plan(mesh, prescribed, active, True, [float(n) for _r, n in coils.values()])
    if "written" not in found:
        return {"plan": found, "not_judged": not_judged, "axisymmetric": True}
    frequency = np.atleast_1d(np.asarray(arguments["frequency"], dtype=float))
    names = [f"the inductance of {c!r} at {f:g} Hz" for f in frequency for c in coils]
    keys = [f"inductance[{k}][{i}][{i}]" for k in range(len(frequency)) for i in range(len(coils))]
    run = np.diagonal(np.asarray(run_inductance), axis1=1, axis2=2).ravel().tolist()
    values, solves = {}, 0
    for condition in ("walls", "natural"):
        if found["written"] == condition:
            values[condition] = run
            continue
        held = np.concatenate([found["box"], found["kept"]]) if condition == "walls" else found["kept"]
        matrix = coil_impedance_matrix(with_tag(mesh, held) if len(held) else mesh, **{
            **arguments, "prescribed_magnetic_vector_potential": {_TAG: 0.0} if len(held) else None})
        values[condition] = np.diagonal(np.asarray(matrix.inductance), axis1=1, axis2=2).ravel().tolist()
        solves += 1
    per_coil = []
    for coil, (region, turns) in coils.items():
        static = _static({"relative_permeability": mu, "coordinate_system": "axisymmetric",
                          "conductors": {coil: (region, float(turns))}}, True, 0.0)
        four, n = _four({**found, "written": "neither"}, mesh, active, static, None)
        solves += n
        per_coil.append(share(four["walls"], four["natural"], four["walls_shrunk"], four["natural_shrunk"], True)[0])
    s = np.tile(np.asarray(per_coil), len(frequency))
    return _result(found, keys, names, ["H"] * len(names), run, values, s, solves, True, not_judged)


def _result(found, keys, names, units, run, values, s, solves, axisymmetric, not_judged):
    part, guess = off(run, values["walls"], values["natural"], s)
    return {"plan": found, "keys": keys, "names": names, "units": units, "run": run, "walls": values["walls"],
            "natural": values["natural"], "walls_shrunk": values.get("walls_shrunk"),
            "natural_shrunk": values.get("natural_shrunk"), "share": np.asarray(s).tolist(), "open": guess.tolist(),
            "off": part.tolist(), "solves": solves, "axisymmetric": axisymmetric, "not_judged": not_judged}


# ----------------------------------------------------------------------------- what the run reports

def summary_entry(found) -> dict:
    """The summary's ``domain_check`` of what ``measure_*`` found (or of ``{"failed": message}``)."""
    if "failed" in found:
        return {"checked": False, "reason": f"the check failed: {found['failed']}", "sides": [], "judged": {},
                "not_judged": {}}
    known = found["plan"]
    if "written" not in known:
        reason = known.get("why") or (f"the currents add up to {known['net']:.6g} A, not to zero")
        return {"checked": False, "reason": reason, "sides": [], "judged": {}, "not_judged": dict(found["not_judged"])}
    judged = {key: {"run": float(found["run"][i]), "flux_walls": float(found["walls"][i]),
                    "natural": float(found["natural"][i]), "open_space": float(found["open"][i]),
                    "share": float(found["share"][i]), "estimated_error": float(found["off"][i])}
              for i, key in enumerate(found["keys"])}
    return {"checked": True, "reason": None, "sides": list(known["sides"]), "judged": judged,
            "not_judged": dict(found["not_judged"])}


def report(doc, found, path):
    """``W-MAGNETIC-BOX`` at ``path`` when a judged value of ``found`` (``measure_*``) is more than ``LIMIT`` off."""
    from physmat.units import Diagnostic
    from .diagnostics import report_late
    known = found["plan"]
    if "written" not in known:
        return
    part = np.asarray(found["off"])
    worst = int(np.argmax(part))
    if part[worst] <= LIMIT:
        return
    unit = found["units"][worst]
    run, walls, natural = found["run"][worst], found["walls"][worst], found["natural"][worst]
    how = {"walls": "flux walls (0 Wb/m)", "natural": "natural", "mixed": "partly flux walls and partly natural"}[
        known["written"]]
    sides = ", ".join(known["sides"])
    report_late(doc, Diagnostic(CODE, path, (
        f"the domain is too small for the field around its sources: {found['names'][worst]} is {run:.4g} {unit} with "
        f"the outer sides {sides} {how}. With them all flux walls it is {walls:.4g} {unit} and with them all natural "
        f"{natural:.4g} {unit}; in open space it lies between (linear materials), near {found['open'][worst]:.4g} {unit} "
        f"by the same two in a smaller box, so this run is about {_percent(part[worst])} off. A domain about "
        f"{times_larger(part[worst], found['axisymmetric']):.2g} times larger around the sources should bring it below "
        f"{100 * AIM:g} %; see that this warning goes. If one of the sides {sides} is a symmetry plane, this does not "
        "apply: accept the warning")))


def _percent(part) -> str:
    return f"{float(f'{100 * part:.2g}'):g} %"


def check(doc, measure, *args) -> dict:
    """``report`` of ``measure(doc, *args)`` at the component's domain; returns the summary's ``domain_check``. A check
    that cannot finish leaves ``W-CHECK-FAILED``, says so in the entry, and leaves the run's answer as it is."""
    from .diagnostics import DocumentError, not_checked
    path = f"geometry.components.{doc.component.name}.domain"
    try:
        found = measure(doc, *args)
    except DocumentError:
        raise
    except Exception as exc:                                   # the answer is solved: a failed check must not cost it
        not_checked(doc, path, "The size of the domain", exc, advice="compare a run in a domain twice as large")
        return summary_entry({"failed": f"{type(exc).__name__}: {' '.join(str(exc).split())}"})
    report(doc, found, path)
    return summary_entry(found)
