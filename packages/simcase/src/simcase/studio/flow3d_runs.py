# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D flow run: what ``heat3d_runs`` adds for a ``flow.stokes3d`` or ``flow.navier_stokes3d`` document.

The kinds' answers module (``run_kinds.RunKind.answers``). No temperature (``HEAT = False``), no menu.

- Reading: the engine's reader, in the engine's words and path (``wave3d_common.read``).
- Mesh check and bound: ``simcase.check_flow3d`` on a kept mesh (the boundary names tagged, the corner tetrahedra
  split, galerkin's unknowns bound); Studio solves at most ``MAX_TETRAHEDRA`` tetrahedra after the split and says what
  the document can do outside Studio. Before the solve the run shows an estimate of its memory and time, fitted to
  runs on one machine (a compact block near the bound included) and labelled as an estimate.
- Solving: ``simcase.solve_flow3d`` in a spawn child that Cancel ends (``child``); the child writes the solve mesh
  (after the split), the P2 velocity, the P1 pressure, the summary, the per-name forces and the SHA-256 of every
  result array, and ``held_from`` reads them back.
- Values: per boundary name the outward volumetric flow rate (the summary's) and the force on the fluid through it,
  ∫ σ n dA over its triangles (σ = −p I + μ (∇u + ∇uᵀ), n outward, a 6-point rule exact for the linear stress),
  which is approximate at a given mesh (for Stokes the sum of the forces and the body force is shown; for
  Navier–Stokes no balance is computed, because the momentum flux would have to be added); the mass balance; the
  pressure range and gauge, the viscous dissipation, the corner split and, for Navier–Stokes, the residual history.
- Fields per node: ``speed`` (|u|, the default), ``velocity_x``, ``velocity_y``, ``velocity_z`` (m/s) and ``pressure``
  (Pa). The surface map and the P1 cut take the vertex values; the cut's velocity is evaluated by each tetrahedron's
  10-node P2 basis (``cut_values``), where a cut point on a shared face takes the lowest tetrahedron index (the P2
  velocity is continuous there, so the value is the same), and ``cut_extra`` gives arrows of the in-plane velocity on
  a regular grid in the plane, their bases in cut tetrahedra.
"""

from __future__ import annotations

import copy
import hashlib
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

import simcase
from simcase import Document, DocumentError

from . import wave3d_common as w
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

STOKES, NAVIER_STOKES = "flow.stokes3d", "flow.navier_stokes3d"
PHYSICS = STOKES
RECORDS = {STOKES: "flow-stokes3d-run-v1", NAVIER_STOKES: "flow-navier-stokes3d-run-v1"}
RECORD = RECORDS[STOKES]
HEAT = False
ERROR_PATH = True
#: Studio's limits per solver, the one place a bound or a coefficient lives (a solver a document can choose later
#: adds its row; the screen reads the run's estimate and refusal words, not this table). "direct" is galerkin's sparse
#: LU, the only one with a row today; a document with another solver is refused before it is meshed.
#:   max_tetrahedra: the bound after the corner split;
#:   base_mb, per_tet_mb: memory = base_mb + per_tet_mb × tetrahedra, fitted to compact blocks near the bound (the
#:     largest per tetrahedron measured, rounded up);
#:   seconds: (fast, slow) power laws a × (tetrahedra / 1000) ** b per type: fast through slender ducts, slow through
#:     compact blocks (measured alone, twice); the shown range runs from one to the other.
LIMITS = {
    "direct": {
        "max_tetrahedra": 10_000,
        "base_mb": 115.0,
        "per_tet_mb": {STOKES: 0.19, NAVIER_STOKES: 0.21},
        # one exponent per type (least squares over every run measured alone: ducts of 2,400 to 12,624 and compact
        # blocks of 7,680 and 9,216 tetrahedra, the blocks twice), the coefficients the fastest and the slowest of them
        "seconds": {STOKES: ((0.061, 2.6), (0.31, 2.6)),
                    NAVIER_STOKES: ((0.16, 3.15), (0.49, 3.15))},
    },
}
#: a run whose estimate's slow end is above this asks once before it solves
CONFIRM_SECONDS = 120.0
MAX_TETRAHEDRA = LIMITS["direct"]["max_tetrahedra"]
FIELDS = {"speed": ("nodes", "m/s", "speed_m_per_s"),
          "velocity_x": ("nodes", "m/s", "velocity_x_m_per_s"),
          "velocity_y": ("nodes", "m/s", "velocity_y_m_per_s"),
          "velocity_z": ("nodes", "m/s", "velocity_z_m_per_s"),
          "pressure": ("nodes", "Pa", "pressure_Pa")}
DEFAULT_FIELD = "speed"
RECORD_FIELDS = tuple(FIELDS)
NO_CSV = "field: {field} has no CSV column"
UNKNOWN_FIELD = "field: speed, velocity_x, velocity_y, velocity_z or pressure"
NO_TEMPERATURE = "a flow run has no temperature"
EXPORTS = ()
NO_SUCH_EXPORT = "no such export: cut.csv, surface.csv or run.json"
ARROWS_ACROSS = 24            # arrow bases across the cut's larger extent
#: the tetrahedron's local edges, in the order its six P2 midpoint values follow the four vertex values
TET_EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
#: 6-point Gauss rule on the triangle (barycentrics, weights summing to 1): degree 4
_A, _B, _C, _D = 0.445948490915965, 0.091576213509771, 0.223381589678011, 0.109951743655322
FACE_RULE = (np.array([[_A, _A, 1 - 2 * _A], [_A, 1 - 2 * _A, _A], [1 - 2 * _A, _A, _A],
                       [_B, _B, 1 - 2 * _B], [_B, 1 - 2 * _B, _B], [1 - 2 * _B, _B, _B]]),
             np.array([_C, _C, _C, _D, _D, _D]))

studio_words = w.studio_words


def kind_of(doc) -> str:
    return next(iter((doc.get("physics") or {}).values()))["type"]


# ----------------------------------------------------------------------------- the bound and the estimate

def solver_of(doc) -> str:
    """The solver a document asks for (``solver`` in its physics entry; "direct" when it names none)."""
    return str(next(iter((doc.get("physics") or {}).values())).get("solver", "direct"))


def limits_of(doc) -> dict:
    solver = solver_of(doc)
    if solver not in LIMITS:
        raise ValueError(f"Studio has no bound for the {solver!r} solver yet; the document runs with Python or the "
                         "command line")
    return LIMITS[solver]


def read(doc: dict, refused) -> None:
    """The document as its kind reads it, and a solver Studio has no bound for refused at once, before any mesh."""
    w.read(doc, refused)
    try:
        limits_of(doc)
    except ValueError as exc:
        path = f"physics.{next(iter(doc['physics']))}.solver"
        raise refused(400, f"{path}: {exc}.", code="E-CONTRACT", path=path) from exc


def estimate(kind: str, tetrahedra: int, solver: str = "direct") -> dict:
    """The run's estimate before the solve, from runs measured on one machine (labelled as such): memory for a
    compact shape, and a time range from a slender duct (fast) to a compact block (slow); Navier–Stokes takes longer
    when it needs more Newton steps."""
    lim = LIMITS[solver]
    (fa, fb), (sa, sb) = lim["seconds"][kind]
    k = tetrahedra / 1000.0
    return {"tetrahedra": int(tetrahedra), "solver": solver,
            "memory_mb": round(lim["base_mb"] + lim["per_tet_mb"][kind] * tetrahedra),
            "seconds_low": round(fa * k ** fb, 1), "seconds_high": round(sa * k ** sb, 1),
            "newton": kind == NAVIER_STOKES, "confirm": sa * k ** sb > CONFIRM_SECONDS,
            "note": "estimate from runs measured on one machine"}


#: the search for an element size that fits: at most this many meshes, and this many seconds of meshing in all
FIT_TRIES, FIT_SECONDS = 8, 30.0


def _text(value: float, unit: str) -> str:
    return f"{float(f'{value:.2g}'):g} {unit}".strip()


def _tetrahedra_at(doc: dict, size: str) -> int:
    """The tetrahedra after the corner split of the document meshed at ``size``, as the run would mesh and count it
    (``simcase.build_thermal3d_mesh`` for the document's one component, ``simcase.check_flow3d``)."""
    d = copy.deepcopy(doc)
    d.setdefault("mesh", {})["element_size"] = size
    built = simcase.build_thermal3d_mesh(d, None)
    mesh = simcase.mesh3d_from_arrays(simcase.mesh3d_to_arrays(built, d, None), d, None)
    return int(simcase.check_flow3d(Document.from_dict(copy.deepcopy(d)), mesh)["tetrahedra"])


def fitting_size(doc, tetrahedra: int, bound: int = MAX_TETRAHEDRA, *, count=None, clock=None) -> tuple[str, int] | None:
    """An element size whose mesh passes the bound (the solver's ``max_tetrahedra``), in the document's own unit, with its tetrahedra: ``(size,
    tetrahedra)``, or None when none was found. Every candidate is meshed and counted (``count(size)``, by default as
    the run meshes); the first guess scales the size as h⁻³ to 0.9 of the bound, and a candidate still over the bound
    is scaled again from its own count (by at least 5 %), since the mesher rounds its divisions and a thin part
    scales otherwise. At most ``FIT_TRIES`` meshes and ``FIT_SECONDS`` of meshing; a document of several components
    is not searched (the run's component is the shell's)."""
    import time
    clock = clock or time.monotonic
    size = (doc.get("mesh") or {}).get("element_size", "")
    size = str(size.get("value", "") if isinstance(size, dict) else size)          # {"value", "accept"}
    number, _, unit = size.partition(" ")
    try:
        value = float(number)
    except ValueError:
        return None
    if count is None:
        components = ((doc.get("geometry") or {}).get("components") or {})
        if len(components) != 1:
            return None
        count = lambda text: _tetrahedra_at(doc, text)  # noqa: E731
    start, seen = clock(), tetrahedra
    for _ in range(FIT_TRIES):
        scaled = value * max(1.05, (seen / (0.9 * bound)) ** (1 / 3))
        text = _text(scaled, unit)
        if float(text.split(" ")[0]) <= value:          # the rounding gave the size back: the next one up
            text = _text(value * 1.1, unit)
        value = float(text.split(" ")[0])
        try:
            seen = count(text)
        except (DocumentError, ValueError):
            return None
        if seen <= bound:
            return text, seen
        if clock() - start > FIT_SECONDS:
            return None
    return None


def solve_check(doc: dict, mesh) -> tuple[str | None, dict | None]:
    """``(refusal words or None, estimate or None)`` on the kept mesh, before the solve child starts."""
    counts = simcase.check_flow3d(Document.from_dict(copy.deepcopy(doc)), mesh)
    tets, solver = counts["tetrahedra"], solver_of(doc)
    bound = limits_of(doc)["max_tetrahedra"]
    if tets > bound:
        fit = fitting_size(doc, tets, bound)
        larger = (f"A mesh.element_size of {fit[0]} fits ({fit[1]:,} tetrahedra, meshed and counted)" if fit is not None
                  else "A larger mesh.element_size fits (none was found that Studio could mesh and count here)")
        return (f"mesh.element_size: the mesh has {tets:,} tetrahedra after the corner split; Studio solves 3D flow on "
                f"at most {bound:,}. {larger}. The "
                "Python API (simcase.run, simcase.solve_flow3d) and the command line have no such bound: the document "
                f"as it is runs there, up to the engine's own limit ({counts['unknowns']:,} of its 300,000 unknowns "
                "here)."), None
    return None, estimate(kind_of(doc), tets, solver)


def check_on_mesh(doc: dict, mesh, refused) -> None:
    """The engine's check on a kept mesh and Studio's bound; nothing is solved."""
    try:
        words, _est = solve_check(doc, mesh)
    except DocumentError as exc:
        text, code, path = w.refusal(exc)
        raise refused(400, text, code=code, path=path) from exc
    if words:
        raise refused(400, words, code="E-MESH-COUNT", path="mesh.element_size")


# ----------------------------------------------------------------------------- the child and the held result

def tets10(tets, edges, n) -> np.ndarray:
    """(m, 10): each tetrahedron's 4 vertices and its 6 edge midpoints (``n`` + the edge's index), in TET_EDGES order."""
    index = {(int(min(a, b)), int(max(a, b))): n + i for i, (a, b) in enumerate(np.asarray(edges).tolist())}
    out = np.empty((len(tets), 10), dtype=np.int64)
    out[:, :4] = tets
    for k, (i, j) in enumerate(TET_EDGES):
        a, b = np.minimum(tets[:, i], tets[:, j]), np.maximum(tets[:, i], tets[:, j])
        out[:, 4 + k] = [index[(int(x), int(y))] for x, y in zip(a, b)]
    return out


def p2_weights(lam) -> np.ndarray:
    """(…, 10) the 10-node P2 basis at barycentrics ``lam`` (…, 4)."""
    lam = np.asarray(lam, dtype=np.float64)
    vertex = lam * (2 * lam - 1)
    edge = np.stack([4 * lam[..., i] * lam[..., j] for i, j in TET_EDGES], axis=-1)
    return np.concatenate([vertex, edge], axis=-1)


def direct_forces(nodes, tets, t10, faces_of, velocity, pressure, mu) -> dict:
    """{name: (Fx, Fy, Fz)}: ∫ σ n dA over each name's triangles, on the fluid (n outward), σ from the owning
    tetrahedron's P2 velocity gradient and P1 pressure."""
    owner = {}
    for t, tet in enumerate(np.asarray(tets).tolist()):
        for skip in range(4):
            owner.setdefault(tuple(sorted(tet[:skip] + tet[skip + 1:])), t)
    lam_face, weight = FACE_RULE
    out = {}
    for name, faces in faces_of.items():
        total = np.zeros(3)
        for face in np.asarray(faces, dtype=int).reshape(-1, 3).tolist():
            t = owner[tuple(sorted(face))]
            tet = np.asarray(tets[t])
            p = nodes[tet]
            jac = np.array([p[1] - p[0], p[2] - p[0], p[3] - p[0]]).T
            inv = np.linalg.inv(jac)
            grad_l = np.vstack([-inv.sum(axis=0), inv])                    # (4, 3): ∇λ0..∇λ3
            corners = nodes[face]
            cross = np.cross(corners[1] - corners[0], corners[2] - corners[0])
            area = 0.5 * float(np.linalg.norm(cross))
            normal = cross / (2 * area)
            other = [v for v in tet.tolist() if v not in face][0]
            if normal @ (nodes[other] - corners[0]) > 0:
                normal = -normal
            for lf, wq in zip(lam_face, weight):
                point = lf @ corners
                lam = np.linalg.solve(np.vstack([np.ones(4), p.T]), np.r_[1.0, point])
                d = [(4 * lam[k] - 1) * grad_l[k] for k in range(4)] + \
                    [4 * (lam[i] * grad_l[j] + lam[j] * grad_l[i]) for i, j in TET_EDGES]
                gu = sum(np.outer(velocity[dof], g) for dof, g in zip(t10[t], d))    # ∂u_c/∂x_k
                sigma = -float(lam @ pressure[tet]) * np.eye(3) + mu[t] * (gu + gu.T)
                total += wq * area * (sigma @ normal)
        out[name] = tuple(float(v) for v in total)
    return out


def child(doc: dict, component: str, workdir: str, conn) -> None:
    """The solve child: read the kept mesh back, solve, write the solve mesh, the fields, the forces and the
    summary (``held_from`` reads them)."""
    out = Path(workdir)
    try:
        with np.load(out / "mesh.npz", allow_pickle=False) as f:
            arrays = {k: f[k] for k in f.files}
        mesh = simcase.mesh3d_from_arrays(arrays, doc, component)
        conn.send(("step", "solving"))
        result = simcase.solve_with_warnings(simcase.solve_flow3d, Document.from_dict(copy.deepcopy(doc)), mesh,
                                       verbose=False)
        conn.send(("step", "writing"))
        a = result.arrays()
        solve_mesh = result.mesh
        nodes, tets = np.asarray(a["node_coordinates"]), np.asarray(a["tetrahedra"])
        t10 = tets10(tets, a["edges"], len(nodes))
        names = list(solve_mesh.region_names)
        mu = _viscosity(result, a, names)
        faces_of = {name: np.asarray(solve_mesh.tagged_faces[tag]) for name, tag in result.tag_of.items()
                    if tag in solve_mesh.tagged_faces}
        forces = direct_forces(nodes, tets, t10, faces_of, np.asarray(a["velocity"]), np.asarray(a["pressure"]), mu)
        np.savez(out / "result.npz", nodes=nodes, tets=tets, tets10=t10, regions=np.asarray(a["tetrahedron_regions"]),
                 velocity=np.asarray(a["velocity"]), pressure=np.asarray(a["pressure"]), viscosity=mu)
        summary = result.summary()
        extra = {"region_names": names, "forces": forces, "faces": {k: np.asarray(v).tolist() for k, v in faces_of.items()},
                 "digests": {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in sorted(a.items())},
                 "body_force": _body(result)}
        (out / "summary.json").write_text(json.dumps({"summary": summary, "extra": extra}, default=float), encoding="utf-8")
        conn.send(("done", None))
    except DocumentError as exc:
        conn.send(("error", {"message": str(exc), "code": getattr(exc, "code", None), "path": getattr(exc, "path", None)}))
    except ValueError as exc:
        conn.send(("error", {"message": str(exc), "code": None, "value_error": True}))
    except Exception as exc:  # the parent logs it; the page gets the fixed message
        conn.send(("error", {"message": None, "detail": f"{type(exc).__name__}: {exc}"}))
    finally:
        conn.close()


def _viscosity(result, arrays, names) -> np.ndarray:
    kw = getattr(result, "solver_arguments", None) or getattr(result, "kwargs", None) or {}
    value = kw.get("dynamic_viscosity")
    regions = np.asarray(arrays["tetrahedron_regions"])
    if isinstance(value, dict):
        return np.array([float(value[names[r]]) if names[r] in value else float(value[r]) for r in regions])
    return np.full(len(regions), float(value))


def _body(result):
    kw = getattr(result, "solver_arguments", None) or getattr(result, "kwargs", None) or {}
    body = kw.get("body_force_density")
    return None if body is None or callable(body) else [float(v) for v in body]


@dataclass
class HeldMesh:
    nodes: np.ndarray
    tets: np.ndarray
    regions: np.ndarray
    region_names: list

    @property
    def num_tets(self) -> int:
        return int(len(self.tets))

    @property
    def num_nodes(self) -> int:
        return int(len(self.nodes))


@dataclass
class Held:
    """A finished flow run's results on the server (the solve mesh after the corner split, in metres)."""
    mesh: HeldMesh = field(repr=False)
    tets10: np.ndarray = field(repr=False)
    velocity: np.ndarray = field(repr=False)        # (N + E, 3) P2
    pressure: np.ndarray = field(repr=False)        # (N,) P1
    viscosity: np.ndarray = field(repr=False)       # per tetrahedron
    summary: dict = field(repr=False)
    extra: dict = field(repr=False)

    @property
    def nbytes(self) -> int:
        return int(self.velocity.nbytes + self.pressure.nbytes + self.mesh.nodes.nbytes + self.mesh.tets.nbytes
                   + self.tets10.nbytes)


def held_from(workdir: str, kept_arrays, doc, component) -> Held:
    out = Path(workdir)
    with np.load(out / "result.npz", allow_pickle=False) as f:
        r = {k: f[k] for k in f.files}
    data = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    mesh = HeldMesh(r["nodes"], r["tets"], r["regions"], data["extra"]["region_names"])
    return Held(mesh, r["tets10"], r["velocity"], r["pressure"], r["viscosity"], data["summary"], data["extra"])


# ----------------------------------------------------------------------------- the answers

def _q(v, unit):
    return w.quantity(float(v), unit)


def values(result, run, base: dict, mesh: dict) -> dict:
    s, x = result.summary, result.extra
    rates = {name: v["value"] for name, v in s["volumetric_flow_rate"].items()}
    inflow = max([-v for v in rates.values()] + [0.0])
    total = float(sum(rates.values()))
    forces = x["forces"]
    largest = max([abs(c) for f in forces.values() for c in f] + [0.0])
    balance = None
    if s["physics_type"] == STOKES:
        volume = _volume(result)
        body = np.asarray(x["body_force"] or [0.0, 0.0, 0.0]) * volume
        net = np.sum([np.asarray(f) for f in forces.values()], axis=0) + body
        balance = {"sum": [float(v) for v in net], "ratio": float(np.abs(net).max() / largest) if largest else None}
    note = ("The forces are the stress integrated on each boundary's faces, which is approximate at a given mesh: " +
            (f"with the body force they balance to {balance['ratio']:.2g} of the largest force."
             if balance and balance["ratio"] is not None else
             "no balance is computed for Navier–Stokes, because the momentum flux through the boundaries would have "
             "to be added."))
    out = {**base, "physics_type": s["physics_type"], "pressure_gauge": s.get("pressure_gauge"),
           "minimum_pressure": s["minimum_pressure"], "maximum_pressure": s["maximum_pressure"],
           "viscous_dissipation": s["viscous_dissipation"], "split_corner_tetrahedra": s["split_corner_tetrahedra"],
           "boundaries": [{"name": name, "flow_rate": _q(rates.get(name, 0.0), "m^3/s"),
                           "force": {"value": list(forces.get(name, (0.0, 0.0, 0.0))), "unit": "N"}}
                          for name in sorted(set(rates) | set(forces))],
           "balance": {"sum": _q(total, "m^3/s"), "largest_inflow": _q(inflow, "m^3/s"),
                       "ratio": total / inflow if inflow else None},
           "equilibrium": balance, "force_note": note, "result_sha256": x["digests"], "mesh": mesh}
    if "newton_residuals" in s:
        out["newton_residuals"] = list(s["newton_residuals"])
        out["iteration_count"] = s.get("iteration_count")
    return out


def _volume(result) -> float:
    p = result.mesh.nodes[result.mesh.tets]
    return float(np.sum(np.abs(np.einsum("ti,ti->t", p[:, 1] - p[:, 0],
                                         np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))) / 6.0))


def node_values(result, field: str) -> np.ndarray:
    n = len(result.mesh.nodes)
    v = np.asarray(result.velocity, dtype=np.float64)[:n]
    if field == "speed":
        return np.linalg.norm(v, axis=1)
    if field in ("velocity_x", "velocity_y", "velocity_z"):
        return v[:, "xyz".index(field[-1])]
    if field == "pressure":
        return np.asarray(result.pressure, dtype=np.float64)
    raise KeyError(field)


def tet_values(result, field: str):
    raise KeyError(field)


def velocity_at(result, tetrahedron: int, lam) -> np.ndarray:
    """The P2 velocity in ``tetrahedron`` at barycentrics ``lam`` (4,)."""
    return p2_weights(lam) @ np.asarray(result.velocity, dtype=np.float64)[result.tets10[tetrahedron]]


def probe_values(result, mesh, found) -> dict:
    """The P2 velocity and the P1 pressure at the point."""
    k = found.tetrahedron
    u = velocity_at(result, k, found.barycentric)
    p = float(found.barycentric @ np.asarray(result.pressure, dtype=np.float64)[mesh.tets[k][:4]])
    return {"velocity": {"value": [float(c) for c in u], "unit": "m/s"}, "speed": _q(np.linalg.norm(u), "m/s"),
            "pressure": _q(p, "Pa")}


def _barycentric(nodes, tet, points) -> np.ndarray:
    p = nodes[tet]
    m = np.vstack([np.ones(4), p.T])
    return np.linalg.solve(m, np.vstack([np.ones(len(points)), np.asarray(points).T])).T


def cut_points_tetrahedra(cut) -> np.ndarray:
    """Each cut point's tetrahedron: the lowest index among the cut triangles that hold the point."""
    best = np.full(len(cut.points), np.iinfo(np.int64).max, dtype=np.int64)
    for tri, tet in zip(np.asarray(cut.triangles), np.asarray(cut.tetrahedra)):
        best[tri] = np.minimum(best[tri], tet)
    return best


def cut_values(result, cut, name: str) -> np.ndarray:
    """A velocity field on the cut by the P2 basis of each point's tetrahedron; the pressure's P1 cut as is."""
    if name == "pressure":
        return cut.values
    nodes = np.asarray(result.mesh.nodes, dtype=np.float64)
    owner = cut_points_tetrahedra(cut)
    u = np.zeros((len(cut.points), 3))
    for t in np.unique(owner):
        rows = np.flatnonzero(owner == t)
        lam = _barycentric(nodes, result.mesh.tets[t], cut.points[rows])
        u[rows] = p2_weights(lam) @ np.asarray(result.velocity, dtype=np.float64)[result.tets10[t]]
    if name == "speed":
        return np.linalg.norm(u, axis=1)
    return u[:, "xyz".index(name[-1])]


def arrow_bases(result, cut, axis: str, at_m: float) -> tuple[np.ndarray, np.ndarray, float]:
    """``(bases (k, 3) in m, their tetrahedra (k,), spacing)``: a regular grid in the cut plane, each base kept inside
    a cut triangle (the lowest tetrahedron index on a shared edge)."""
    a = "xyz".index(axis)
    plane = [k for k in range(3) if k != a]
    points = np.asarray(cut.points, dtype=np.float64)
    if not len(points):
        return np.zeros((0, 3)), np.zeros(0, dtype=np.int64), 0.0
    lo, hi = points[:, plane].min(axis=0), points[:, plane].max(axis=0)
    spacing = float(max(hi - lo)) / ARROWS_ACROSS
    if spacing <= 0:
        return np.zeros((0, 3)), np.zeros(0, dtype=np.int64), 0.0
    g0 = np.arange(lo[0] + spacing / 2, hi[0], spacing)
    g1 = np.arange(lo[1] + spacing / 2, hi[1], spacing)
    grid = np.array([(u, v) for u in g0 for v in g1])
    order = np.argsort(np.asarray(cut.tetrahedra), kind="stable")
    taken = np.full(len(grid), -1, dtype=np.int64)
    for k in order:
        tri = points[np.asarray(cut.triangles)[k]][:, plane]
        d = (tri[1, 1] - tri[2, 1]) * (tri[0, 0] - tri[2, 0]) + (tri[2, 0] - tri[1, 0]) * (tri[0, 1] - tri[2, 1])
        if d == 0:
            continue
        free = np.flatnonzero(taken < 0)
        if not len(free):
            break
        q = grid[free]
        l1 = ((tri[1, 1] - tri[2, 1]) * (q[:, 0] - tri[2, 0]) + (tri[2, 0] - tri[1, 0]) * (q[:, 1] - tri[2, 1])) / d
        l2 = ((tri[2, 1] - tri[0, 1]) * (q[:, 0] - tri[2, 0]) + (tri[0, 0] - tri[2, 0]) * (q[:, 1] - tri[2, 1])) / d
        inside = (l1 >= -1e-12) & (l2 >= -1e-12) & (1 - l1 - l2 >= -1e-12)
        taken[free[inside]] = np.asarray(cut.tetrahedra)[k]
    keep = np.flatnonzero(taken >= 0)
    bases = np.zeros((len(keep), 3))
    bases[:, a] = at_m
    bases[:, plane[0]], bases[:, plane[1]] = grid[keep, 0], grid[keep, 1]
    return bases, taken[keep], spacing


def cut_extra(result, cut, axis: str, at_m: float, origin) -> dict:
    """Arrows of the in-plane velocity on a regular grid in the cut plane (``arrow_bases``), each by its
    tetrahedron's P2 basis."""
    bases, tets, spacing = arrow_bases(result, cut, axis, at_m)
    if not len(bases) and not spacing:
        return {"arrows": None}
    a = "xyz".index(axis)
    vectors = np.zeros((len(bases), 3))
    nodes = np.asarray(result.mesh.nodes, dtype=np.float64)
    for i, (t, b) in enumerate(zip(tets, bases)):
        lam = _barycentric(nodes, result.mesh.tets[t], b[None, :])[0]
        vectors[i] = p2_weights(lam) @ np.asarray(result.velocity, dtype=np.float64)[result.tets10[t]]
    vectors[:, a] = 0.0
    largest = float(np.linalg.norm(vectors, axis=1).max()) if len(bases) else 0.0
    return {"arrows": {"count": int(len(bases)), "spacing_m": spacing, "tetrahedra": tets.tolist(),
                       "bases": (bases - np.asarray(origin)).astype(np.float32), "vectors": vectors.astype(np.float32),
                       "largest_in_plane": {"value": largest, "unit": "m/s"}}}


def record_ranges(fields: dict) -> dict:
    out = {}
    for name, v in fields.items():
        out.update(w.ranges(name, v, FIELDS[name][1]))
    return out


def field_of(value) -> str:
    if value is None:
        return DEFAULT_FIELD
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value


def header_lines(result) -> list[str]:
    return [f"# {result.summary['physics_type']}; pressure gauge: {result.summary.get('pressure_gauge')}"]

