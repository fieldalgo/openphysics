# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The registered rows of galerkin.buoyant_flow3d that are too long for the tests (criteria G1-G18).

One row per process; each prints one JSON line and asserts nothing (the gates are judged from the lines):

    python studies/buoyant_flow3d.py g1 N LAYER STAB [SOLVER]      G1 errors on the n^3 cube (LAYER none or 0.5)
    python studies/buoyant_flow3d.py g1_post_hoc N [STAB [SOLVER]]  post hoc: G1 fluid + solid at n = 8 and 12
    python studies/buoyant_flow3d.py g4 RA N SOLVER [STAB]         G4: the side-heated cube (size limits lifted)
    python studies/buoyant_flow3d.py g5 N [SOLVER]                 G5: the asymmetric heat identity case
    python studies/buoyant_flow3d.py g6 N [SOLVER]                 G6: the slip cube at Ra 1e4 against 2D, h = 1/64
    python studies/buoyant_flow3d.py g7_onset N [RA_LO RA_HI]      G7: onset by bisection on the Jacobian
                                                                    (J x = lambda M x, the growth rate's sign)
    python studies/buoyant_flow3d.py g7_kick RA N [SOLVER]         G7: the kick bracket from below
    python studies/buoyant_flow3d.py g10 N SOLVER                  G10: the cube at Ra 1e4 (size limits lifted)
    python studies/buoyant_flow3d.py g11 RA N                      G11: the gmres iterations of the cube
    python studies/buoyant_flow3d.py g11_agree RA N                G11: gmres against direct on the cube
    python studies/buoyant_flow3d.py g13 MESH RA HOT [SOLVER]      G13: MESH uniform<n>, graded8 or tangential8;
                                                                    HOT x0 (side) or z0 (below, roll start)
    python studies/buoyant_flow3d.py g14a N                        G14 (a): the T-block identity against the
                                                                    working preconditioner, the cube at Ra 1e4

G16 is a mode: run any row with OPENBLAS_CORETYPE or NPY_DISABLE_CPU_FEATURES set in the environment; every line
records them and the SHA-256 of the velocity, pressure and temperature, so verdicts and fields can be compared.
G10 is the g4 row at Ra 1e4 (n, solver), as the g10 row: every line records the unknowns, wall time and peak RSS.

The cube is the registered nondimensional set (L = 1, k = rho_c = rho = 1, mu = Pr = 0.71, beta = 1e-3, |g| =
Ra Pr / beta along -z, T_ref = 1/2). Run from the repository root with OPENBLAS_NUM_THREADS=1.

A row whose solve raises prints its traceback and no line. The recorded run is studies/buoyant_flow3d_results.jsonl:
one line per row, as printed, or for a row that raised {"row", "args", "wall_s", "error"} with the error's last line.
"""
import hashlib
import json
import os
import resource
import subprocess
import sys
import time

import numpy as np
import scipy.sparse as sp
from scipy.spatial import cKDTree

sys.path.insert(0, "tests/galerkin")

import buoyant_flow3d_cases as cases  # noqa: E402
from galerkin import _buoyant_flow3d_system as bsystem  # noqa: E402
from galerkin import _stokes3d_adapter as adapter  # noqa: E402
from galerkin import _stokes3d_common as common  # noqa: E402
from galerkin import buoyant_flow3d as bf  # noqa: E402
from galerkin.buoyant_flow3d import solve_buoyant_flow_3d  # noqa: E402
from galerkin.mesh3d import OUTWARD_FACES, Mesh3D, box_mesh  # noqa: E402
from galerkin.quadratic_mesh3d import QuadraticMesh3D  # noqa: E402

FUSEGI = {"1000": (0.1314, 0.1320), "10000": (0.2013, 0.2252), "100000": (0.1468, 0.2471)}
TRIC = {"1000": 1.0700, "10000": 2.0542, "100000": 4.3371, "1000000": 8.6407}


def _git():
    return subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()


def _sha(a):
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a, dtype=float)).tobytes()).hexdigest()[:16]


def _emit(row, t0, result=None, **values):
    out = {"row": row, "git": _git(),
           "env": {k: os.environ.get(k) for k in ("OPENBLAS_CORETYPE", "NPY_DISABLE_CPU_FEATURES",
                                                   "OPENBLAS_NUM_THREADS")},
           "unknowns": bf.LAST.get("unknowns"), "solver": bf.LAST.get("solver"),
           "wall_s": round(time.time() - t0, 2),
           "peak_rss_mib": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)}
    its = bf.LAST.get("gmres_iterations")
    if its:
        out["gmres"] = {"solves": len(its), "mean": float(np.mean(its)), "max": int(max(its)),
                        "stalls": bf.LAST.get("gmres_stalls"),
                        "t_block": bf.LAST.get("temperature_block_iterations")}
    if result is not None:
        out.update(path=[list(map(float, p[:3])) + [bool(p[3]), int(p[4])] for p in result.continuation],
                   at_rounding=bf.LAST.get("at_rounding"), linear_stalls=bf.LAST.get("linear_stalls"),
                   warnings=list(result.warnings), temperature_agreement=result.temperature_agreement,
                   relative_energy_balance=result.relative_energy_balance,
                   plain_energy_balance=result.plain_energy_balance,
                   sha256={"velocity": _sha(result.velocity), "pressure": _sha(result.pressure),
                           "temperature": _sha(result.temperature)})
    out.update(values)
    print(json.dumps(out, default=float), flush=True)


# -- field evaluation ----------------------------------------------------------------------------------

def _locate(linear, points):
    """The tetrahedron and barycentric coordinates of each point (nearest-centroid candidates)."""
    corners = linear.nodes[linear.tets]
    tree = cKDTree(corners.mean(axis=1))
    k = min(64, linear.num_tets)
    _d, cand = tree.query(points, k=k)
    out_t, out_b = np.empty(len(points), dtype=int), np.empty((len(points), 4))
    for i, (p, ts) in enumerate(zip(points, np.atleast_2d(cand))):
        x = corners[ts]
        J = np.stack([x[:, 1] - x[:, 0], x[:, 2] - x[:, 0], x[:, 3] - x[:, 0]], axis=2)
        lam = np.linalg.solve(J, (p - x[:, 0])[:, :, None])[..., 0]
        bary = np.column_stack([1 - lam.sum(axis=1), lam])
        j = int(np.argmax(bary.min(axis=1)))
        out_t[i], out_b[i] = ts[j], bary[j]
    return out_t, out_b


def _evaluate(quad, values, points, gradient=False):
    """A P2 field (n,) or (n, c) at points, and with ``gradient`` its gradient."""
    linear = quad.linear_mesh
    t, bary = _locate(linear, points)
    phi, dphi = adapter.tet10_basis(bary)
    local = np.asarray(values)[quad.tets[t]]                                     # (P, 10[, c])
    val = np.einsum("pn,pn...->p...", phi, local)
    if not gradient:
        return val
    grads, _vol = adapter.geometry(linear)
    dx = np.einsum("pnk,pkd->pnd", dphi, grads[t])
    return val, np.einsum("pnd,pn...->p...d", dx, local)


def _cube_quantities(result, ra, held=("x0", "x1")):
    """Nu at the hot and cold walls (residual-based and gradient-based), the maxima at the Fusegi lines, the
    mid-plane Nu, and max h_n / delta for G13."""
    hot, cold = cases.heat_rates(result)
    quad = QuadraticMesh3D(result.mesh)
    fq = QuadraticMesh3D(result.fluid_mesh)
    linear = quad.linear_mesh
    # gradient-based: -dT/dx over x0 (outward normal -x) and x1
    grads, vols = adapter.geometry(linear)
    face_owner = {}
    for t, tet in enumerate(linear.tets):
        for lf in range(4):
            face_owner[tuple(sorted(tet[OUTWARD_FACES[lf]].tolist()))] = (t, lf)
    fpts, fw = common.FACE_POINTS, common.FACE_WEIGHTS
    out = {}
    for tag in ("x0", "x1"):
        total = 0.0
        for f in np.asarray(result.mesh.tagged_faces[tag]):
            t, lf = face_owner[tuple(sorted(f.tolist()))]
            embed = np.zeros((len(fpts), 4))
            embed[:, OUTWARD_FACES[lf]] = fpts
            _v, d = adapter.tet10_basis(embed)
            g = np.einsum("qnk,kd,n->qd", d, grads[t], np.asarray(result.temperature)[quad.tets[t]])
            x = linear.nodes[f]
            area2 = np.linalg.norm(np.cross(x[1] - x[0], x[2] - x[0]))
            total += float(np.sum(fw * -g[:, 0]) * area2)
        out[tag] = total
    s = np.linspace(0.0, 1.0, 201)
    line_u = np.column_stack([np.full_like(s, 0.5), np.full_like(s, 0.5), s])
    line_w = np.column_stack([s, np.full_like(s, 0.5), np.full_like(s, 0.5)])
    scale = np.sqrt(ra * cases.PR)
    u_max = float(np.max(_evaluate(fq, result.velocity, line_u)[:, 0])) / scale
    w_max = float(np.max(_evaluate(fq, result.velocity, line_w)[:, 2])) / scale
    m = (np.arange(40) + 0.5) / 40
    Y, Z = np.meshgrid(m, m, indexing="ij")
    plane = np.column_stack([np.full(Y.size, 0.5), Y.ravel(), Z.ravel()])
    T, gT = _evaluate(quad, result.temperature, plane, gradient=True)
    ux = _evaluate(fq, result.velocity, plane)[:, 0]
    mid = float(np.mean(ux * T - gT[:, 0]))
    return {"nu_hot": hot, "nu_cold": cold, "nu_difference": abs(hot - cold) / hot,
            "nu_gradient_hot": out["x0"], "nu_gradient_cold": -out["x1"],
            "u_max_fusegi": u_max, "w_max_fusegi": w_max, "fusegi_reference": FUSEGI.get(str(int(ra))),
            "nu_midplane": mid, "tric": TRIC.get(str(int(ra))), "h_n_over_delta": h_n_over_delta(result, held)}


def h_n_over_delta(result, tags):
    """max h_n / (L Ra^(-1/4)), h_n = 3 V / A of each fluid tetrahedron with a face on a held wall (the faces of
    ``tags``, the tags with a prescribed temperature)."""
    mesh = result.mesh
    ra = max(result.rayleigh_number.values())
    held = set()
    for tag in tags:
        held |= bsystem.face_keys(mesh.tagged_faces[tag])
    _g, vols = adapter.geometry(mesh)
    h = 0.0
    for t, tet in enumerate(mesh.tets):
        for lf in range(4):
            face = tet[OUTWARD_FACES[lf]]
            if tuple(sorted(face.tolist())) in held:
                x = mesh.nodes[face]
                area = 0.5 * np.linalg.norm(np.cross(x[1] - x[0], x[2] - x[0]))
                h = max(h, 3 * vols[t] / area)
    return h / ra ** -0.25


# -- rows ----------------------------------------------------------------------------------------------

def row_g1(n, layer, stab, solver="direct"):
    t0 = time.time()
    layer = None if layer == "none" else float(layer)
    exact = cases.manufactured_fields(layer)
    mesh = cases.manufactured_mesh(int(n), layer)
    result = solve_buoyant_flow_3d(mesh, **{**cases.manufactured_kwargs(mesh, layer, stab, exact),
                                            "solver": solver})
    _emit("g1", t0, result, n=int(n), layer=layer, stabilization=stab, errors=cases.errors(result, exact, layer))


def row_g1_post_hoc(n, stab="none", solver="direct"):
    """Post hoc (after G1 fluid + solid missed its velocity orders on n = 4 -> 8, recorded as registered, not
    met): the fluid + solid case at n = 8 or 12, so the order on 8 -> 12 can be read from two lines. Not a gate."""
    t0 = time.time()
    exact = cases.manufactured_fields(0.5)
    mesh = cases.manufactured_mesh(int(n), 0.5)
    result = solve_buoyant_flow_3d(mesh, **{**cases.manufactured_kwargs(mesh, 0.5, stab, exact), "solver": solver})
    _emit("g1_post_hoc", t0, result, post_hoc=True, n=int(n), layer=0.5, stabilization=stab,
          errors=cases.errors(result, exact, 0.5))


def _cube(ra, n, solver, stab="supg", **extra):
    return cases.cavity(int(n), float(ra), stabilization=stab, solver=solver, **extra)


def row_g4(ra, n, solver, stab="supg"):
    """G4: the side-heated cube; both size limits are lifted in this process only (n = 20 and 24 are above the
    "gmres" limit that G10 set)."""
    t0 = time.time()
    bf.MAX_DIRECT_UNKNOWNS = bf.MAX_ITERATIVE_UNKNOWNS = 10**9
    _mesh, result = _cube(ra, n, solver, stab)
    _emit("g4", t0, result, ra=float(ra), n=int(n), stabilization=stab, **_cube_quantities(result, float(ra)))


def row_g5(n, solver="direct"):
    """A cube with a solid block (x > 3/4, k 5, rho_c 0) holding a heated patch (Q = 50 where y, z < 1/2), walls
    at 1 and 0.3: heat in minus heat out against -int rho_c T div u."""
    t0 = time.time()
    mesh = cases.cube(int(n), lambda c: c[:, 0] > 0.75, ("x0", "y0", "y1", "z0", "z1"))
    kwargs = cases.nondimensional(1e4)
    kwargs.update(thermal_conductivity={"solid": 5.0, "fluid": 1.0},
                  volumetric_heat_capacity={"solid": 0.0, "fluid": 1.0},
                  prescribed_velocity={t: (0.0, 0.0, 0.0) for t in ("x0", "y0", "y1", "z0", "z1")},
                  prescribed_temperature={"x0": 1.0, "x1": 0.3},
                  heat_source_density=lambda p: np.where((p[:, 0] > 0.75) & (p[:, 1] < 0.5) & (p[:, 2] < 0.5),
                                                         50.0, 0.0),
                  solver=solver)
    result = solve_buoyant_flow_3d(mesh, **kwargs)
    h = result.heat
    heat_in = float(np.sum(h.generated_heat_rate) + np.sum(h.reaction_heat_rate))
    _emit("g5", t0, result, n=int(n), heat_in=heat_in, enthalpy_out=h.exterior_enthalpy_outflow,
          divergence_term=h.velocity_divergence_heat_rate, interior_jump=h.interior_jump_heat_rate)


def row_g6(n, solver="direct"):
    t0 = time.time()
    walls = ("x0", "x1", "z0", "z1")
    mesh = cases.cube(int(n), walls=walls)
    kwargs = cases.nondimensional(1e4)
    kwargs["prescribed_velocity"] = {**{t: (0.0, 0.0, 0.0) for t in walls}, "y0": (None, 0.0, None),
                                     "y1": (None, 0.0, None)}
    kwargs["solver"] = solver
    slip = solve_buoyant_flow_3d(mesh, **kwargs)
    nu3 = cases.heat_rates(slip)[0]
    import buoyant_flow_cases as cases2
    _m2, flat = cases2.cavity(64, 1e4, stabilization="supg")
    nu2 = cases2.nusselt(flat)[0]
    _emit("g6", t0, slip, n=int(n), nu_slip_cube=nu3, nu_2d_h64=nu2, relative=abs(nu3 - nu2) / nu2)


def _conduction_jacobian(n, ra):
    mesh = cases.cube(int(n))
    kw = cases.nondimensional(ra, hot="z0")
    system = bsystem.Coupled(mesh, "fluid", 1.0, cases.PR, cases.BETA, 1.0, 1.0, 0.5,
                             np.asarray(kw["gravitational_acceleration"], dtype=float), kw["prescribed_velocity"],
                             None, kw["prescribed_temperature"], None, None, None, "none")
    u, p, _T = system.held_state()
    temperature = 1.0 - np.asarray(system.quad.nodes)[:, 2]                     # the conduction state, exact in P2
    _norm, _vec, J = system.residual(u, p, temperature, 1.0, jacobian=True)
    bf.LAST["unknowns"] = system.unknowns
    return sp.csc_matrix(J), _mass(system)


def _mass(system):
    """The mass on the free unknowns: rho on the velocity, 0 on the pressure, rho_c on the temperature, so that
    J x = lambda M x gives the growth rates -lambda of the linearized time-dependent problem."""
    hat = np.einsum("q,qi,qj->ij", system.qw, system.p2_values, system.p2_values)
    blocks = []
    for part in system.parts:
        local = (6 * system.volumes[part.parent] * system.rho_f[part.tets])[:, None, None] * hat
        cells = part.quad.tets
        scalar = sp.csr_matrix((local.ravel(), (np.repeat(cells, 10, axis=1).ravel(), np.tile(cells, (1, 10)).ravel())),
                               (part.n2, part.n2))
        full = sp.kron(scalar, sp.eye(3), format="csr")
        blocks.append(full[part.free_u][:, part.free_u])
    cells = system.cells
    local = (6 * system.volumes * system.rho_c)[:, None, None] * hat
    heat = sp.csr_matrix((local.ravel(), (np.repeat(cells, 10, axis=1).ravel(), np.tile(cells, (1, 10)).ravel())),
                         (system.n_t, system.n_t))[system.free_t][:, system.free_t]
    return sp.block_diag(blocks + [sp.csr_matrix((len(system.free_p), len(system.free_p))), heat], format="csc")


def _critical(n, ra):
    """The smallest real eigenvalue among the six of J x = lambda M x nearest zero at the conduction state
    (shift-invert at 0; the constraint's infinite eigenvalues map to 0 and are not picked): positive below onset,
    negative above."""
    from scipy.sparse.linalg import eigs
    J, M = _conduction_jacobian(n, ra)
    values = eigs(J, k=6, M=M, sigma=0.0, which="LM", return_eigenvectors=False)
    real = values[np.abs(values.imag) <= 1e-8 * np.maximum(np.abs(values.real), 1e-300)].real
    return float(real.min()) if len(real) else float("nan"), sorted(values.real.tolist())


def row_g7_onset(n, lo="2000", hi="6000"):
    """Bisection in Ra on the sign of the critical eigenvalue (stable at lo, unstable at hi), to 0.01 %."""
    t0 = time.time()
    lo, hi = float(lo), float(hi)
    f_lo, spectrum_lo = _critical(n, lo)
    f_hi, spectrum_hi = _critical(n, hi)
    steps = []
    if np.sign(f_lo) != np.sign(f_hi):
        while hi - lo > 1e-4 * hi:
            mid = 0.5 * (lo + hi)
            f_mid, _ = _critical(n, mid)
            steps.append((mid, f_mid))
            if np.sign(f_mid) == np.sign(f_lo):
                lo, f_lo = mid, f_mid
            else:
                hi, f_hi = mid, f_mid
    _emit("g7_onset", t0, None, n=int(n), ra_c=0.5 * (lo + hi), bracket=[lo, hi], reference=3389.0,
          relative=abs(0.5 * (lo + hi) - 3389.0) / 3389.0, steps=steps,
          spectrum_ends=[spectrum_lo, spectrum_hi])


def _roll(ra):
    size = 1.0 * cases.BETA * 1.0 * ra * cases.PR / cases.BETA

    def force(p):
        x, z = p[:, 0], p[:, 2]
        return size * np.column_stack([np.sin(np.pi * x) * np.cos(np.pi * z), 0 * x,
                                       -np.cos(np.pi * x) * np.sin(np.pi * z)])
    return force


def row_g7_kick(ra, n, solver="direct"):
    t0 = time.time()
    ra = float(ra)
    _m, kicked = _cube(ra, n, solver, hot="z0", body_force_density=_roll(ra))
    _m, result = _cube(ra, n, solver, hot="z0", initial=kicked)
    _emit("g7_kick", t0, result, ra=ra, n=int(n), nu=cases.heat_rates(result, "z0", "z1")[0],
          nu_kicked=cases.heat_rates(kicked, "z0", "z1")[0])


def row_g11(ra, n):
    t0 = time.time()
    _m, result = _cube(ra, n, "gmres")
    _emit("g11", t0, result, ra=float(ra), n=int(n), newton_steps=len(bf.LAST.get("gmres_iterations", [])))


def row_g10(n, solver):
    """G10: the side-heated cube at Ra 1e4; both size limits are lifted in this process only, so that a size above
    the current refusal can be measured."""
    t0 = time.time()
    bf.MAX_DIRECT_UNKNOWNS = bf.MAX_ITERATIVE_UNKNOWNS = 10**9
    _mesh, result = _cube(1e4, n, solver)
    _emit("g10", t0, result, ra=1e4, n=int(n), **_cube_quantities(result, 1e4))


def _misfit(a, b):
    return {"velocity": float(np.max(np.abs(np.asarray(a.velocity) - b.velocity)) / np.max(np.abs(b.velocity))),
            "pressure": float(np.max(np.abs(np.asarray(a.pressure) - b.pressure)) / np.ptp(b.pressure)),
            "temperature": float(np.max(np.abs(np.asarray(a.temperature) - b.temperature))
                                 / np.ptp(b.temperature))}


def row_g11_agree(ra, n):
    """G11: the cube with "gmres" against "direct": the final residual and the fields over their scales."""
    t0 = time.time()
    _m, direct = _cube(ra, n, "direct")
    _m, result = _cube(ra, n, "gmres")
    _emit("g11_agree", t0, result, ra=float(ra), n=int(n), misfit=_misfit(result, direct),
          final_residual=float(result.continuation[-1][2]), direct_sha256={"velocity": _sha(direct.velocity),
                                                                          "temperature": _sha(direct.temperature)})


def row_g14a(n):
    """G14 (a): the mean FGMRES iterations per linear solve with the T-block V-cycle replaced by the identity over
    those of the working preconditioner (a stall counts as the cap)."""
    t0 = time.time()
    _m, _r = _cube(1e4, n, "gmres")
    working, working_its = float(np.mean(bf.LAST["gmres_iterations"])), list(bf.LAST["gmres_iterations"])
    bf.KRYLOV_INJECT["t_block_identity"] = True
    try:
        _m, _r = _cube(1e4, n, "gmres")
        identity, stalled = float(np.mean(bf.LAST["gmres_iterations"])), False
    except bf.BuoyantFlow3DConvergenceError:
        identity, stalled = float(bf.KRYLOV_INJECT["max_iterations"]), True
    identity_its = list(bf.LAST.get("gmres_iterations", []))
    _emit("g14a", t0, None, n=int(n), working=working, identity=identity, ratio=identity / working,
          identity_stalled=stalled, working_iterations=working_its, identity_iterations=identity_its)


def _g13_mesh(name):
    if name.startswith("uniform"):
        return cases.cube(int(name.removeprefix("uniform")))
    if name == "graded8":                       # geometric towards x = 0 and x = 1, largest / smallest edge 4
        r = 4.0 ** (1 / 3)                      # four cells per half: h, h r, h r^2, h r^3
        half = np.cumsum([0.0] + [r ** i for i in range(4)])
        half = half / half[-1] / 2
        xs = np.concatenate([half, 1 - half[::-1][1:]])
        m = box_mesh(1.0, 1.0, 1.0, 8, 8, 8)
        nodes = m.nodes.copy()
        nodes[:, 0] = xs[np.rint(nodes[:, 0] * 8).astype(int)]
        m = Mesh3D(nodes, m.tets, regions=np.zeros(m.num_tets, dtype=int), region_names=["fluid"],
                   tagged_faces=dict(m.tagged_faces))
        return cases.split_fluid_corners(m, [0])
    if name == "tangential8":
        m = box_mesh(1.0, 1.0, 1.0, 8, 16, 16)
        m = Mesh3D(m.nodes, m.tets, regions=np.zeros(m.num_tets, dtype=int), region_names=["fluid"],
                   tagged_faces=dict(m.tagged_faces))
        return cases.split_fluid_corners(m, [0])
    raise SystemExit(f"unknown mesh {name}")


def row_g13(mesh_name, ra, hot, solver="direct"):
    t0 = time.time()
    ra = float(ra)
    mesh = _g13_mesh(mesh_name)
    kwargs = {**cases.nondimensional(ra, hot=hot), "solver": solver}
    if hot == "z0":
        kicked = solve_buoyant_flow_3d(mesh, **kwargs, body_force_density=_roll(ra))
        kwargs["initial"] = kicked
    result = solve_buoyant_flow_3d(mesh, **kwargs)
    cold = {"x0": "x1", "z0": "z1"}[hot]
    _emit("g13", t0, result, mesh=mesh_name, ra=ra, hot=hot, nu=cases.heat_rates(result, hot, cold)[0],
          h_n_over_delta=h_n_over_delta(result, (hot, cold)))


ROWS = {"g1": row_g1, "g1_post_hoc": row_g1_post_hoc, "g4": row_g4, "g5": row_g5, "g6": row_g6,
        "g7_onset": row_g7_onset, "g7_kick": row_g7_kick,
        "g10": row_g10, "g11": row_g11, "g11_agree": row_g11_agree, "g13": row_g13, "g14a": row_g14a}

if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in ROWS:
        raise SystemExit(__doc__)
    ROWS[sys.argv[1]](*sys.argv[2:])
