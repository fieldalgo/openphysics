# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.acoustics3d PML against an outgoing monopole in an octant box (registration v2 with its
approval conditions).

The monopole p(r) = rho c v0 (ika / (ika - 1)) (a / r) e^{ik(r - a)} (exp(-i omega t)) is centred at the
origin. The domain is the octant box [0, L]^3 minus the cube [0, b]^3; the symmetry planes x0, y0, z0
are rigid (the solver's natural condition), the cube's three inner faces ("source") carry the nodal
interpolant of the closed form, and layers lie on x1, y1, z1 with overlapping edges and corner. Pressure
data vary over the source faces while the public solver takes values constant per face tag, so the
system is assembled with the solver's internal functions and the nodal values are imposed here the way
solve_acoustic_pressure_3d imposes a prescribed pressure.

The harness commit held only what precedes any solve: the closed-form checks, the meshes and their
canonical hashes, the Dirichlet imposition and the peak memory of the sparse LU factorization of every
level (recorded from a factorization alone, in separate processes, without a right-hand side, a solve or
an error). The solves follow, run in the registered order: the no-PML control (which checks the
Dirichlet imposition; if it fails, (e) is not judgeable), the injections (each caught when it moves the
P1 order of the judged pair outside 2 +- 0.3) and criterion (e). Run as a script,
``python tests/galerkin/test_acoustics3d_pml_monopole.py memory <kind> <order> <m>`` factorizes one
level and prints its peak resident memory; ``errors`` instead of ``memory`` solves one level and prints
its errors as JSON. The largest level (pml P2 m = 3) is solved that way, in its own process, so that no
other level's memory adds to its 9.65 GB.
"""
import resource
import sys

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from galerkin import acoustics3d as ac
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

# ---------------------------------------------------------------- registered settings

C, RHO, V0 = 343.0, 1.2, 1e-3
RHO_C = RHO * C
A_RADIUS = 0.05                                    # fixes the amplitude only; the sphere is not meshed
FREQUENCY = 686.0
OMEGA = 2 * np.pi * FREQUENCY
K = OMEGA / C                                      # 4 pi
B_CUBE = 0.05                                      # removed source cube [0, b]^3
L_PHYS = 0.2                                       # physical box [0, L]^3
D_LAYER = 0.15                                     # layers on x1, y1, z1
SIGMA_MAX = 3 * C * np.log(1e5) / (2 * D_LAYER / np.sqrt(3.0))   # 1e-5 at cos(theta) = 1/sqrt(3)
LEVELS = {1: (1, 2, 4), 2: (1, 2, 3)}
MEMORY_LIMIT_BYTES = 10 * 1024 ** 3


def monopole(r):
    """Outgoing monopole p(r) for exp(-i omega t), normalized to radial velocity v0 at r = a."""
    ka = K * A_RADIUS
    return RHO_C * V0 * (1j * ka / (1j * ka - 1)) * (A_RADIUS / r) * np.exp(1j * K * (r - A_RADIUS))


def monopole_dr(r):
    """dp/dr = p (ikr - 1) / r, written independently of monopole() for the checks."""
    ka = K * A_RADIUS
    amp = RHO_C * V0 * (1j * ka / (1j * ka - 1)) * A_RADIUS * np.exp(-1j * ka)
    return amp * np.exp(1j * K * r) * (1j * K * r - 1) / r ** 2


def monopole_drr(r):
    """d2p/dr2 = A e^{ikr} (2 - 2ikr - k^2 r^2) / r^3."""
    ka = K * A_RADIUS
    amp = RHO_C * V0 * (1j * ka / (1j * ka - 1)) * A_RADIUS * np.exp(-1j * ka)
    return amp * np.exp(1j * K * r) * (2 - 2j * K * r - (K * r) ** 2) / r ** 3


def exact_pressure(points):
    return monopole(np.linalg.norm(points, axis=-1))


# ---------------------------------------------------------------- closed-form checks

def test_closed_form_solves_helmholtz_and_meets_the_source_velocity():
    r = np.linspace(B_CUBE, np.sqrt(3) * (L_PHYS + D_LAYER), 41)
    p, dp, d2p = monopole(r), monopole_dr(r), monopole_drr(r)
    laplacian = d2p + 2 * dp / r
    assert np.max(np.abs(laplacian + K ** 2 * p) / (K ** 2 * np.abs(p))) <= 1e-12
    h = 1e-6 * r
    fd = (monopole(r + h) - monopole(r - h)) / (2 * h)
    assert np.allclose(dp, fd, rtol=1e-7, atol=0)
    v_r = monopole_dr(A_RADIUS) / (1j * OMEGA * RHO)                 # Euler, exp(-i omega t)
    assert v_r.real == pytest.approx(V0, rel=1e-13, abs=0) and abs(v_r.imag) <= 1e-13 * V0
    # outgoing: the phase of p(r) e^{-i omega t} grows with r (wave fronts move outward)
    assert np.all(np.diff(np.unwrap(np.angle(p * r))) > 0)


# ---------------------------------------------------------------- meshes

def octant_mesh(extent, m):
    """box_mesh(extent^3, cells of 0.05 / m) minus the tetrahedra in [0, b]^3; the cube's faces are
    tagged "source", the box faces keep box_mesh's tags. Unused nodes are dropped."""
    cells = int(round(extent / 0.05)) * m
    box = box_mesh(extent, extent, extent, cells, cells, cells)
    centroid = box.nodes[box.tets].mean(axis=1)
    removed = np.all(centroid < B_CUBE, axis=1)
    kept = box.tets[~removed]
    used = np.unique(kept)
    renumber = np.full(box.num_nodes, -1)
    renumber[used] = np.arange(len(used))
    nodes = box.nodes[used]
    tets = renumber[kept]
    # faces of removed tetrahedra shared with kept ones become the source faces, wound out of the domain
    local = ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1))
    keyed = {}
    for t in kept:
        for f in local:
            tri = t[list(f)]
            keyed[tuple(sorted(tri))] = tri
    source = []
    for t in box.tets[removed]:
        for f in local:
            key = tuple(sorted(t[list(f)]))
            if key in keyed:
                source.append(keyed[key])                     # outward from the kept tetrahedron
    tags = {}
    for tag, faces in box.tagged_faces.items():
        keep_face = np.all(renumber[faces] >= 0, axis=1) & ~np.all(box.nodes[faces] < B_CUBE + 1e-12, axis=(1, 2))
        tags[tag] = renumber[faces[keep_face]]
    tags["source"] = renumber[np.array(source)]
    mesh = Mesh3D(nodes, tets, tagged_faces=tags)
    mesh.check()
    return mesh


def pml_mesh(m):
    return octant_mesh(L_PHYS + D_LAYER, m)


def control_mesh(m):
    return octant_mesh(L_PHYS, m)


def canonical_sha256(mesh):
    import hashlib
    p = mesh.nodes[mesh.tets[:, :4]]
    rows = sorted(tuple(c for v in sorted(map(tuple, t)) for c in v) for t in p)
    return hashlib.sha256(np.ascontiguousarray(np.array(rows, dtype=np.float64)).tobytes()).hexdigest()


HASHES = {"pml": {1: "987bb3b8290e3ac868ceea97725f43965d5d1e8019ab72d9f132c94897e5f8c4",
                  2: "198bd4474a14921998b27ddc38e2d3b7bf46d1c8f5e27582923ad91b3e51898c",
                  3: "d4b968e62a80d74a5587aecc23a1109359d29e04ab5447ecefda5417b1c7e4cd",
                  4: "4b7cfa8ab7bf7cd3400058cf157ca7765f6b5380a28cd2ff3b900582228a6e62"},
          "control": {1: "68e64fd90c74b8968b297bbe543868720750c6e4ba5304acb9563e741fd81a9f",
                      2: "17678ab3d7b771ca3460fb8686902649dfa8ef9e1150863e5f5d2bbc09f4f155",
                      3: "f444df22e86837585ecbd4c889f6072a0b31fc7ee28c6f38f95cca73c5b5f423",
                      4: "3712bdc2eae4d503c11bf0f62442a27babcc776f9fcdf0b31910ca2c0d13aa80"}}


@pytest.mark.parametrize("kind,m", [(k, m) for k in ("pml", "control") for m in (1, 2, 3, 4)])
def test_registered_mesh_hashes(kind, m):
    mesh = pml_mesh(m) if kind == "pml" else control_mesh(m)
    assert canonical_sha256(mesh) == HASHES[kind][m]
    assert set(mesh.tagged_faces) == {"x0", "x1", "y0", "y1", "z0", "z1", "source"}
    source = mesh.nodes[np.unique(mesh.tagged_faces["source"])]
    assert np.all(source.max(axis=1) == pytest.approx(B_CUBE, abs=1e-12)) and np.all(source <= B_CUBE + 1e-12)


def space(mesh, order):
    return mesh if order == 1 else QuadraticMesh3D.from_mesh(mesh)


def pml_box():
    return ac.PMLBox(lower_corner_position=(0.0, 0.0, 0.0), upper_corner_position=(L_PHYS,) * 3,
                     pml_thickness={"x1": D_LAYER, "y1": D_LAYER, "z1": D_LAYER},
                     pml_absorption_rate={"x1": SIGMA_MAX, "y1": SIGMA_MAX, "z1": SIGMA_MAX})


# ---------------------------------------------------------------- the system, with nodal Dirichlet data

def dirichlet_tags(kind):
    return ("source",) if kind == "pml" else ("source", "x1", "y1", "z1")


def system(kind, order, m):
    """(space mesh, matrix K - omega^2 M, fixed node mask), assembled as solve_acoustic_pressure_3d does."""
    mesh = space(pml_mesh(m) if kind == "pml" else control_mesh(m), order)
    linear, quad, _ = ac._space(mesh)
    rho, c = ac._material(linear, RHO, C)
    if kind == "pml":
        setup = ac._pml_setup(pml_box(), linear)
        k_mat, m_mat = ac._pml_matrices(linear, quad, rho, c, setup, OMEGA)
    else:
        k_mat, m_mat = ac._matrices(linear, quad, rho, c)
    matrix = (k_mat - OMEGA ** 2 * m_mat).astype(complex).tocsr()
    fixed = np.zeros(matrix.shape[0], dtype=bool)
    faces = (quad if quad is not None else linear).tagged_faces
    for tag in dirichlet_tags(kind):
        fixed[np.unique(faces[tag])] = True
    return mesh, matrix, fixed


def factorize(matrix, fixed):
    """SuperLU of the free block with the solver's pivot check."""
    free = np.flatnonzero(~fixed)
    lu = splu(matrix[free][:, free].tocsc())
    pivots = np.abs(lu.U.diagonal())
    if not pivots.size or pivots.min() <= 1e3 * np.finfo(float).eps * pivots.max():
        raise ValueError("singular acoustic system")
    return lu, free


def peak_rss_bytes():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024      # Linux reports KiB


def measure_memory(kind, order, m):
    """Peak RSS after building one level's system and factorizing it (no right-hand side, solve or error)."""
    _, matrix, fixed = system(kind, order, m)
    factorize(matrix, fixed)
    return peak_rss_bytes(), int((~fixed).sum())


# ---------------------------------------------------------------- solves (control, injections, (e))

def solve(kind, order, m):
    """Nodes, the computed pressure and the free-node mask of one level, with the closed form prescribed
    at the fixed nodes; the system is solved as solve_acoustic_pressure_3d solves its own."""
    mesh, matrix, fixed = system(kind, order, m)
    p = np.zeros(matrix.shape[0], dtype=complex)
    p[fixed] = exact_pressure(mesh.nodes[fixed])
    lu, free = factorize(matrix, fixed)
    p[free] = lu.solve(-(matrix @ p)[free])
    assert np.all(np.isfinite(p))
    return mesh.nodes, p, ~fixed


def errors(kind, order, m):
    """Relative nodal L2 error ||p_h - p||_2 / ||p||_2 over the free nodes of the physical region (every
    coordinate <= L + 1e-12), complex values, unweighted; and, reported only, the same restricted to
    nodes within one element of the layer start, and the largest nodal error with its location."""
    nodes, p, free = solve(kind, order, m)
    exact = exact_pressure(nodes)
    physical = free & np.all(nodes <= L_PHYS + 1e-12, axis=1)
    e = float(np.linalg.norm(p[physical] - exact[physical]) / np.linalg.norm(exact[physical]))
    near = physical & (nodes.max(axis=1) >= L_PHYS - 0.05 / m - 1e-12)
    e_near = float(np.linalg.norm(p[near] - exact[near]) / np.linalg.norm(exact[near]))
    worst = np.flatnonzero(physical)[np.argmax(np.abs(p - exact)[physical])]
    return e, e_near, float(np.abs(p - exact)[worst]), tuple(nodes[worst])


SEPARATE_PROCESS = {("pml", 2, 3)}               # 9.65 GB alone; run so no other level's memory adds to it


def level_errors(kind, order, m):
    """errors(), in a separate Python process for the levels in SEPARATE_PROCESS."""
    if (kind, order, m) not in SEPARATE_PROCESS:
        return errors(kind, order, m)
    import json
    import os
    import pathlib
    import subprocess
    root = pathlib.Path(__file__).resolve().parents[2]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               PYTHONPATH=os.pathsep.join([str(root / "packages" / "galerkin" / "src"),
                                           str(root / "tests" / "galerkin")]))
    out = subprocess.run([sys.executable, str(pathlib.Path(__file__).resolve()), "errors", kind, str(order), str(m)],
                         env=env, cwd=root, capture_output=True, text=True, check=True)
    e, e_near, worst, location = json.loads(out.stdout.strip().splitlines()[-1])
    return e, e_near, worst, tuple(location)


def report(label, order, series):
    ms = LEVELS[order]
    pairs = [float(np.log(series[i][0] / series[i + 1][0]) / np.log(ms[i + 1] / ms[i])) for i in range(len(ms) - 1)]
    print(f"{label} P{order} m={ms} errors {[s[0] for s in series]} orders {pairs} near-layer "
          f"{[s[1] for s in series]} largest {[(s[2], s[3]) for s in series]}")
    return pairs[-1]


def within(order, rate):
    return 1.7 <= rate <= 2.3 if order == 1 else rate >= 2.7


@pytest.mark.slow
@pytest.mark.parametrize("order", [1, 2])
def test_control_without_pml_converges(order):
    """Checks the nodal Dirichlet imposition: exact values on source, x1, y1, z1 of the physical mesh."""
    series = [errors("control", order, m) for m in LEVELS[order]]
    rate = report("control", order, series)
    assert within(order, rate), (rate, series)


def no_overlap(original):
    """Injection 1: beyond the inner box on two or three axes, keep only the stretching of the largest xi."""
    def stretch(setup, x, omega):
        s = original(setup, x, omega)
        lower, upper = setup[0], setup[1]
        xi = np.clip(x - upper, 0.0, None) + np.clip(lower - x, 0.0, None)
        several = (xi > 0).sum(axis=-1) >= 2
        largest = np.argmax(xi, axis=-1)
        drop = several[..., None] & (np.arange(3) != largest[..., None])
        return np.where(drop, 1.0 + 0j, s)
    return stretch


INJECTIONS = {
    "no-overlap": lambda mp: mp.setattr(ac, "_stretch", no_overlap(ac._stretch)),
    "sigma-zero": lambda mp: mp.setattr(ac, "_stretch", lambda setup, x, omega: np.ones(x.shape, dtype=complex)),
    "isotropic-lambda": lambda mp: mp.setattr(ac, "_pml_coefficients", lambda s: (
        np.repeat(np.prod(s, axis=-1)[..., None], 3, axis=-1), np.prod(s, axis=-1))),
}


@pytest.mark.slow
@pytest.mark.parametrize("name", list(INJECTIONS))
def test_injection_moves_the_p1_order_outside_the_criterion(monkeypatch, name):
    INJECTIONS[name](monkeypatch)
    series = [errors("pml", 1, m) for m in LEVELS[1]]
    rate = report(f"injection {name}", 1, series)
    assert not within(1, rate), (rate, series)


@pytest.mark.slow
@pytest.mark.parametrize("order", [1, 2])
def test_e_monopole_through_the_box_layer(order):
    series = [level_errors("pml", order, m) for m in LEVELS[order]]
    rate = report("(e)", order, series)
    assert within(order, rate), (rate, series)


# Peak resident memory (bytes) of building and factorizing each level alone, one process per level, at
# the harness commit (Linux x86_64, CPython 3.12, one thread): (kind, order, m) -> (free nodes, bytes).
PEAK_MEMORY = {("control", 1, 1): (56, 80416768), ("control", 1, 2): (485, 83611648),
               ("control", 1, 4): (3971, 140378112), ("control", 2, 1): (485, 82702336),
               ("control", 2, 2): (3971, 156090368), ("control", 2, 3): (13481, 603406336),
               ("pml", 1, 1): (504, 86585344), ("pml", 1, 2): (3348, 132919296),
               ("pml", 1, 4): (24264, 1253449728), ("pml", 2, 1): (3348, 136732672),
               ("pml", 2, 2): (24264, 1646043136), ("pml", 2, 3): (79164, 9654448128)}


def test_every_registered_level_was_measured_below_the_memory_limit():
    levels = {(kind, order, m) for kind in ("control", "pml") for order, ms in LEVELS.items() for m in ms}
    assert set(PEAK_MEMORY) == levels
    assert all(rss <= MEMORY_LIMIT_BYTES for _, rss in PEAK_MEMORY.values())


if __name__ == "__main__":
    if len(sys.argv) == 5 and sys.argv[1] == "memory":
        rss, free = measure_memory(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
        print(f"memory {sys.argv[2]} P{sys.argv[3]} m={sys.argv[4]} free={free} peak_rss_bytes={rss}")
    elif len(sys.argv) == 5 and sys.argv[1] == "errors":
        import json
        e, e_near, worst, location = errors(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
        print(json.dumps([e, e_near, worst, [float(v) for v in location]]))
    else:
        raise SystemExit("usage: test_acoustics3d_pml_monopole.py memory|errors <pml|control> <order> <m>")
