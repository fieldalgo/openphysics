# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The long registered cases of galerkin.species_transport3d, judged by hand outside required CI.

Each command runs one registered case with its registered setup and bounds, prints the numbers with "met" or
"not met" and asserts nothing. These runs are the judgment; the tests keep a short case where the registration names
one (S2a at n = 8). The judged numbers and times are on docs/packages/galerkin/species_transport3d.md (Validation).

    python studies/species_transport3d_long_cases.py s2a          # S2a square duct, n = 8, 16, 24
    python studies/species_transport3d_long_cases.py s2b          # S2b round tube, nr = 4, 8, 12
    python studies/species_transport3d_long_cases.py s7c          # S7c about 1,000,000 unknowns by GMRES
    python studies/species_transport3d_long_cases.py s3c-inlet    # S3c with inlet values (post hoc, a diagnostic)
    python studies/species_transport3d_long_cases.py i1-posthoc   # post hoc check P1 for I1 (with and without it)
    python studies/species_transport3d_long_cases.py i3-posthoc   # post hoc check P3 for I3 (with and without it)

The S2 runs also report S4's closure: they are linear (one Newton step); when that step's scaled residual is above
1e-12 the run is repeated with the module's Newton tolerance at 1e-12 for the closure, as S4 requires.
"""
import argparse
import resource
import sys
import time
import warnings

import numpy as np

sys.path[:0] = ["tests/galerkin", "tests/_support"]

from species_transport3d_cases import (S2A_RATE, S2_PECLET, closure_share, decay_rate,  # noqa: E402
                                       engine_inlet_flux, orders, s2a_run, series_against_chebyshev)

from galerkin import species_transport as st  # noqa: E402
from galerkin import species_transport3d as st3  # noqa: E402
from galerkin.mesh3d import Mesh3D, tag_faces_by_node_sets  # noqa: E402


def verdict(ok):
    return "met" if ok else "not met"


def peak_rss_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6      # Linux reports KiB


def closure_at_tight_tolerance(result, rerun):
    """S4's closure of a linear S2 run: the run's own when its Newton step reached 1e-12, else a rerun's at 1e-12."""
    if result.relative_residual <= 1e-12:
        return closure_share(result.balance["A"]), "the run's own (scaled residual <= 1e-12)"
    saved = st3.NEWTON_TOLERANCE
    st3.NEWTON_TOLERANCE = 1e-12
    try:
        return closure_share(rerun().balance["A"]), "rerun at Newton 1e-12"
    finally:
        st3.NEWTON_TOLERANCE = saved


def s2a():
    misses = []
    for n in (8, 16, 24):
        check = series_against_chebyshev(n)
        t0 = time.time()
        rate, info = s2a_run(n)
        elapsed = time.time() - t0
        miss = abs(rate - S2A_RATE) / S2A_RATE
        misses.append(miss)
        result = info["result"]
        closure, how = closure_at_tight_tolerance(result, lambda n=n: s2a_run(n)[1]["result"])
        print(f"S2a n = {n}: {info['mesh'].nodes.shape[0]} nodes, series against Chebyshev {check:.1e} "
              f"(<= 1e-10: {verdict(check <= 1e-10)}), rate {rate:.4f} against {S2A_RATE}, miss {miss:.3%}; path "
              f"{result.linear_solver}, cell Peclet {result.maximum_cell_peclet_number:.1f}, closure {closure:.1e} "
              f"({how}; <= 1e-10: {verdict(closure <= 1e-10)}); {elapsed:.0f} s, peak RSS {peak_rss_gb():.2f} GB",
              flush=True)
    print(f"S2a: within 1.0% at n = 24: {verdict(misses[-1] <= 0.01)}; the error falls from 8 to 16 to 24: "
          f"{verdict(misses[0] > misses[1] > misses[2])}")


# ---- S2b ----------------------------------------------------------------------------------------------------

def graetz_eigenvalue():
    """The first root of M(1/2 - lambda/4, 1, lambda) (the round tube's Graetz eigenvalue), by Brent's method."""
    from scipy.optimize import brentq
    from scipy.special import hyp1f1
    root = brentq(lambda lam: hyp1f1(0.5 - lam / 4, 1.0, lam), 2.0, 3.5, xtol=1e-14, rtol=1e-15)
    bracket = hyp1f1(0.5 - (root - 1e-8) / 4, 1.0, root - 1e-8) * hyp1f1(0.5 - (root + 1e-8) / 4, 1.0, root + 1e-8)
    return root, bracket < 0


def quarter_tube(nr, radius, length, layers):
    """A quarter of a round tube along z: rings k = 1..nr of 2k + 1 nodes (tests/galerkin/creep3d_cylinder_cases.py),
    extruded in ``layers`` layers, prisms in 3 tetrahedra; face tags z0 (inlet), z1 (outlet), wall, x0 and y0
    (symmetry planes). Returns (mesh, the cross-section's triangles, the nodes per layer)."""
    points, rings = [(0.0, 0.0)], [[0]]
    for k in range(1, nr + 1):
        ring = []
        for j in range(2 * k + 1):
            angle = 0.5 * np.pi * j / (2 * k)
            r = radius * k / nr
            ring.append(len(points))
            points.append((0.0 if j == 2 * k else r * np.cos(angle), 0.0 if j == 0 else r * np.sin(angle)))
        rings.append(ring)
    triangles = []
    for k in range(1, nr + 1):
        inner, outer = rings[k - 1], rings[k]
        if len(inner) == 1:
            triangles += [(inner[0], outer[j], outer[j + 1]) for j in range(len(outer) - 1)]
            continue
        i = j = 0
        ai, ao = np.linspace(0, 1, len(inner)), np.linspace(0, 1, len(outer))
        while i < len(inner) - 1 or j < len(outer) - 1:
            if j < len(outer) - 1 and (i == len(inner) - 1 or ao[j + 1] <= ai[i + 1]):
                triangles.append((inner[i], outer[j], outer[j + 1]))
                j += 1
            else:
                triangles.append((inner[i], outer[j], inner[i + 1]))
                i += 1
    xy = np.array(points)
    m = len(xy)
    z = np.linspace(0.0, length, layers + 1)
    nodes = np.vstack([np.column_stack([xy, np.full(m, zk)]) for zk in z])
    tets = []
    for layer in range(layers):
        lo, hi = layer * m, (layer + 1) * m
        for tri in triangles:
            a, b, c = sorted(tri)
            tets += [(a + lo, b + lo, c + lo, c + hi), (a + lo, b + lo, b + hi, c + hi), (a + lo, a + hi, b + hi, c + hi)]
    tets = np.array(tets)
    p = nodes[tets]
    vol = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0])
    flip = vol < 0
    tets[flip, 0], tets[flip, 1] = tets[flip, 1].copy(), tets[flip, 0].copy()
    mesh = Mesh3D(nodes, tets)
    r = np.hypot(nodes[:, 0], nodes[:, 1])
    tol = 1e-9 * radius
    sets = {"z0": np.flatnonzero(nodes[:, 2] < tol * length), "z1": np.flatnonzero(nodes[:, 2] > length * (1 - 1e-12)),
            "wall": np.flatnonzero(r > radius - tol), "x0": np.flatnonzero(np.abs(nodes[:, 0]) < tol),
            "y0": np.flatnonzero(np.abs(nodes[:, 1]) < tol)}
    faces = tag_faces_by_node_sets(mesh, sets)
    mesh = Mesh3D(nodes, tets, tagged_faces=faces).check()
    return mesh, np.array(triangles), m


def _plane_mixing(mesh, triangles, per_layer, layers, w, c):
    xy = mesh.nodes[:per_layer, :2]
    p = xy[triangles]
    e1, e2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    area = 0.5 * np.abs(e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0])
    zs, theta = [], []
    for layer in range(layers + 1):
        ids = triangles + layer * per_layer
        wf, cf = w[ids], c[ids]
        num = area / 12.0 * ((wf * cf).sum(1) + wf.sum(1) * cf.sum(1))   # int w c dA, P1 x P1 exact
        zs.append(float(mesh.nodes[layer * per_layer, 2]))
        theta.append(float(num.sum() / (area / 3.0 * wf.sum(1)).sum()))    # over int w dA
    return np.array(zs), np.array(theta), float(area.sum())


def s2b_run(nr, radius=0.5):
    diameter = 2 * radius
    length = 0.16 * diameter * S2_PECLET
    layers = 16 * nr
    mesh, triangles, per_layer = quarter_tube(nr, radius, length, layers)
    r2 = (mesh.nodes[:, 0] ** 2 + mesh.nodes[:, 1] ** 2) / radius ** 2
    w = 2.0 * np.clip(1.0 - r2, 0.0, None)                                # 2 u_mean (1 - r^2/R^2), u_mean = 1 m/s
    velocity = np.zeros((mesh.nodes.shape[0], 3))
    velocity[:, 2] = w
    flux = engine_inlet_flux(mesh, velocity, "z0")
    inlet = mesh.tagged_faces["z0"]
    p = mesh.nodes[inlet]
    area = float(0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum())
    D = (flux / area) * diameter / S2_PECLET
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", st.CellPecletWarning)
        result = st3.solve_species_transport_3d(
            mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=D)], advection_velocity=velocity,
            prescribed_concentration={"z0": {"A": 1.0}, "wall": {"A": 0.0}})
    zs, theta, section = _plane_mixing(mesh, triangles, per_layer, layers, w, result.concentration["A"])
    rate = decay_rate(zs / (diameter * S2_PECLET), theta)
    defect = (np.pi * radius ** 2 / 4 - section) / (np.pi * radius ** 2 / 4)
    return rate, result, mesh, defect


def s2b():
    lam, bracketed = graetz_eigenvalue()
    target = 2 * lam ** 2
    print(f"S2b: Graetz eigenvalue {lam:.10f} (root bracketed to 1e-8: {verdict(bracketed)}; Brown 1960: 2.7044, "
          f"difference {abs(lam - 2.7044):.1e}); rate 2 lambda^2 = {target:.5f} (registered 14.627)", flush=True)
    misses = []
    for nr in (4, 8, 12):
        t0 = time.time()
        rate, result, mesh, defect = s2b_run(nr)
        miss = abs(rate - 14.627) / 14.627
        misses.append(miss)
        closure, how = closure_at_tight_tolerance(result, lambda nr=nr: s2b_run(nr)[1])
        print(f"S2b nr = {nr}: {mesh.nodes.shape[0]} nodes, rate {rate:.4f} against 14.627, miss {miss:.3%}; polygonal "
              f"wall area defect {defect:.3%}; path {result.linear_solver}, closure {closure:.1e} ({how}; <= 1e-10: "
              f"{verdict(closure <= 1e-10)}); {time.time() - t0:.0f} s, peak RSS {peak_rss_gb():.2f} GB", flush=True)
    print(f"S2b: within 1.0% at nr = 12: {verdict(misses[-1] <= 0.01)}; the error falls from 4 to 8 to 12: "
          f"{verdict(misses[0] > misses[1] > misses[2])}")


# ---- S7c ----------------------------------------------------------------------------------------------------

def s7c(n=99):
    """S7c as judged (killed at 13.3 GB). The engine now refuses it before assembly (estimated 18 GB, above
    MAX_ESTIMATED_MEMORY); the judged run is reproduced with the limit raised."""
    st3.MAX_ESTIMATED_MEMORY = float("inf")
    from galerkin.mesh3d import box_mesh
    from species_transport3d_cases import first_order
    t0 = time.time()
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    result = st3.solve_species_transport_3d(
        mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=2.5e-3)], reactions=[first_order(k=10.0)],
        advection_velocity=(1.0, 0.0, 0.0), stabilization="supg", linear_solver="gmres",
        mass_transfer={"x0": {"A": st.MassTransfer(mass_transfer_coefficient=1.0, bulk_concentration=1.0)}})
    elapsed = time.time() - t0
    rss = peak_rss_gb()
    print(f"S7c: {mesh.nodes.shape[0]} unknowns by GMRES, Newton {result.iteration_count}, closure "
          f"{closure_share(result.balance['A']):.1e}, minimum {result.minimum_concentration['A']:.3g}; {elapsed:.0f} s, "
          f"peak RSS {rss:.2f} GB (<= 8 GB: {verdict(rss <= 8.0)})")


# ---- S3c with inlet values (post hoc) -------------------------------------------------------------------------

def s3c_inlet():
    """Post hoc, a diagnostic of S3c's miss, not a gate: the same equation, velocity, levels and steps, with a
    manufactured solution whose time variation vanishes on the inflow faces x0 and y0, where it is prescribed."""
    import sympy as sym
    import species_transport3d_cases as c
    from galerkin.mesh3d import box_mesh
    x, y, z, t = sym.symbols("x y z t", real=True)
    speed = c.s3c_speed()
    f = 1 + sym.sin(c.S3_OMEGA * t) / 2
    g = 1 + 0.5 * sym.sin(sym.pi * x) * sym.cos(sym.pi * y / 2) * sym.cos(sym.pi * z / 3) + 0.2 * x
    a = g * (1 + x * y * (f - 1))
    u = sym.Matrix(c.varying_velocity(speed)(sym, x, t))
    grad = sym.Matrix([sym.diff(a, s) for s in (x, y, z)])
    flux = sym.Matrix(c.D0.tolist()) * grad
    div = sum(sym.diff(flux[k], s) for k, s in enumerate((x, y, z)))

    def lam(e):
        return sym.lambdify((x, y, z, t), e, "numpy")
    exact, source = lam(a), lam(sym.diff(a, t) + (u.T * grad)[0] - div + a)
    fluxes = {tag: lam(sum(flux[k] * nrm[k] for k in range(3))) for tag, nrm in c.OUTWARD.items()
              if tag not in ("x0", "y0")}
    at = c.Manufactured._at
    errors = []
    for n in c.S3C_LEVELS:
        mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
        r = st3.solve_species_transport_3d(
            mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=c.D0)], reactions=[c.first_order(k=1.0)],
            advection_velocity=c.varying_velocity_callback(speed),
            prescribed_concentration={tag: {"A": lambda p: exact(p[:, 0], p[:, 1], p[:, 2], 0.0) + 0 * p[:, 0]}
                                      for tag in ("x0", "y0")},
            inward_species_flux={tag: {"A": (lambda f: lambda p, time: at(p, time, f))(ff)} for tag, ff in fluxes.items()},
            species_source_density={"A": lambda p, time: at(p, time, source)},
            initial_concentration={"A": lambda p: exact(p[:, 0], p[:, 1], p[:, 2], 0.0) + 0 * p[:, 0]},
            stabilization="supg", time_stepping="fixed", time=np.linspace(0.0, c.S3_PERIOD, 2 * n + 1))
        errors.append(c.l2_error(mesh, r.states[-1].concentration["A"],
                                 lambda p: exact(p[..., 0], p[..., 1], p[..., 2], c.S3_PERIOD) + 0 * p[..., 0]))
    print(f"S3c with inlet values (post hoc diagnostic): errors {errors}, orders {orders(errors)}")


# ---- post hoc checks for the injections I1 and I3 (registered after their runs, labelled post hoc) -------------------

def p1_order(inject=False):
    """P1, post hoc (registered 2026-12-23 after I1 went undetected, before this check's first run): the transient
    spatial order with SUPG on an advection-dominated case whose time derivative is as large as its advection: a wave
    c = 1 + x^2 y sin(2 pi x - omega t), omega = 2 pi U, carried by u = U (1 + 0.5 sin(pi t / T)) (1, 0.5 x, 0), U = 4 m/s,
    D = D0 / 100, k = 1 1/s, T = 0.25 s; c = 1 prescribed on the inflow faces x0 and y0 (where it does not change), the
    exact fluxes elsewhere; n = 4, 8, 16, dt = T/(2n); cell Peclet number estimated before the run 25 to 37 (n = 4)
    down to 6 to 9 (n = 16) along x, reported after it 39.9, 20.2 and 10.1.
    Rule: the check is valid when the shipped engine's L2 orders are >= 1.85 on both pairs; I1 is detected when, with
    the SUPG mass term dropped, an order is below 1.85."""
    import sympy as sym
    import species_transport3d_cases as c
    from galerkin.mesh3d import box_mesh
    speed, period = 4.0, 0.25
    D = c.D0 / 100.0
    x, y, z, t = sym.symbols("x y z t", real=True)
    omega = 2 * sym.pi * speed
    a = 1 + x ** 2 * y * sym.sin(2 * sym.pi * x - omega * t)
    amp = speed * (1 + 0.5 * sym.sin(sym.pi * t / period))
    u = sym.Matrix([amp, amp * 0.5 * x, 0 * x])
    grad = sym.Matrix([sym.diff(a, s_) for s_ in (x, y, z)])
    flux = sym.Matrix(D.tolist()) * grad
    div = sum(sym.diff(flux[k], s_) for k, s_ in enumerate((x, y, z)))

    def lam(e):
        return sym.lambdify((x, y, z, t), e, "numpy")
    exact, source = lam(a), lam(sym.diff(a, t) + (u.T * grad)[0] - div + a)
    fluxes = {tag: lam(sum(flux[k] * nrm[k] for k in range(3))) for tag, nrm in c.OUTWARD.items()
              if tag not in ("x0", "y0")}
    at = c.Manufactured._at

    def velocity(X, Y, Z, T):
        v = speed * (1 + 0.5 * np.sin(np.pi * T / period))
        return np.stack([v + 0 * X, v * 0.5 * X, 0 * X], axis=-1)
    saved = st3._Problem.supg_mass
    if inject:
        st3._Problem.supg_mass = lambda self, tau, time: np.zeros((self.S, self.T, 4, 4))
    try:
        errors, peclet = [], []
        for n in (4, 8, 16):
            mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
            r = st3.solve_species_transport_3d(
                mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=D)], reactions=[c.first_order(k=1.0)],
                advection_velocity=velocity, prescribed_concentration={"x0": {"A": 1.0}, "y0": {"A": 1.0}},
                inward_species_flux={tag: {"A": (lambda f: lambda p, time: at(p, time, f))(ff)} for tag, ff in fluxes.items()},
                species_source_density={"A": lambda p, time: at(p, time, source)},
                initial_concentration={"A": lambda p: exact(p[:, 0], p[:, 1], p[:, 2], 0.0) + 0 * p[:, 0]},
                stabilization="supg", time_stepping="fixed", time=np.linspace(0.0, period, 2 * n + 1))
            errors.append(c.l2_error(mesh, r.states[-1].concentration["A"],
                                     lambda p: exact(p[..., 0], p[..., 1], p[..., 2], period) + 0 * p[..., 0]))
            peclet.append(max(s_.maximum_cell_peclet_number for s_ in r.states[1:]))
    finally:
        st3._Problem.supg_mass = saved
    return errors, orders(errors), peclet


def i1_posthoc():
    shipped = p1_order(False)
    injected = p1_order(True)
    valid = bool(np.all(shipped[1] >= 1.85))
    print(f"P1 (post hoc) shipped: errors {shipped[0]}, orders {shipped[1]}, cell Peclet {shipped[2]}; valid "
          f"(orders >= 1.85): {verdict(valid)}")
    print(f"P1 (post hoc) with I1: errors {injected[0]}, orders {injected[1]}; I1 detected (an order < 1.85): "
          f"{'yes' if bool(np.any(injected[1] < 1.85)) else 'no'}")


def i3_posthoc():
    """P3, post hoc (registered 2026-12-23 after I3 went undetected, before this check's first run): S7b's case
    (n = 38, 59,319 unknowns) by GMRES. I3 is detected when, with the ILU's fill factor 1, the run takes more than
    twice the GMRES inner iterations of the shipped ILU (fill factor 15)."""
    sys.path[:0] = ["tests/galerkin"]
    from test_species_transport3d_gmres import s7_run
    counts = {}
    original = st3._Krylov.solve

    def counted(self, rhs):
        before = self.iterations
        out = original(self, rhs)
        counts["inner"] = counts.get("inner", 0) + self.iterations - before
        return out
    st3._Krylov.solve = counted
    saved = st3.ILU_FILL_FACTOR
    try:
        result = {}
        for fill in (15, 1):
            counts.clear()
            st3.ILU_FILL_FACTOR = fill
            t0 = time.time()
            s7_run(38, "gmres")
            result[fill] = (counts.get("inner", 0), time.time() - t0)
    finally:
        st3._Krylov.solve = original
        st3.ILU_FILL_FACTOR = saved
    detected = result[1][0] > 2 * result[15][0]
    print(f"P3 (post hoc): inner GMRES iterations, shipped ILU {result[15][0]} ({result[15][1]:.1f} s), fill factor 1 "
          f"{result[1][0]} ({result[1][1]:.1f} s); I3 detected (more than twice): {'yes' if detected else 'no'}")


COMMANDS = {"s2a": s2a, "s2b": s2b, "s7c": s7c, "s3c-inlet": s3c_inlet, "i1-posthoc": i1_posthoc,
            "i3-posthoc": i3_posthoc}

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("case", choices=sorted(COMMANDS))
    COMMANDS[parser.parse_args().case]()
