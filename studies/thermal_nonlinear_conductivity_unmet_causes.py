# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Causes of the k(T) heat misses N1, N2, N4, N7, M7, T4 and X3 (docs/packages/galerkin/thermal_nonlinear_conductivity.md).

A study run after the results, with its rules fixed before the runs: it prints the numbers the page quotes and
asserts nothing. Run from the repository root, one subcommand at a time:

    python studies/thermal_nonlinear_conductivity_unmet_causes.py r0     # reproduce the page's numbers
    python studies/thermal_nonlinear_conductivity_unmet_causes.py n      # N1, N2, N4: meshes and the solve
    python studies/thermal_nonlinear_conductivity_unmet_causes.py quad   # N7, M7: Taylor test, constants
    python studies/thermal_nonlinear_conductivity_unmet_causes.py t4     # T4: the stopping rule
    python studies/thermal_nonlinear_conductivity_unmet_causes.py x3     # X3: midpoint and end source

The shared Newton loop (galerkin._heat_newton.newton) is wrapped within this process only, to record each
iterate, its normalized residual and the solve's own residual, tangent and correction callables; nothing in
the product changes.
"""
import math
import sys

import numpy as np

sys.path.insert(0, "tests/galerkin")

import galerkin._heat_newton as heat_newton  # noqa: E402
import galerkin.thermal as thermal  # noqa: E402
import galerkin.transient_heat as transient_heat  # noqa: E402
from galerkin.mesh import rectangle_mesh  # noqa: E402
from galerkin.mesh3d import box_mesh  # noqa: E402
from galerkin.thermal import ThermalConductivityModel, solve_steady_heat  # noqa: E402
from galerkin.thermal3d import solve_steady_heat_3d  # noqa: E402
from galerkin.transient_heat3d import solve_transient_heat_3d  # noqa: E402

K0, B, T0, C = 10.0, 2e-3, 300.0, 1e6
LINEAR = ThermalConductivityModel(lambda t: K0*(1+B*(t-T0)), (200.0, 900.0),
                                  derivative=lambda t: np.full_like(t, K0*B))
EXPONENTIAL = ThermalConductivityModel(lambda t: K0*np.exp(B*(t-T0)), (200.0, 900.0),
                                       derivative=lambda t: K0*B*np.exp(B*(t-T0)))
RECORDS = []


def _recording(original):
    def wrapper(offsets, increment, fixed, free, residual_of, solve_increment, scale_of, **kw):
        record = {"offsets": np.array(offsets, dtype=float), "free": np.asarray(free), "iterates": [], "norms": [],
                  "residual_of": residual_of, "solve_increment": solve_increment, "tangent_of": kw["tangent_of"]}

        def residual(u):
            r = residual_of(u)
            record["iterates"].append(np.array(u, dtype=float))
            record["norms"].append(float(np.max(np.abs(r[free])))/scale_of(u) if len(free) else 0.0)
            return r

        u, history = original(offsets, increment, fixed, free, residual, solve_increment, scale_of, **kw)
        record["u"], record["history"] = np.array(u, dtype=float), list(history)
        RECORDS.append(record)
        return u, history
    return wrapper


_ORIGINAL = heat_newton.newton
heat_newton.newton = _recording(_ORIGINAL)
thermal._heat_newton = heat_newton.newton
transient_heat._heat_newton = heat_newton.newton


def kirchhoff_linear(t):
    return K0*((t-T0)+B*(t-T0)**2/2)


def inverse_linear(u):
    return T0+(-1+np.sqrt(1+2*B*u/K0))/B


def kirchhoff_exponential(t):
    return K0*(np.exp(B*(t-T0))-1)/B


def inverse_exponential(u):
    return T0+np.log(1+B*u/K0)/B


def slab(model, nx, ny):
    mesh = rectangle_mesh(1.0, 0.1, nx, ny)
    x = mesh.nodes[:, 0]
    fixed = {**{int(i): 300.0 for i in np.flatnonzero(x == 0)}, **{int(i): 600.0 for i in np.flatnonzero(x == 1.0)}}
    result = solve_steady_heat(mesh, thermal_conductivity=model, prescribed_temperature=fixed)
    if model is LINEAR:
        exact = inverse_linear(kirchhoff_linear(600.0)*x)
    else:
        exact = inverse_exponential(kirchhoff_exponential(600.0)*x)
    return mesh, fixed, result, float(np.max(np.abs(np.asarray(result.temperature)-exact)))/300.0


def shell(nr, nz):
    mesh = rectangle_mesh(0.5, 0.1, nr, nz)
    mesh.nodes[:, 0] += 0.5
    r = mesh.nodes[:, 0]
    fixed = {**{int(i): 600.0 for i in np.flatnonzero(r == 0.5)}, **{int(i): 300.0 for i in np.flatnonzero(r == 1.0)}}
    result = solve_steady_heat(mesh, thermal_conductivity=LINEAR, prescribed_temperature=fixed,
                               coordinate_system="axisymmetric")
    exact = inverse_linear(kirchhoff_linear(600.0)*np.log(r)/np.log(0.5))
    return mesh, fixed, result, float(np.max(np.abs(np.asarray(result.temperature)-exact)))/300.0


def bar(model, m):
    mesh = box_mesh(1.0, 0.2, 0.2, 10*m, 2*m, 2*m)
    x = mesh.nodes[:, 0]
    fixed = {**{int(i): 300.0 for i in np.flatnonzero(x == 0)}, **{int(i): 600.0 for i in np.flatnonzero(x == 1.0)}}
    return solve_steady_heat_3d(mesh, thermal_conductivity=model, prescribed_temperature=fixed)


def orders(errors, ratio=2.0):
    return [math.log(a/b)/math.log(ratio) for a, b in zip(errors, errors[1:])]


def fmt(values, spec=".3g"):
    return "[" + ", ".join(format(v, spec) for v in values) + "]"


def c_residual(history, below):
    pairs = [c/(a*a) for a, c in zip(history, history[1:]) if a < below and c > 1e-14]
    return max(pairs) if pairs else float("nan")


def iterate_errors(record, span):
    final = record["u"]
    return [float(np.max(np.abs(u-final)))/span for u in record["iterates"]]


def c_error(e):
    pairs = [c/(a*a) for a, c in zip(e, e[1:]) if a >= 1e-7 and c > 1e-13]
    return max(pairs) if pairs else float("nan")


def q_ratio(e):
    pairs = [c/a for a, c in zip(e, e[1:]) if a >= 1e-7 and c > 1e-13]
    return pairs[-1] if pairs else float("nan")


def taylor(record, seed=7):
    """Remainders |R(u + eps d) - R(u) - eps J d| on the free nodes, max|d| = 1 K, with J d from the solve's
    own correction (J d = -w on the free nodes for d = solve_increment(tangent, w)); and the rounding floor."""
    rng = np.random.default_rng(seed)
    u, free = record["u"], record["free"]
    residual_of, solve_increment = record["residual_of"], record["solve_increment"]
    tangent = record["tangent_of"](u+record["offsets"])
    w = np.zeros_like(u)
    w[free] = rng.standard_normal(len(free))
    d = solve_increment(tangent, w)
    size = float(np.max(np.abs(d)))
    d, w = d/size, w/size
    base = residual_of(u)
    floor = 0.0
    for _ in range(8):
        noisy = np.where(rng.random(len(u)) < 0.5, np.nextafter(u, np.inf), np.nextafter(u, -np.inf))
        floor = max(floor, float(np.max(np.abs(residual_of(noisy)[free]-base[free]))))
    rows = []
    for eps in (1e-4, 1e-3, 1e-2, 1e-1):
        remainder = float(np.max(np.abs(residual_of(u+eps*d)[free]-base[free]+eps*w[free])))
        rows.append((eps, remainder))
    kept = [(e, r) for e, r in rows if r > 100*floor]
    slope = (np.polyfit(np.log10([e for e, _ in kept]), np.log10([r for _, r in kept]), 1)[0]
             if len(kept) >= 3 else float("nan"))
    return rows, floor, slope


# ----------------------------------------------------------------------------- R0

def r0():
    for name, model in (("N1", LINEAR), ("N2", EXPONENTIAL)):
        errors, constants = [], []
        for n in (8, 16, 32, 64):
            _, _, result, error = slab(model, n, 2)
            errors.append(error)
            constants.append(c_residual(result.newton_residuals, 1e-2))
        print(f"R0-{name}: errors {fmt(errors)} orders {fmt(orders(errors))} C_r {fmt(constants, '.4g')}")
    errors = [shell(n, 2)[3] for n in (8, 16, 32, 64)]
    print(f"R0-N4: errors {fmt(errors)} orders {fmt(orders(errors))}")
    from test_crosscheck_skfem_thermal_nonlinear_k import _problem
    mesh, _, kw = _problem(True)
    result = solve_steady_heat(mesh, **kw)
    print(f"R0-N7 N5 with radiation: C_r {c_residual(result.newton_residuals, 1e-2):.4g}")
    constants = [c_residual(bar(LINEAR, m).newton_residuals, 1e-3) for m in (1, 2, 4, 8)]
    print(f"R0-M7 M1 m = 1, 2, 4, 8: C_r {fmt(constants, '.5g')}")
    from test_transient_heat_nonlinear_conductivity import rectangle_problem
    constant = ThermalConductivityModel(lambda t: np.full_like(t, K0), (200.0, 900.0),
                                        derivative=lambda t: np.zeros_like(t))
    result = rectangle_problem(constant)
    first = result.newton_residuals[0]
    print(f"R0-T4: first step {fmt(first, '.2g')}, corrections {len(first)-1}; "
          f"later {sorted({len(h)-1 for h in result.newton_residuals[1:]})}")
    d, _ = x3_series("model", "mid", (8, 16, 32, 64))
    print(f"R0-X3: d {fmt(d, '.3g')} K, orders {fmt(orders(d))}")
    errors = [slab(LINEAR, n, n//5)[3] for n in (10, 20, 40, 80)]
    print(f"R0-S: N1 (n, n/5) errors {fmt(errors)} orders {fmt(orders(errors))}")


# ----------------------------------------------------------------------------- U-N

def own_planar(mesh, fixed, model):
    """An independent assembly of the planar P1 discretization with k on the triangle mean, and its own
    Newton loop on the free nodes (exact tangent), iterated until the residual stops falling."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    p, tri = mesh.nodes, np.asarray(mesh.triangles)
    n = len(p)
    a, b, c = p[tri[:, 0]], p[tri[:, 1]], p[tri[:, 2]]
    area = 0.5*np.abs((b[:, 0]-a[:, 0])*(c[:, 1]-a[:, 1])-(b[:, 1]-a[:, 1])*(c[:, 0]-a[:, 0]))
    grads = np.empty((len(tri), 3, 2))
    for i, (j, k) in enumerate(((1, 2), (2, 0), (0, 1))):
        e = p[tri[:, k]]-p[tri[:, j]]
        grads[:, i] = np.stack([-e[:, 1], e[:, 0]], axis=1)/(2*area[:, None])
    orient = np.sign((b[:, 0]-a[:, 0])*(c[:, 1]-a[:, 1])-(b[:, 1]-a[:, 1])*(c[:, 0]-a[:, 0]))
    grads *= orient[:, None, None]
    unit = area[:, None, None]*np.einsum("tad,tbd->tab", grads, grads)
    rows, cols = np.repeat(tri, 3, axis=1).ravel(), np.tile(tri, (1, 3)).ravel()
    fixed_nodes = np.array(sorted(fixed))
    free = np.setdiff1d(np.arange(n), fixed_nodes)
    t = np.full(n, 450.0)
    t[fixed_nodes] = [fixed[i] for i in fixed_nodes]
    best = np.inf
    for _ in range(60):
        mean = t[tri].mean(axis=1)
        k, dk = model.evaluate(mean), model.derivative(mean)
        flux = np.einsum("tab,tb->ta", unit, t[tri])
        r = np.zeros(n)
        np.add.at(r, tri, k[:, None]*flux)
        local = k[:, None, None]*unit+(dk/3)[:, None, None]*flux[:, :, None]*np.ones((1, 1, 3))
        jac = coo_matrix((local.ravel(), (rows, cols)), shape=(n, n)).tocsr()
        norm = float(np.max(np.abs(r[free])))
        if norm >= best and norm < 1e-6:
            break
        best = min(best, norm)
        t[free] -= spsolve(jac[free][:, free].tocsc(), r[free])
    return t


def n():
    print("E-Na: refinement in every direction, (n, n/5)")
    for name, run in (("N1", lambda nx, ny: slab(LINEAR, nx, ny)), ("N2", lambda nx, ny: slab(EXPONENTIAL, nx, ny)),
                      ("N4", shell)):
        errors = [run(nx, nx//5)[3] for nx in (10, 20, 40, 80)]
        o = orders(errors)
        print(f"  {name}: errors {fmt(errors)} orders {fmt(o)} (H: last two >= 1.8; R1: last <= 1.2)")
    print("E-Nb: y only, (64, m)")
    for name, run in (("N1", lambda nx, ny: slab(LINEAR, nx, ny)), ("N2", lambda nx, ny: slab(EXPONENTIAL, nx, ny)),
                      ("N4", shell)):
        errors = [run(64, m)[3] for m in (2, 4, 8, 16)]
        print(f"  {name}: errors {fmt(errors)} ratio m16/m2 {errors[-1]/errors[0]:.3f} (H <= 0.25)")
    print("E-Nc: the solve against an independent assembly, (64, 2)")
    for name, model in (("N1", LINEAR), ("N2", EXPONENTIAL)):
        mesh, fixed, result, _ = slab(model, 64, 2)
        own = own_planar(mesh, fixed, model)
        gap = float(np.max(np.abs(own-np.asarray(result.temperature))))/300.0
        print(f"  {name}: max difference {gap:.2e} dT (H <= 1e-11; R2 > 1e-11)")
    RECORDS.clear()
    shell(64, 2)
    record = RECORDS[-1]
    u = record["u"]
    d = record["solve_increment"](record["tangent_of"](u+record["offsets"]), record["residual_of"](u))
    print(f"  N4: one more correction from the returned state changes T by {np.max(np.abs(d))/300.0:.2e} dT "
          f"(H <= 1e-12)")


# ----------------------------------------------------------------------------- U-N7, U-M7

def quad():
    from test_crosscheck_skfem_thermal_nonlinear_k import _problem
    cases = [(f"N1 n={nx}", lambda nx=nx: slab(LINEAR, nx, 2), 300.0, 1e-2) for nx in (8, 16, 32, 64)]
    cases += [("N2 n=64", lambda: slab(EXPONENTIAL, 64, 2), 300.0, 1e-2)]
    mesh, fixed, kw = _problem(True)
    cases += [("N5 radiation", lambda: (None, None, solve_steady_heat(mesh, **kw)), None, 1e-2)]
    cases += [(f"M1 m={m}", lambda m=m: (None, None, bar(LINEAR, m)), 300.0, 1e-3) for m in (1, 2, 4, 8)]
    for name, run, span, below in cases:
        RECORDS.clear()
        out = run()
        result = out[2]
        record = RECORDS[-1]
        if span is None:
            temperature = np.asarray(result.temperature)
            span = float(temperature.max()-temperature.min())
        e = iterate_errors(record, span)
        rows, floor, slope = taylor(record)
        print(f"  {name}: C_r {c_residual(result.newton_residuals, below):.4g}, e {fmt(e, '.2e')}, "
              f"C_e {c_error(e):.3g}, q {q_ratio(e):.2e}, span {span:.1f} K")
        print(f"    Taylor floor {floor:.2e}; remainders " + ", ".join(f"{eps:.0e}: {r:.2e}" for eps, r in rows)
              + f"; slope {slope:.3f} (H in [1.9, 2.1]; R1 <= 1.5)")


# ----------------------------------------------------------------------------- U-T4

def replay(norms):
    for i in range(1, len(norms)):
        if norms[i] == 0.0 or (norms[i] <= heat_newton.STAGNATION_ACCEPT and norms[i] > norms[i-1]/2):
            return i
    return len(norms)-1


def t4():
    from galerkin.mesh import rectangle_mesh as rect
    from galerkin.transient_heat import solve_transient_heat
    constant = ThermalConductivityModel(lambda t: np.full_like(t, K0), (200.0, 900.0),
                                        derivative=lambda t: np.zeros_like(t))
    mesh = rect(1.0, 0.5, 16, 8)
    fixed = {int(i): T0 for i in np.flatnonzero(mesh.nodes[:, 0] == 0)}
    counts = {}
    worst_change, worst_floor, mismatches = 0.0, 0.0, 0
    for dt in np.round(np.arange(95.0, 105.01, 0.5), 10):
        RECORDS.clear()
        times = np.arange(0.0, 1001.0, 100.0) if dt == 100.0 else dt*np.arange(11)
        result = solve_transient_heat(mesh, thermal_conductivity=constant, volumetric_heat_capacity=C, time=times,
                                      initial_temperature=np.full(len(mesh.nodes), T0), prescribed_temperature=fixed,
                                      heat_source_density=5e3, convection={"right": (20.0, 280.0)})
        for step, record in enumerate(RECORDS):
            norms = record["norms"]
            taken = len(norms)-1
            mismatches += replay(norms) != taken
            temps = [u+record["offsets"] for u in record["iterates"]]
            scale = float(np.max(np.abs(temps[-1])))
            for k in range(1, taken):
                worst_change = max(worst_change, float(np.max(np.abs(temps[k+1]-temps[k])))/scale)
                worst_floor = max(worst_floor, norms[k])
            if step == 0:
                counts[float(dt)] = (taken, fmt(norms, ".2g"))
    for dt, (taken, norms) in counts.items():
        print(f"  dt={dt:6.1f}: first step {taken} corrections, normalized residuals {norms}")
    print(f"  replay mismatches {mismatches} (H: 0); largest change after the first correction "
          f"{worst_change:.2e} max|T| (H <= 1e-13; R1 > 1e-12); largest residual before an extra correction "
          f"{worst_floor:.2e} (H < 1e-14)")


# ----------------------------------------------------------------------------- U-X3

def x3_case(n, steps, k_model, where):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    cx, cy, cz = mesh.nodes[mesh.tets].mean(axis=1).T
    sx, sy, sz = np.sin(np.pi*cx), np.sin(np.pi*cy), np.sin(np.pi*cz)
    times = np.linspace(0.0, 400.0, steps+1)
    shift = 0.0 if where == "mid" else 0.5*(times[1]-times[0])

    def amplitude(t):
        return 50*(1+np.sin(t/200))

    def rate(t):
        return 50*np.cos(t/200)/200

    def source(midpoint):
        t = midpoint+shift
        a, s = amplitude(t), sx*sy*sz
        if k_model == "constant":
            return C*rate(t)*s+K0*3*np.pi**2*a*s
        gradient2 = (a*np.pi)**2*((np.cos(np.pi*cx)*sy*sz)**2+(sx*np.cos(np.pi*cy)*sz)**2+(sx*sy*np.cos(np.pi*cz))**2)
        k = K0*np.exp(B*(a*s))
        return C*rate(t)*s-B*k*gradient2+k*3*np.pi**2*a*s

    x, y, z = mesh.nodes.T
    boundary = np.flatnonzero(np.any((mesh.nodes == 0) | (mesh.nodes == 1.0), axis=1))
    result = solve_transient_heat_3d(mesh, thermal_conductivity=EXPONENTIAL if k_model == "model" else K0,
                                     volumetric_heat_capacity=C, time=times,
                                     initial_temperature=T0+amplitude(0.0)*np.sin(np.pi*x)*np.sin(np.pi*y)*np.sin(np.pi*z),
                                     prescribed_temperature={int(i): T0 for i in boundary}, heat_source_density=source)
    centre = int(np.flatnonzero(np.all(np.isclose(mesh.nodes, 0.5), axis=1))[0])
    return np.asarray(result.temperature[-1]), centre


def x3_series(k_model, where, ladder):
    finals = [x3_case(8, s, k_model, where) for s in ladder]
    d = [float(np.max(np.abs(a-b))) for (a, _), (b, _) in zip(finals, finals[1:])]
    signed = [float(a[c]-b[c]) for (a, c), (b, _) in zip(finals, finals[1:])]
    return d, signed


def x3():
    ladder = tuple(8*2**i for i in range(8))          # 400/8 ... 400/1024 s
    steps = np.array([400.0/s for s in ladder[:-1]])
    lam = 3*np.pi**2*K0/C
    print(f"  theory (linear): |alpha_mid/alpha_end| ~ lambda 200 s = {lam*200:.3f}")
    alphas = {}
    for k_model in ("model", "constant"):
        for where in ("mid", "end"):
            d, signed = x3_series(k_model, where, ladder)
            o = orders(d)
            design = np.column_stack([steps/2, 0.75*steps**2])
            weights = 1.0/np.abs(np.array(signed))
            coef, *_ = np.linalg.lstsq(design*weights[:, None], np.array(signed)*weights, rcond=None)
            alphas[(k_model, where)] = coef[0]
            print(f"  {k_model} {where}: d {fmt(d, '.3g')} K; orders {fmt(o, '.3f')}; centre differences "
                  f"{fmt(signed, '.3e')}; alpha {coef[0]:.4e} K/s, beta {coef[1]:.4e} K/s^2")
    for k_model in ("model", "constant"):
        ratio = abs(alphas[(k_model, "mid")]/alphas[(k_model, "end")])
        print(f"  {k_model}: |alpha_mid/alpha_end| = {ratio:.4f} (H <= 0.2 for the model)")


if __name__ == "__main__":
    {"r0": r0, "n": n, "quad": quad, "t4": t4, "x3": x3}[sys.argv[1] if len(sys.argv) > 1 else "r0"]()
