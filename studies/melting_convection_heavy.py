# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The heavy tier of the melting-with-convection registration (galerkin.melting_convection): one case per process,
one JSON line appended per case to --out, and the registered verdicts from those lines.

Cases (OPENBLAS_NUM_THREADS=1; each its own process; --smoke runs the case on an unjudged 8 x 8 mesh for 3 steps and
labels its line "smoke", which the verdicts ignore):

    e1 MESH             E1, Case #3 at C* = 1e8, b = 1e-6 (amendment 2), to t4 (MESH: 16g, 32g, 64g or 128)
    e1b MESH            E1 with g = 0 to t2 (80 steps), the conduction-only Neumann problem (amendment 2, section 3)
    dtau DTAU           E1 on 1/64g with another step (5e-5 or 1.25e-5): F's step ladder
    d CSTAR OFFSET      D on 1/32g at one C* and b, delta = 0.01 dT; with --delta, the mushy-width runs
    inject b|c          E1 on 1/32g to t4 with injection (b) (no Darcy term) or (c) (buoyancy sign flipped)
    e3                  octadecane after Okada on the uniform 1/64, to t = 78.7 H^2/nu
    e4                  tin, Case #2, to tau = 4e-3 on the uniform 1/64 (dtau = 1e-5)
    verdicts            the registered verdicts and reports from the lines of --out
    e2 RESULTS          the E2 gate: an independent tool's JSON against the e1 lines of --out

The E2 JSON (keys are tool-agnostic; f_m and the hot-wall heat integral in the units of Case #3, H = 1):

    {"tool": "...", "resolutions": [{"cells": 128, "f_m_t4": ..., "nu_integral_t4": ..., "x_f_half_t4": ...},
                                    {"cells": 256, ...}]}

The judged runs are long (projections from T0 in docs/packages/galerkin/melting_convection.md#cost-t0); nothing
here runs in CI. Record: docs/packages/galerkin/melting_convection.md#validation.
"""
import argparse
import json
import math
import os
import resource
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests" / "galerkin"))

import melting_convection_cases as cases                      # noqa: E402
from galerkin import melting_convection as mc                # noqa: E402

DTAU = cases.DTAU
OUTPUT_STEPS = (20, 80, 240, 400)          # t1 ... t4 at the registered dtau = 2.5e-5: tau 5e-4, 2e-3, 6e-3, 1e-2
FRONT_HEIGHTS = (0.1, 0.25, 0.5, 0.75, 0.9, 1.0)
PROFILE_HEIGHTS = tuple(np.linspace(0.0, 1.0, 41))
SMOKE_N, SMOKE_STEPS = 8, 3
SOLID_SPEED = 1e-2                         # in alpha / H

# registered references (registration section 4.5, appendix; amendment 2)
E1A_REFERENCE, E1A_WIDTH = 0.19727, 0.10   # int_0^t4 Nu dtau, +-10 % (amendment 2, section 2)
E1B_REFERENCE, E1B_WIDTH = 0.062230, 0.01  # 2 lambda sqrt(Fo) at t2, g = 0, +-1 % (amendment 2, section 3)
E1C_MEAN_NU = 17.56                        # the correlation's time-mean Nu over [t3, t4]
E2_RELATIVE, E2_FRONT, E2_SETTLED = 0.03, 0.03, 0.01
E4_NEUMANN, E4_CORRELATION = 0.08930, 0.093984


def correlation_nu(tau, ra=1e7):
    """Gobin & Le Quere 2000, eq. (2), Nu_inf = 0.33 Ra^0.25 (registration appendix)."""
    ninf, c = 0.33 * ra ** 0.25, 1 / math.sqrt(2 * tau)
    return c + (ninf - c) / math.sqrt(1 + 1 / (0.0175 * ra ** 0.75 * tau ** 1.5) ** 2)


# -- measures ------------------------------------------------------------------------------------------------------

def front(nodes, triangles, f, y):
    """x_f(y): the largest x with f_h >= 1/2 on the line at height y, f_h interpolated linearly along the line on
    each triangle it crosses (amendment 2, remark B; no snapping to a node or column). None if f_h < 1/2 on it."""
    p = nodes[triangles]
    ys = p[:, :, 1]
    near = np.flatnonzero((ys.min(axis=1) <= y) & (ys.max(axis=1) >= y))
    best = None
    for t in near:
        points = []
        for a, b in ((0, 1), (1, 2), (2, 0)):
            ya, yb = ys[t, a], ys[t, b]
            fa, fb = f[triangles[t, a]], f[triangles[t, b]]
            if ya == y:
                points.append((p[t, a, 0], fa))
            if (ya - y) * (yb - y) < 0:
                s = (y - ya) / (yb - ya)
                points.append((p[t, a, 0] + s * (p[t, b, 0] - p[t, a, 0]), fa + s * (fb - fa)))
        if not points:
            continue
        points.sort()
        (x1, f1), (x2, f2) = points[0], points[-1]
        if f2 >= 0.5:
            candidate = x2
        elif f1 >= 0.5:
            candidate = x1 + (0.5 - f1) / (f2 - f1) * (x2 - x1)
        else:
            continue
        best = candidate if best is None else max(best, candidate)
    return None if best is None else float(best)


def _square(label, smoke):
    """The mesh of a label: 16g, 32g, 64g (graded) or 64, 128 (uniform); 8 x 8 for a smoke run."""
    n, graded = int(label.rstrip("g")), label.endswith("g")
    return cases.square(SMOKE_N if smoke else n, graded=graded)


def _hot_and_weights(mesh, result):
    hot = np.isin(result.prescribed_node_ids, mesh.boundary["left"])
    return result.prescribed_node_ids[hot], cases.lumped_weights(mesh)


def measures(mesh, result, *, dT, outputs, tau_scale):
    """The reported and judged quantities of a run: f_m at the output steps, Nu(tau) per step (the hot wall's
    consistent reaction over k dT), int Nu dtau with and without the wall-strip correction of amendment 2, section 4
    (sum over the hot-wall nodes of w_i (H_i(0) - H_s), H_s = 0), the time-mean Nu over the last two outputs, the fronts
    and the max_solid_speed."""
    hot, w = _hot_and_weights(mesh, result)
    reaction = result.reaction_heat_rate_per_depth
    index = {int(n): k for k, n in enumerate(result.prescribed_node_ids)}
    columns = [index[int(n)] for n in hot]
    hot_rate = np.array([float(r[result.prescribed_node_ids[columns]].sum()) for r in reaction])
    dt = np.diff(result.time)
    tau = result.time * tau_scale
    nu = hot_rate / dT                                       # k = H = 1
    strip = float(np.sum(w[hot] * result.volumetric_enthalpy[0][hot]))
    cumulative = np.concatenate([[0.0], np.cumsum(nu * dt * tau_scale)])    # int Nu dtau, reaction only
    out = dict(
        output_steps=list(outputs), output_tau=[float(tau[k]) for k in outputs],
        melted_fraction=[float(result.melted_area[k]) for k in outputs],
        nu_tau=[float(x) for x in tau[1:]], nu=[float(x) for x in nu],
        nu_integral_reaction=[float(cumulative[k]) for k in outputs],
        max_solid_speed=float(np.max(result.max_solid_speed)),
        max_solid_speed_at_outputs=[float(result.max_solid_speed[k]) for k in outputs],
        iterations_per_step=result.iteration_count.tolist())
    # the wall-strip heat in the units of int Nu dtau: over k dT H, times dtau / dFo = Ste
    out["wall_strip"] = float(strip / dT * tau_scale)
    out["nu_integral"] = [v + out["wall_strip"] for v in out["nu_integral_reaction"]]
    if len(outputs) >= 4 and outputs[3] > outputs[2]:
        a, b = outputs[2], outputs[3]
        out["mean_nu_t3_t4"] = float((cumulative[b] - cumulative[a]) / (tau[b] - tau[a]))
    last = outputs[-1]
    nodes, tri, f = result.node_coordinates, result.triangles, result.liquid_fraction
    out["front"] = {f"{y:g}": front(nodes, tri, f[last], y) for y in FRONT_HEIGHTS}
    out["front_profile"] = [[float(y), front(nodes, tri, f[last], y)] for y in PROFILE_HEIGHTS]
    return out


# -- runs ----------------------------------------------------------------------------------------------------------

def _solve(mesh, kwargs, inject=()):
    start = time.perf_counter()
    try:
        if inject:
            result = mc._solve(mesh, inject=inject, **kwargs)
        else:
            result = mc.solve_melting_convection(mesh, **kwargs)
        failure = None
    except mc.MeltingConvectionConvergenceError as exc:
        result, failure = None, dict(time_index=exc.time_index, time=exc.time, reason=exc.reason,
                                     last_residuals=list(exc.history[-3:]))
    except (RuntimeError, FloatingPointError, np.linalg.LinAlgError) as exc:      # e.g. a singular factor
        result, failure = None, dict(error=type(exc).__name__, reason=str(exc))
    return result, failure, time.perf_counter() - start


def _record(name, args, mesh, extra, result, failure, wall, **scales):
    record = dict(case=name, label="smoke" if args.smoke else "registered", nodes=int(mesh.num_nodes),
                  triangles=int(len(mesh.triangles)), wall_s=wall,
                  peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
                  threads=os.environ.get("OPENBLAS_NUM_THREADS"), **extra)
    if failure is not None:
        record["failed"] = failure
    else:
        record.update(measures(mesh, result, **scales))
    return record


def _outputs(steps_scale, smoke):
    if smoke:
        return [min(k, SMOKE_STEPS) for k in (1, 2, 3, 3)]
    return [int(round(k * steps_scale)) for k in OUTPUT_STEPS]


def run_e1(args, label, *, dtau=DTAU, gravity=True, last_output=4, cstar=1e8, offset=1e-6, delta=0.01,
           inject=(), name="e1"):
    scale = DTAU / dtau
    outputs = _outputs(scale, args.smoke)[:last_output]
    steps = outputs[-1]
    mesh = _square(label, args.smoke)
    _mesh, kwargs = cases.e1(SMOKE_N if args.smoke else int(label.rstrip("g")), steps, mesh=mesh, gravity=gravity,
                             cstar=cstar, offset=offset, delta=delta)
    kwargs["time"] = np.arange(steps + 1) * dtau / cases.STE
    result, failure, wall = _solve(mesh, kwargs, inject)
    extra = dict(mesh=label, dtau=dtau, steps=steps, gravity=gravity, cstar=cstar, offset=offset, delta=delta,
                 inject=list(inject))
    return _record(name, args, mesh, extra, result, failure, wall, dT=1.0, outputs=outputs,
                   tau_scale=cases.STE)


def run_e3(args):
    """Octadecane after Okada (registration E3): Ra 3.27e5, Pr 56.2, Ste 0.045, T_h = 1, T_m = 0, T_c = T_0 = -0.01, on
    the uniform 1/64, dt = 0.1 H^2/nu to t = 78.7 H^2/nu; the fronts at t = 39.9 and 78.7. Not fixed by the
    registration and taken from E1: delta = 0.01, C* = 1e8, b = 1e-6, SUPG, T_ref = T_m."""
    ra, pr, ste, t_c = 3.27e5, 56.2, 0.045, -0.01
    dT = 1.0 - t_c
    mesh = _square("64", args.smoke)
    steps = SMOKE_STEPS if args.smoke else 787
    dt = 0.1 / pr                                            # H^2 / nu with alpha = 1, nu = Pr
    hot = [int(i) for i in mesh.boundary["left"]]
    cold = [int(i) for i in mesh.boundary["right"]]
    T0 = np.full(mesh.num_nodes, t_c)
    T0[hot] = 1.0
    kwargs = dict(thermal_conductivity=1.0, volumetric_heat_capacity=1.0, volumetric_latent_heat=1.0 / ste,
                  solidus_temperature=0.0, liquidus_temperature=0.01, mass_density=1.0, dynamic_viscosity=pr,
                  isobaric_expansion_coefficient=cases.BETA, reference_temperature=0.0,
                  gravitational_acceleration=(0.0, -ra * pr / (cases.BETA * dT)), porosity_constant=1e8 * pr,
                  porosity_offset=1e-6, time=np.arange(steps + 1) * dt, initial_temperature=T0,
                  prescribed_temperature={**{i: 1.0 for i in hot}, **{i: t_c for i in cold}})
    result, failure, wall = _solve(mesh, kwargs)
    outputs = [min(SMOKE_STEPS, 2), steps] if args.smoke else [399, 787]      # t = 39.9 and 78.7 H^2/nu
    record = _record("e3", args, mesh, dict(mesh="64", steps=steps, dt_nu=0.1), result, failure, wall, dT=dT,
                     outputs=outputs, tau_scale=ste)
    if failure is None:
        nodes, tri, f = result.node_coordinates, result.triangles, result.liquid_fraction
        record["front_profiles"] = {f"t_nu={k * 0.1:.1f}": [[float(y), front(nodes, tri, f[k], y)]
                                                           for y in PROFILE_HEIGHTS] for k in outputs}
    return record


def run_e4(args):
    """Tin, Case #2 at early time (registration E4): Pr 0.02, Ra 2.5e5, Ste 0.01 on the uniform 1/64 to
    tau = t1 = 4e-3 at dtau = 1e-5 (400 steps); f_m against Neumann 0.08930 and the correlation's int Nu 0.093984.
    Not fixed by the registration and taken from E1: delta = 0.01, C* = 1e8, b = 1e-6, SUPG, T_c = T_m."""
    ra, pr, ste = 2.5e5, 0.02, 0.01
    mesh = _square("64", args.smoke)
    steps = SMOKE_STEPS if args.smoke else 400
    dtau = 1e-5
    hot = [int(i) for i in mesh.boundary["left"]]
    cold = [int(i) for i in mesh.boundary["right"]]
    T0 = np.zeros(mesh.num_nodes)
    T0[hot] = 1.0
    kwargs = dict(thermal_conductivity=1.0, volumetric_heat_capacity=1.0, volumetric_latent_heat=1.0 / ste,
                  solidus_temperature=0.0, liquidus_temperature=0.01, mass_density=1.0, dynamic_viscosity=pr,
                  isobaric_expansion_coefficient=cases.BETA, reference_temperature=0.0,
                  gravitational_acceleration=(0.0, -ra * pr / cases.BETA), porosity_constant=1e8 * pr,
                  porosity_offset=1e-6, time=np.arange(steps + 1) * dtau / ste, initial_temperature=T0,
                  prescribed_temperature={**{i: 1.0 for i in hot}, **{i: 0.0 for i in cold}})
    result, failure, wall = _solve(mesh, kwargs)
    record = _record("e4", args, mesh, dict(mesh="64", steps=steps, dtau=dtau), result, failure, wall, dT=1.0,
                     outputs=[steps], tau_scale=ste)
    if failure is None:
        record["reported"] = dict(f_m_against_neumann=record["melted_fraction"][-1] / E4_NEUMANN - 1,
                                  nu_integral_against_correlation=record["nu_integral"][-1] / E4_CORRELATION - 1)
    return record


# -- verdicts ------------------------------------------------------------------------------------------------------

def _load(path):
    rows = [json.loads(line) for line in Path(path).read_text().splitlines() if line.strip()] if Path(path).exists() \
        else []
    return [r for r in rows if r.get("label") == "registered" and "failed" not in r], \
        [r for r in rows if r.get("label") == "registered" and "failed" in r]


def _find(rows, **match):
    hits = [r for r in rows if all(r.get(k) == v for k, v in match.items())]
    return hits[-1] if hits else None


def _gate(value, ok, threshold, note=None):
    out = dict(value=value, threshold=threshold, verdict="met" if ok else "registered, not met")
    if note:
        out["note"] = note
    return out


def _e1(rows, mesh, **extra):
    return _find(rows, case="e1", mesh=mesh, dtau=DTAU, gravity=True, cstar=1e8, offset=1e-6, delta=0.01, inject=[],
                 **extra)


def _tilt(r):
    a, b = r["front"].get("0.9"), r["front"].get("0.1")
    return None if a is None or b is None else a - b


def verdicts(path):
    rows, failed = _load(path)
    out = {"failed_runs": [dict(case=r["case"], mesh=r.get("mesh"), failed=r["failed"]) for r in failed]}
    judged, coarse, uniform = _e1(rows, "64g"), _e1(rows, "32g"), _e1(rows, "128")
    if judged:
        value = judged["nu_integral"][3]
        relative = value / E1A_REFERENCE - 1
        gate = _gate(relative, abs(relative) <= E1A_WIDTH, E1A_WIDTH,
                     note=f"int Nu dtau {value:.6g} with the wall strip ({judged['wall_strip']:.4g}); reaction only "
                          f"{judged['nu_integral_reaction'][3]:.6g}. Known before the runs: the independent finite-"
                          "volume solver gives about 0.205 (+3.8 %), so the gate is not blind")
        if coarse and abs(value - coarse["nu_integral"][3]) > E1A_WIDTH / 3 * E1A_REFERENCE:
            gate["mesh_flag"] = (f"not mesh-converged at the judged mesh: 1/32g {coarse['nu_integral'][3]:.6g}, "
                                 f"1/64g {value:.6g}")
        if uniform:
            other = uniform["nu_integral"][3] / E1A_REFERENCE - 1
            gate["uniform_128"] = other
            if (abs(other) <= E1A_WIDTH) != (abs(relative) <= E1A_WIDTH):
                gate["verdict"] = "NOT DECIDED"
        out["E1a"] = gate
        tilt = _tilt(judged)
        gate = _gate(tilt, tilt is not None and tilt > 2 / 64, 2 / 64)
        if uniform and _tilt(uniform) is not None and (_tilt(uniform) > 2 / 64) != (gate["verdict"] == "met"):
            gate["verdict"], gate["uniform_128"] = "NOT DECIDED", _tilt(uniform)
        out["E1d"] = gate
        out["E1b-g (reported)"] = dict(f_m_t2=judged["melted_fraction"][1],
                                       against_neumann=judged["melted_fraction"][1] / E1B_REFERENCE - 1,
                                       note="the independent finite-volume solver: +1.9 to 2.2 %")
        out["E1c (reported)"] = dict(
            f_m=judged["melted_fraction"], tau=judged["output_tau"], mean_nu_t3_t4=judged.get("mean_nu_t3_t4"),
            correlation_mean_nu=E1C_MEAN_NU, front_t4=judged["front"], max_solid_speed=judged["max_solid_speed"],
            nu_against_correlation=[[t, n, correlation_nu(t)] for t, n in
                                    list(zip(judged["nu_tau"], judged["nu"]))[::20]])
        out["E1e (reported)"] = _gate(judged["max_solid_speed"], judged["max_solid_speed"] <= SOLID_SPEED, SOLID_SPEED)
    e1b, e1b_coarse = _find(rows, case="e1b", mesh="64g"), _find(rows, case="e1b", mesh="32g")
    if e1b:
        value = e1b["melted_fraction"][1]
        relative = value / E1B_REFERENCE - 1
        gate = _gate(relative, abs(relative) <= E1B_WIDTH, E1B_WIDTH, note=f"f_m(t2) = {value:.6g}")
        if e1b_coarse and abs(value - e1b_coarse["melted_fraction"][1]) > E1B_WIDTH / 3 * E1B_REFERENCE:
            gate["mesh_flag"] = (f"not mesh-converged at the judged mesh: 1/32g {e1b_coarse['melted_fraction'][1]:.6g}, "
                                 f"1/64g {value:.6g}")
        out["E1b"] = gate
    # injections, on 1/32g against the uninjected 1/32g run
    b, c = _find(rows, case="inject", inject=["b"]), _find(rows, case="inject", inject=["c"])
    for letter in ("b", "c"):
        broken = _find(failed, case="inject", inject=[letter])
        if broken and _find(rows, case="inject", inject=[letter]) is None:
            out[f"injection ({letter})"] = dict(failed=broken["failed"], verdict="the injected run did not finish: "
                                                "no registered measure was evaluated")
    if b:
        caught = {}
        if judged:
            healthy = judged["max_solid_speed"]
            caught["max_solid_speed"] = ("not decidable: the uninjected E1 exceeds 1e-2 (E1e)" if healthy > SOLID_SPEED
                                         else ("caught" if b["max_solid_speed"] > SOLID_SPEED else "missed"))
        relative = b["nu_integral"][3] / E1A_REFERENCE - 1
        healthy_ok = coarse is not None and abs(coarse["nu_integral"][3] / E1A_REFERENCE - 1) <= E1A_WIDTH
        caught["E1a"] = (("caught" if abs(relative) > E1A_WIDTH else "missed") if healthy_ok
                         else "not decidable: the uninjected 1/32g run fails E1a (or is missing)")
        out["injection (b)"] = dict(max_solid_speed=b["max_solid_speed"], nu_integral_relative=relative, **caught)
    if c:
        tilt, healthy = _tilt(c), (_tilt(coarse) if coarse else None)
        if healthy is None or healthy <= 1 / 16:
            verdict = "not decidable: the uninjected 1/32g run does not pass E1d there (> 1/16)"
        else:
            verdict = "caught" if tilt is None or tilt <= 1 / 16 else "missed"
        out["injection (c)"] = dict(tilt=tilt, uninjected_tilt=healthy, threshold=1 / 16, verdict=verdict)
    # D, F (reported)
    d_rows = [r for r in rows if r["case"] == "d"]
    if d_rows:
        out["D (reported)"] = [dict(cstar=r["cstar"], offset=r["offset"], delta=r["delta"], f_m=r["melted_fraction"],
                                    nu_integral_t4=r["nu_integral"][3], front_t4=r["front"],
                                    max_solid_speed=r["max_solid_speed"],
                                    iterations=int(np.sum(r["iterations_per_step"]))) for r in d_rows]
        slopes = {}
        for offset in sorted({r["offset"] for r in d_rows}):
            pts = sorted((r["cstar"], r["max_solid_speed"]) for r in d_rows if r["offset"] == offset and
                         r["delta"] == 0.01 and r["max_solid_speed"] > 0)
            if len(pts) >= 2:
                x, y = np.log10([p[0] for p in pts]), np.log10([p[1] for p in pts])
                slopes[f"b={offset:g}"] = float(np.polyfit(x, y, 1)[0])
        out["D (reported)"].append({"max_solid_speed_slope_against_cstar": slopes})
    out["F (reported)"] = _ladders(rows)
    for name in ("e3", "e4"):
        r = _find(rows, case=name)
        if r:
            out[f"{name.upper()} (reported)"] = dict(f_m=r["melted_fraction"], nu_integral=r["nu_integral"],
                                                     front=r["front"], **({"reported": r["reported"]}
                                                                          if "reported" in r else {}))
    print(json.dumps(out, indent=1))
    return out


def _orders(values):
    """Pairwise order log2(|q1 - q2| / |q2 - q3|) and the Richardson estimate where it is positive."""
    if len(values) < 3 or any(v is None for v in values):
        return None
    d1, d2 = abs(values[0] - values[1]), abs(values[1] - values[2])
    if d1 == 0 or d2 == 0:
        return dict(values=values, order=None)
    p = math.log2(d1 / d2)
    out = dict(values=values, order=p)
    if p > 0:
        out["richardson"] = values[2] + (values[2] - values[1]) / (2 ** p - 1)
    return out


def _quantities(r):
    return dict(**{f"f_m(t{k + 1})": r["melted_fraction"][k] for k in range(4)}, nu_integral_t4=r["nu_integral"][3],
                x_f_half=r["front"].get("0.5"), x_f_top=r["front"].get("1"))


def _ladders(rows):
    out = {}
    meshes = [_e1(rows, m) for m in ("16g", "32g", "64g")]
    if all(meshes):
        q = [_quantities(r) for r in meshes]
        out["mesh 1/16g, 1/32g, 1/64g"] = {k: _orders([x[k] for x in q]) for k in q[0]}
    steps = [_find(rows, case="e1", mesh="64g", dtau=d, gravity=True, cstar=1e8, offset=1e-6, delta=0.01, inject=[])
             for d in (5e-5, DTAU, 1.25e-5)]
    if all(steps):
        q = [_quantities(r) for r in steps]
        out["dtau 5e-5, 2.5e-5, 1.25e-5 on 1/64g"] = {k: _orders([x[k] for x in q]) for k in q[0]}
    uniform = _e1(rows, "128")
    if uniform:
        out["uniform 1/128 (appended, not in the orders)"] = _quantities(uniform)
    return out


def e2(results_path, path):
    """The E2 gate as registered: |delta| <= 3 % for f_m(t4) and int_0^t4 Nu, <= 0.03 H for x_f(0.5 H) at t4, judged
    only if each tool's own finest-pair change is <= 1 %, else "not decidable at the registered resolution". The
    engine's values are its judged 1/64g run (the hot-wall heat with the wall-strip correction); its finest pair is
    1/32g and 1/64g. A tool's finest pair is its two finest resolutions; the change is relative for each quantity."""
    other = json.loads(Path(results_path).read_text())
    resolutions = sorted(other["resolutions"], key=lambda r: r["cells"])
    rows, _failed = _load(path)
    judged, coarse = _e1(rows, "64g"), _e1(rows, "32g")
    if judged is None or coarse is None or len(resolutions) < 2:
        print(json.dumps(dict(E2="needs the e1 runs on 1/32g and 1/64g and two resolutions of the other tool")))
        return None
    keys = ("f_m_t4", "nu_integral_t4", "x_f_half_t4")

    def engine(r):
        return dict(f_m_t4=r["melted_fraction"][3], nu_integral_t4=r["nu_integral"][3], x_f_half_t4=r["front"]["0.5"])

    fine, previous = engine(judged), engine(coarse)
    tool_fine, tool_previous = resolutions[-1], resolutions[-2]
    change = {"engine": {k: abs(fine[k] / previous[k] - 1) for k in keys},
              other.get("tool", "other"): {k: abs(tool_fine[k] / tool_previous[k] - 1) for k in keys}}
    decidable = all(v <= E2_SETTLED for c in change.values() for v in c.values())
    delta = dict(f_m_t4=abs(fine["f_m_t4"] / tool_fine["f_m_t4"] - 1),
                 nu_integral_t4=abs(fine["nu_integral_t4"] / tool_fine["nu_integral_t4"] - 1),
                 x_f_half_t4=abs(fine["x_f_half_t4"] - tool_fine["x_f_half_t4"]))
    met = delta["f_m_t4"] <= E2_RELATIVE and delta["nu_integral_t4"] <= E2_RELATIVE and \
        delta["x_f_half_t4"] <= E2_FRONT
    verdict = ("met" if met else "registered, not met") if decidable else "not decidable at the registered resolution"
    out = dict(E2=dict(engine=fine, other=tool_fine, delta=delta, thresholds=dict(
        f_m_t4=E2_RELATIVE, nu_integral_t4=E2_RELATIVE, x_f_half_t4=E2_FRONT), finest_pair_change=change,
        settled_threshold=E2_SETTLED, verdict=verdict))
    print(json.dumps(out, indent=1))
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("case", choices=["e1", "e1b", "dtau", "d", "inject", "e3", "e4", "verdicts", "e2"])
    parser.add_argument("values", nargs="*")
    parser.add_argument("--out", required=True, help="JSON-lines file: each case appends one line")
    parser.add_argument("--delta", type=float, default=0.01, help="d: the mushy width over dT (default 0.01)")
    parser.add_argument("--smoke", action="store_true", help="8 x 8 for 3 steps, labelled smoke (never judged)")
    args = parser.parse_args(argv)
    if args.case == "verdicts":
        return verdicts(args.out)
    if args.case == "e2":
        return e2(args.values[0], args.out)
    if os.environ.get("OPENBLAS_NUM_THREADS") != "1":
        print("warning: set OPENBLAS_NUM_THREADS=1 (the registered runs use one thread)", flush=True)
    if args.case == "e1":
        record = run_e1(args, args.values[0])
    elif args.case == "e1b":
        record = run_e1(args, args.values[0], gravity=False, last_output=2, name="e1b")
    elif args.case == "dtau":
        record = run_e1(args, "64g", dtau=float(args.values[0]))
    elif args.case == "d":
        record = run_e1(args, "32g", cstar=float(args.values[0]), offset=float(args.values[1]), delta=args.delta,
                        name="d")
    elif args.case == "inject":
        record = run_e1(args, "32g", inject=(args.values[0],), name="inject")
    elif args.case == "e3":
        record = run_e3(args)
    else:
        record = run_e4(args)
    line = json.dumps(record)
    with open(args.out, "a") as handle:
        handle.write(line + "\n")
    summary = {k: record.get(k) for k in ("case", "label", "mesh", "steps", "wall_s", "peak_rss_mb", "melted_fraction",
                                          "nu_integral", "front", "max_solid_speed", "failed")}
    print(json.dumps(summary), flush=True)
    return record


if __name__ == "__main__":
    main()
