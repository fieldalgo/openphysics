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

The E2 JSON (keys are tool-agnostic; f_m and the total heat taken up through the hot wall, int Nu dtau, in the
units of Case #3, H = 1). The registered pairs are named (amendment 3): the engine's 1/32g and 1/64g, the other
tool's 128 and 256; any other resolution (192) is ignored:

    {"tool": "...", "resolutions": [{"cells": 128, "f_m_t4": ..., "nu_integral_t4": ..., "x_f_half_t4": ...},
                                    {"cells": 256, ...}]}

Rules of amendment 3, section 8: a case whose key is already in --out (with the same label) is refused; when reading,
the first line of a key is used and the others are listed; a judged run that is missing or stopped gives
"registered, not met: the run did not finish".

A run longer than a machine session: --checkpoint PATH (with --checkpoint-every K, default 10) saves the state
after every K-th step, and the same command started again continues after the last saved step, bit for bit the run
never stopped (tests/galerkin/test_melting_convection_checkpoint.py); the line gives resumed_after_step, and its
wall_s and peak_rss_mb are the last process's; segments lists every process (first and last step, numpy, scipy,
BLAS kernel, CPU, wall time), wall_s_total their sum, and continuation says "equal to rounding only" when the
segments ran on different ones. A checkpoint of other galerkin code is refused. The checkpoint is removed once the
line is written; it lies on the machine's disk, so the run log names where.

The judged runs are long (projections from T0 in docs/packages/galerkin/melting_convection.md#cost-t0); nothing
here runs in CI. Record: docs/packages/galerkin/melting_convection.md#validation.
"""
import argparse
import json
import math
import os
import pickle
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

#: --checkpoint PATH and --checkpoint-every K (set by main): the run's state after every K-th step goes to PATH and a
#: run started again with the same PATH continues after its last saved step; the physics and the key do not change
CHECKPOINT = None
RESUMED_AFTER = None
SEGMENTS = []


def _resumed_from(path):
    """The step a run continues after, from its checkpoint (None for a fresh start)."""
    if path is None or not Path(path).exists():
        return None
    with open(path, "rb") as handle:                  # written by galerkin.melting_convection for this study
        return int(pickle.load(handle)["next"]) - 1


def _solve(mesh, kwargs, inject=()):
    start = time.perf_counter()
    try:
        if inject or CHECKPOINT is not None:
            checkpoint = None if CHECKPOINT is None else (*CHECKPOINT, SEGMENTS)
            result = mc._solve(mesh, inject=inject, checkpoint=checkpoint, **kwargs)
        else:
            result = mc.solve_melting_convection(mesh, **kwargs)
        failure = None
    except mc.MeltingConvectionConvergenceError as exc:
        result, failure = None, dict(time_index=exc.time_index, time=exc.time, reason=exc.reason,
                                     last_residuals=list(exc.history[-3:]))
    except (RuntimeError, FloatingPointError, np.linalg.LinAlgError) as exc:      # e.g. a singular factor
        result, failure = None, dict(error=type(exc).__name__, reason=str(exc))
    return result, failure, time.perf_counter() - start


def case_key(args):
    """The key of a run: the case and every parameter that makes it a different run (amendment 3, section 8)."""
    v, base = args.values, [DTAU, True, 1e8, 1e-6, 0.01, []]
    if args.case == "e1":
        return ["e1", v[0], *base]
    if args.case == "e1b":
        return ["e1b", v[0], DTAU, False, 1e8, 1e-6, 0.01, []]
    if args.case == "dtau":
        return ["e1", "64g", float(v[0]), True, 1e8, 1e-6, 0.01, []]
    if args.case == "d":
        return ["d", "32g", DTAU, True, float(v[0]), float(v[1]), args.delta, []]
    if args.case == "inject":
        return ["inject", "32g", DTAU, True, 1e8, 1e-6, 0.01, [v[0]]]
    return [args.case]


def _record(name, args, mesh, extra, result, failure, wall, **scales):
    record = dict(case=name, key=case_key(args), label="smoke" if args.smoke else "registered",
                  nodes=int(mesh.num_nodes),
                  triangles=int(len(mesh.triangles)), wall_s=wall,
                  peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
                  threads=os.environ.get("OPENBLAS_NUM_THREADS"), **extra)
    if CHECKPOINT is not None:
        # wall_s and peak_rss_mb are this process's; segments gives every process's steps, machine and wall time
        record["resumed_after_step"] = RESUMED_AFTER
        record["segments"] = list(SEGMENTS)
        record["wall_s_total"] = float(sum(seg["wall_s"] for seg in SEGMENTS)) if SEGMENTS else None
        machines = {json.dumps(seg["machine"], sort_keys=True) for seg in SEGMENTS}
        record["continuation"] = ("one process" if len(SEGMENTS) <= 1 else
                                  "bit for bit the run never stopped (one numpy, scipy, BLAS and CPU)" if
                                  len(machines) == 1 else
                                  "equal to rounding only: the segments ran with different numpy, scipy, BLAS or CPU")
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
    the uniform 1/64, dt = 0.1 H^2/nu to t = 78.7 H^2/nu; the fronts at t = 39.9 and 78.7. Ra and Ste are both formed
    with dT = T_h - T_m = 1 (amendment 3, section 5), so gravity is Ra Pr / beta; the cold wall and the start stay at
    -0.01 (with T_h - T_c = 1.01 in Ra gravity would differ by 1 %; not used). Taken from E1 (amendment 3):
    delta = 0.01, C* = 1e8, b = 1e-6, SUPG, T_ref = T_m."""
    ra, pr, ste, t_c = 3.27e5, 56.2, 0.045, -0.01
    dT = 1.0                                                 # T_h - T_m, the scale of Ra, Ste and Nu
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
                  gravitational_acceleration=(0.0, -ra * pr / cases.BETA), porosity_constant=1e8 * pr,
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

NOT_FINISHED = "registered, not met: the run did not finish"
#: amendment 3, section 1: the mesh flag at one third of the amended widths (3.33 % and 0.333 % of the references)
E1A_FLAG, E1B_FLAG = E1A_WIDTH / 3, E1B_WIDTH / 3
E1A_NOTE = ("When the +-10 % gate was fixed, the reviewer's solver was known to give about 0.205 (+3.8 %); it is "
            "judged with the finite-volume tool's 0.2086 at 192^2 (+5.7 %) also known (amendment 3, section 8)")


def _lines(path):
    path = Path(path)
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()] if path.exists() else []


def _load(path):
    """{key: the first registered line of that key} and the later lines of a key already seen (amendment 3,
    section 8: the first is used, the others are listed). Smoke lines are ignored."""
    first, repeated = {}, []
    for r in _lines(path):
        if r.get("label") != "registered":
            continue
        key = json.dumps(r.get("key"))
        if key in first:
            repeated.append(dict(key=r.get("key"), wall_s=r.get("wall_s"), failed=r.get("failed")))
        else:
            first[key] = r
    return first, repeated


def _key(*parts):
    return json.dumps(list(parts))


def _e1_key(mesh, dtau=DTAU):
    return _key("e1", mesh, dtau, True, 1e8, 1e-6, 0.01, [])


def _get(runs, key):
    """(the run of the key if it finished, else None; and its failure or "missing")."""
    r = runs.get(key)
    if r is None:
        return None, "missing"
    if "failed" in r:
        return None, r["failed"]
    return r, None


def _gate(value, ok, threshold, note=None):
    out = dict(value=value, threshold=threshold, verdict="met" if ok else "registered, not met")
    if note:
        out["note"] = note
    return out


def _tilt(r):
    a, b = r["front"].get("0.9"), r["front"].get("0.1")
    return None if a is None or b is None else a - b


def verdicts(path):
    runs, repeated = _load(path)
    out = {"failed_runs": [dict(key=r["key"], failed=r["failed"]) for r in runs.values() if "failed" in r],
           "repeated_lines_not_used": repeated}
    judged, why = _get(runs, _e1_key("64g"))
    coarse, why_coarse = _get(runs, _e1_key("32g"))
    uniform, _ = _get(runs, _e1_key("128"))
    if judged is None:
        for gate in ("E1a", "E1d"):
            out[gate] = dict(verdict=NOT_FINISHED, run="1/64g", reason=why, **({"note": E1A_NOTE} if gate == "E1a"
                                                                                else {}))
    else:
        value = judged["nu_integral"][3]
        relative = value / E1A_REFERENCE - 1
        gate = _gate(relative, abs(relative) <= E1A_WIDTH, E1A_WIDTH,
                     note=f"{E1A_NOTE}. int Nu dtau {value:.6g} with the wall strip ({judged['wall_strip']:.4g}); "
                          f"reaction only {judged['nu_integral_reaction'][3]:.6g}")
        if coarse is None:
            gate["mesh_flag"] = f"{NOT_FINISHED} (1/32g: {why_coarse})"
        elif abs(value - coarse["nu_integral"][3]) > E1A_FLAG * E1A_REFERENCE:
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
    e1b, why_b = _get(runs, _key("e1b", "64g", DTAU, False, 1e8, 1e-6, 0.01, []))
    e1b_coarse, why_b_coarse = _get(runs, _key("e1b", "32g", DTAU, False, 1e8, 1e-6, 0.01, []))
    if e1b is None:
        out["E1b"] = dict(verdict=NOT_FINISHED, run="1/64g, g = 0", reason=why_b)
    else:
        value = e1b["melted_fraction"][1]
        relative = value / E1B_REFERENCE - 1
        gate = _gate(relative, abs(relative) <= E1B_WIDTH, E1B_WIDTH, note=f"f_m(t2) = {value:.6g}")
        if e1b_coarse is None:
            gate["mesh_flag"] = f"{NOT_FINISHED} (1/32g, g = 0: {why_b_coarse})"
        elif abs(value - e1b_coarse["melted_fraction"][1]) > E1B_FLAG * E1B_REFERENCE:
            gate["mesh_flag"] = (f"not mesh-converged at the judged mesh: 1/32g {e1b_coarse['melted_fraction'][1]:.6g}, "
                                 f"1/64g {value:.6g}")
        out["E1b"] = gate
    # injections on 1/32g, against the uninjected 1/32g run (amendment 3, sections 2 and 3)
    for letter in ("b", "c"):
        injected, why_i = _get(runs, _key("inject", "32g", DTAU, True, 1e8, 1e-6, 0.01, [letter]))
        if injected is None:
            out[f"injection ({letter})"] = dict(
                reason=why_i, verdict="missing" if why_i == "missing" else
                "the injected run did not finish: no registered measure evaluated; not caught, registered, not met")
            continue
        if letter == "b":
            checks = dict(max_solid_speed=injected["max_solid_speed"],
                          nu_integral_relative=injected["nu_integral"][3] / E1A_REFERENCE - 1)
            if coarse is None:
                checks["solid_speed"] = checks["E1a"] = f"not decidable: the uninjected 1/32g run ({why_coarse})"
            else:
                checks["uninjected_max_solid_speed"] = coarse["max_solid_speed"]
                checks["solid_speed"] = ("not decidable: the uninjected 1/32g run exceeds 1e-2"
                                         if coarse["max_solid_speed"] > SOLID_SPEED else
                                         "caught" if injected["max_solid_speed"] > SOLID_SPEED else "missed")
                healthy_ok = abs(coarse["nu_integral"][3] / E1A_REFERENCE - 1) <= E1A_WIDTH
                checks["E1a"] = (("caught" if abs(checks["nu_integral_relative"]) > E1A_WIDTH else "missed")
                                 if healthy_ok else "not decidable: the uninjected 1/32g run fails E1a")
            out["injection (b)"] = checks
        else:
            tilt, healthy = _tilt(injected), (_tilt(coarse) if coarse else None)
            if coarse is None:
                verdict = f"not decidable: the uninjected 1/32g run ({why_coarse})"
            elif tilt is None or healthy is None:
                verdict = "not decidable: a run has no front at 0.1 H or 0.9 H"
            elif healthy <= 1 / 16:
                verdict = "not decidable: the uninjected 1/32g run does not pass E1d there (> 1/16)"
            else:
                verdict = "caught" if tilt <= 1 / 16 else "missed"
            out["injection (c)"] = dict(tilt=tilt, uninjected_tilt=healthy, threshold=1 / 16, verdict=verdict)
    # D, F, E3, E4 (reported)
    done = [r for r in runs.values() if "failed" not in r]
    d_rows = [r for r in done if r["case"] == "d"]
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
                x, y = np.log10([q[0] for q in pts]), np.log10([q[1] for q in pts])
                slopes[f"b={offset:g}"] = float(np.polyfit(x, y, 1)[0])
        out["D (reported)"].append({"max_solid_speed_slope_against_cstar": slopes})
    out["F (reported)"] = _ladders(runs)
    for name in ("e3", "e4"):
        r, _why = _get(runs, _key(name))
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


def _ladders(runs):
    out = {}
    meshes = [_get(runs, _e1_key(m))[0] for m in ("16g", "32g", "64g")]
    if all(meshes):
        q = [_quantities(r) for r in meshes]
        out["mesh 1/16g, 1/32g, 1/64g"] = {k: _orders([x[k] for x in q]) for k in q[0]}
    steps = [_get(runs, _e1_key("64g", d))[0] for d in (5e-5, DTAU, 1.25e-5)]
    if all(steps):
        q = [_quantities(r) for r in steps]
        out["dtau 5e-5, 2.5e-5, 1.25e-5 on 1/64g"] = {k: _orders([x[k] for x in q]) for k in q[0]}
    uniform = _get(runs, _e1_key("128"))[0]
    if uniform:
        out["uniform 1/128 (appended, not in the orders)"] = _quantities(uniform)
    return out


#: the registered pairs of E2, named (amendment 3, section 6): 192^2 is never part of a pair
ENGINE_PAIR = ("32g", "64g")
TOOL_PAIR = (128, 256)
E2_KEYS = ("f_m_t4", "nu_integral_t4", "x_f_half_t4")


def _settled(previous, fine, strict=False):
    """Whether each quantity's finest-pair change is within its settling limit: 1 % of f_m and of int Nu, and
    0.01 H for x_f(0.5) (or, ``strict``, 1 % of x_f itself)."""
    out = {}
    for k in E2_KEYS:
        if k == "x_f_half_t4" and not strict:
            change = abs(fine[k] - previous[k])
        else:
            change = abs(fine[k] / previous[k] - 1)
        out[k] = dict(change=change, settled=change <= E2_SETTLED)
    return out


def e2(results_path, path):
    """The E2 gate, one gate (amendment 3, section 6): judged only if all three quantities settle in both tools'
    registered pairs (the engine's 1/32g and 1/64g, the other tool's 128 and 256), else "not decidable at the
    registered resolution" with the three comparisons reported beside it; |delta| <= 3 % for f_m(t4) and
    int_0^t4 Nu, <= 0.03 H for x_f(0.5 H) at t4. Without the other tool's 256: "registered resolution not run". The
    engine's int Nu is the hot-wall reaction plus the wall strip, the total heat taken up."""
    other = json.loads(Path(results_path).read_text())
    by_cells = {int(r["cells"]): r for r in other["resolutions"]}
    runs, repeated = _load(path)
    engine_runs = {m: _get(runs, _e1_key(m)) for m in ENGINE_PAIR}
    out = dict(repeated_lines_not_used=repeated)
    if TOOL_PAIR[1] not in by_cells:
        out["E2"] = dict(verdict="registered resolution not run", missing=f"the other tool's {TOOL_PAIR[1]}^2")
        print(json.dumps(out, indent=1))
        return out
    unfinished = {m: why for m, (r, why) in engine_runs.items() if r is None}
    if unfinished or TOOL_PAIR[0] not in by_cells:
        out["E2"] = dict(verdict=NOT_FINISHED, engine=unfinished,
                         **({"missing": f"the other tool's {TOOL_PAIR[0]}^2"} if TOOL_PAIR[0] not in by_cells else {}))
        print(json.dumps(out, indent=1))
        return out

    def engine(r):
        return dict(f_m_t4=r["melted_fraction"][3], nu_integral_t4=r["nu_integral"][3], x_f_half_t4=r["front"]["0.5"])

    coarse, fine = (engine(engine_runs[m][0]) for m in ENGINE_PAIR)
    tool_coarse, tool_fine = ({k: float(by_cells[c][k]) for k in E2_KEYS} for c in TOOL_PAIR)
    tool = other.get("tool", "other")
    settling = {"engine": _settled(coarse, fine), tool: _settled(tool_coarse, tool_fine)}
    strict = {"engine": _settled(coarse, fine, True), tool: _settled(tool_coarse, tool_fine, True)}
    comparisons = dict(f_m_t4=abs(fine["f_m_t4"] / tool_fine["f_m_t4"] - 1),
                       nu_integral_t4=abs(fine["nu_integral_t4"] / tool_fine["nu_integral_t4"] - 1),
                       x_f_half_t4=abs(fine["x_f_half_t4"] - tool_fine["x_f_half_t4"]))
    thresholds = dict(f_m_t4=E2_RELATIVE, nu_integral_t4=E2_RELATIVE, x_f_half_t4=E2_FRONT)
    met = all(comparisons[k] <= thresholds[k] for k in E2_KEYS)

    def verdict(table):
        if all(v["settled"] for t in table.values() for v in t.values()):
            return "met" if met else "registered, not met"
        return "not decidable at the registered resolution"

    out["E2"] = dict(engine=fine, other=tool_fine, pairs=dict(engine=list(ENGINE_PAIR), other=list(TOOL_PAIR)),
                     thresholds=thresholds, settling_limits=dict(f_m_t4="1 %", nu_integral_t4="1 %",
                                                                 x_f_half_t4="0.01 H"),
                     finest_pair_change=settling, verdict=verdict(settling))
    if out["E2"]["verdict"].startswith("not decidable"):
        out["E2"]["comparisons (reported, no verdict)"] = comparisons
    else:
        out["E2"]["comparisons"] = comparisons
    out["E2 under the stricter reading (x_f settling at 1 % of x_f itself; reported)"] = dict(
        finest_pair_change=strict, verdict=verdict(strict))
    print(json.dumps(out, indent=1))
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("case", choices=["e1", "e1b", "dtau", "d", "inject", "e3", "e4", "verdicts", "e2"])
    parser.add_argument("values", nargs="*")
    parser.add_argument("--out", required=True, help="JSON-lines file: each case appends one line")
    parser.add_argument("--delta", type=float, default=0.01, help="d: the mushy width over dT (default 0.01)")
    parser.add_argument("--smoke", action="store_true", help="8 x 8 for 3 steps, labelled smoke (never judged)")
    parser.add_argument("--checkpoint", help="save the run's state here and continue from it when it exists")
    parser.add_argument("--checkpoint-every", type=int, default=10, help="steps between checkpoints (default 10)")
    args = parser.parse_args(argv)
    if args.case == "verdicts":
        return verdicts(args.out)
    if args.case == "e2":
        return e2(args.values[0], args.out)
    if os.environ.get("OPENBLAS_NUM_THREADS") != "1":
        print("warning: set OPENBLAS_NUM_THREADS=1 (the registered runs use one thread)", flush=True)
    label = "smoke" if args.smoke else "registered"
    if any(r.get("key") == case_key(args) and r.get("label") == label for r in _lines(args.out)):
        sys.exit(f"refused: {args.out} already holds a {label} line of {case_key(args)}; a repeated run of the same "
                 "case is refused (amendment 3, section 8)")
    global CHECKPOINT, RESUMED_AFTER
    CHECKPOINT = None if args.checkpoint is None else (args.checkpoint, args.checkpoint_every)
    RESUMED_AFTER = _resumed_from(args.checkpoint)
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
    if args.checkpoint is not None and Path(args.checkpoint).exists():
        Path(args.checkpoint).unlink()                # the line is written: a later start is a new run
    summary = {k: record.get(k) for k in ("case", "label", "mesh", "steps", "wall_s", "peak_rss_mb", "melted_fraction",
                                          "nu_integral", "front", "max_solid_speed", "failed")}
    print(json.dumps(summary), flush=True)
    return record


if __name__ == "__main__":
    main()
