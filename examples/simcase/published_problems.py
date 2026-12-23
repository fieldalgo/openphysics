# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Published problems as documents: run each published_*.json of this folder and compare it with its source.

    python examples/simcase/published_problems.py                        # every quick document, about 5 minutes
    python examples/simcase/published_problems.py felix_brick --fine     # one document on its fine mesh

docs/packages/simcase/published_problems.md gives the sources, the bounds and the results of the fine meshes.
"""
import argparse
import copy
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent


def p2_values(nodes, cells, edges, values, points):
    """A quadratic field (its vertices, then its edge midpoints) at points of a mesh of straight triangles or tetrahedra."""
    count = nodes.shape[1] + 1
    row = {tuple(edge): k + len(nodes) for k, edge in enumerate(np.sort(edges, axis=1).tolist())}
    corner = nodes[cells]
    inverse = np.linalg.inv((corner[:, 1:] - corner[:, :1]).transpose(0, 2, 1))
    out = []
    for point in np.atleast_2d(points):
        weight = np.einsum("tij,tj->ti", inverse, point - corner[:, 0])
        weight = np.column_stack([1 - weight.sum(axis=1), weight])
        cell = int(np.argmax(weight.min(axis=1)))
        w, c = weight[cell], cells[cell].tolist()
        out.append(sum(w[i]*(2*w[i] - 1)*values[c[i]] for i in range(count))
                   + sum(4*w[i]*w[j]*values[row[tuple(sorted((c[i], c[j])))]] for i in range(count) for j in range(i)))
    return np.array(out)


def temperature_and_speed(fields, cells, points, inside):
    """Temperature at all points and the velocity along x at the first ``inside`` of them, which lie in the fluid."""
    nodes = fields["node_coordinates"]
    flow = nodes[fields["flow_node_to_node"]]
    return (p2_values(nodes, fields[cells], fields["edges"], fields["temperature"], points),
            p2_values(flow, fields[f"flow_{cells}"], fields["flow_edges"], fields["velocity"], points[:inside])[:, 0])


def conjugate_channel(document, fields, result):
    gap, x = 2e-3, 45e-3
    at, weight = np.polynomial.legendre.leggauss(12)
    section = np.column_stack([np.full(12, x), (at + 1)/2*gap])
    temperature, speed = temperature_and_speed(fields, "triangles", np.vstack([section, [[x, 0.0]]]), 12)
    mixed = (weight*speed*temperature[:12]).sum()/(weight*speed).sum()
    return {"Nusselt number": float(1000*2*gap/(0.6*(temperature[12] - mixed)))}


def conjugate_square_duct(document, fields, result):
    side, x = 2e-3, 20e-3
    at, weight = np.polynomial.legendre.leggauss(8)
    line, end, there = at*side/2, np.full(8, side/2), np.full(8, x)
    y, z = (v.ravel() for v in np.meshgrid(line, line, indexing="ij"))
    walls = [np.column_stack([there, *pair]) for pair in ((line, -end), (line, end), (-end, line), (end, line))]
    temperature, speed = temperature_and_speed(fields, "tetrahedra", np.vstack([np.column_stack([np.full(64, x), y, z]), *walls]), 64)
    flow = np.outer(weight, weight).ravel()*speed
    wall = (np.tile(weight, 4)*temperature[64:]).sum()/8
    flux = 1e6*(3e-3**2 - side**2)/(4*side)
    return {"Nusselt number": float(flux*side/(0.6*(wall - (flow*temperature[:64]).sum()/flow.sum())))}


def square_cylinder_shedding(document, fields, result):
    force = np.array(result.summary()["wall_force_per_depth"]["body"]["values"], dtype=float)
    time = fields["time"][1:]
    drag, lift = force[time >= 100 - 1e-9].T/0.5                                   # rho U^2 D/2 = 0.5 N/m
    time = time[time >= 100 - 1e-9]
    up = np.flatnonzero((lift[:-1] < 0) & (lift[1:] >= 0))
    crossing = time[up] - lift[up]*(time[up + 1] - time[up])/(lift[up + 1] - lift[up])
    fine = np.linspace(crossing[0], crossing[-1], 20001)[:-1]                      # whole periods
    drag, lift = np.interp(fine, time, drag), np.interp(fine, time, lift)
    return {"Strouhal number": float((len(crossing) - 1)/(crossing[-1] - crossing[0])), "mean drag coefficient": float(drag.mean()),
            "rms lift coefficient": float(lift.std())}


def duct_startup(document, fields, result):
    rates = result.summary()["volumetric_flow_rate"]
    rate = np.array(rates[next(name for name in rates if "z1" in name)]["values"], dtype=float)
    cells = fields["tetrahedra"][:, :4]
    nodes, out = fields["node_coordinates"][:cells.max() + 1], {}
    for time in (0.05, 0.1, 0.2):
        k = int(np.argmin(abs(fields["time"] - time)))
        out[f"flow rate at {time} s"] = float(abs(rate[k]))
        out[f"centre velocity at {time} s"] = float(p2_values(nodes, cells, fields["edges"], fields["velocity"][k, :, 2], [[0.5, 0.5, 3.0]])[0])
    return out


def silicon_diode(document, fields, result):
    # the strip is 100 um deep and 5 nm high; the diode is 100 x 100 um
    return {"current": abs(float(result.currents()["anode"]["inward_current"][-1]))*100e-6/5e-9*1e6}


def felix_brick(document, fields, result):
    corner = fields["node_coordinates"][fields["tetrahedra"]]
    volume, centre, time = abs(np.linalg.det(corner[:, 1:] - corner[:, :1]))/6, corner.mean(axis=1), fields["time"]
    leg = (centre[:, 0] > 0.04445) & (centre[:, 0] < 0.0762) & (centre[:, 1] < 0.01905) & (centre[:, 2] < 0.0254)
    current = 2*abs(fields["current_density"][:, leg, 1] @ volume[leg])/0.01905    # both halves of the height
    k = int(current.argmax())
    a, b, c = np.polyfit(time[k - 2:k + 3], current[k - 2:k + 3], 2)
    return {"peak current": float(c - b*b/(4*a))/1e3, "time of the peak": float(-b/(2*a))*1e3, "current at 20 ms": float(current[-1])/1e3}


def portal_frame(document, fields, result):
    node = lambda *point: int(np.argmin(np.linalg.norm(fields["node_coordinates"] - point, axis=1)))
    foot, ridge = node(0, 0, 0), node(10, 12, 0)
    member = int(np.flatnonzero(fields["member_connectivity"][:, 1] == ridge)[0])
    ux, uy, _ = fields["displacement"][ridge]*1e3
    fx, fy, _ = abs(fields["reaction_force"][foot])
    return {"ridge, sideways": float(ux), "ridge, down": float(-uy), "moment at the ridge": float(np.linalg.norm(fields["bending_moment"][member, -1])),
            "thrust at the foot": float(fx), "load on the foot": float(fy)}


def hinged_column(document, fields, result):
    return {"buckling load": float(fields["load_factor"][0])}                      # the document's load is 1 lbf


def sway_frame(document, fields, result):
    return {"buckling load of a column": float(fields["load_factor"][0])}          # and here 1 kN on each column


def l_frame(document, fields, result):
    return {"buckling load, pulled": float(fields["load_factor"][0])}              # the document's load is 1 N


#: document: (its values, {value: (published, unit, bound)}, change to its fine mesh or None, seconds as shipped).
#: A bound is a share of the published value, or a number with the unit if it is a string.
CASES = {
    "conjugate_channel": (conjugate_channel, {"Nusselt number": (5.385, "", 0.01)}, {"": "0.25 mm"}, 1),
    "conjugate_square_duct": (conjugate_square_duct, {"Nusselt number": (3.608, "", 0.03)}, {"": "0.4 mm"}, 30),
    "square_cylinder_shedding": (square_cylinder_shedding, {
        "Strouhal number": (0.146, "", 0.03), "mean drag coefficient": (1.478, "", 0.03), "rms lift coefficient": (0.153, "", 0.10)},
        {"": "1.5 m", "wake": "0.25 m", "near": "0.1 m"}, 1200),
    "duct_startup": (duct_startup, {
        "flow rate at 0.05 s": (0.022728, "m^3/s", 0.02), "centre velocity at 0.05 s": (0.043140, "m/s", 0.02),
        "flow rate at 0.1 s": (0.030520, "m^3/s", 0.02), "centre velocity at 0.1 s": (0.062263, "m/s", 0.02),
        "flow rate at 0.2 s": (0.034502, "m^3/s", 0.02), "centre velocity at 0.2 s": (0.072087, "m/s", 0.02)}, {"": "0.17 m"}, 130),
    "silicon_diode": (silicon_diode, {"current": (40.7, "uA", 0.03)}, None, 1),
    "felix_brick": (felix_brick, {"peak current": (3.45, "kA", 0.04), "time of the peak": (11.0, "ms", "1.5"),
                                  "current at 20 ms": (2.7, "kA", 0.04)},
                    {"": "40 mm", "around": "12 mm", "end": "5 mm", "leg": "5 mm", "hole": "5 mm"}, 3),
    "portal_frame": (portal_frame, {"ridge, sideways": (11.0476, "mm", 0.001), "ridge, down": (12.422374, "mm", 0.001),
                                    "moment at the ridge": (18672.994, "N m", 0.001), "thrust at the foot": (5175.37, "N", 0.001),
                                    "load on the foot": (24233.24, "N", 0.001)}, None, 1),
    "hinged_column": (hinged_column, {"buckling load": (38.553, "lbf", 0.001)}, None, 1),
    "sway_frame": (sway_frame, {"buckling load of a column": (199.204, "kN", 0.005)}, None, 1),
    "l_frame": (l_frame, {"buckling load, pulled": (1.088, "N", 0.02)}, None, 1),
}


def load(name, fine=False):
    """The document as shipped, or with its fine mesh; nothing else changes."""
    document = json.loads((HERE/f"published_{name}.json").read_text(encoding="utf-8"))
    sizes = CASES[name][2]
    if fine and sizes is not None:
        document["mesh"]["element_size"] = sizes[""]
        (component,) = document["geometry"]["components"].values()
        for feature in component.get("features", ()):
            if feature["name"] in sizes:
                feature["element_size"] = sizes[feature["name"]]
    return document


def solve(name, document):
    """{value: number} of a document of this folder, or of a changed copy of it."""
    from simcase import Document, run
    result = run(Document.from_dict(copy.deepcopy(document)), verbose=False)
    return CASES[name][0](document, result.arrays(), result)


def difference(value, published, bound):
    """(difference, its bound): both a share, or both in the unit of the value when the bound is a string."""
    return (value - published, float(bound)) if isinstance(bound, str) else (value/published - 1, bound)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("names", nargs="*", metavar="name", help=f"without a name, all that take less than 5 minutes: {', '.join(CASES)}")
    parser.add_argument("--fine", action="store_true", help="the fine meshes (up to two hours each)")
    options = parser.parse_args()
    for name in options.names or [name for name, case in CASES.items() if case[3] < 300]:
        print(name)
        for key, value in solve(name, load(name, options.fine)).items():
            published, unit, bound = CASES[name][1][key]
            off, _ = difference(value, published, bound)
            print(f"  {key:28s} {value:10.5g}  published {published:g} {unit:7s} {f'{off:+.3g} {unit}' if isinstance(bound, str) else f'{off:+.2%}'}")


if __name__ == "__main__":
    main()
