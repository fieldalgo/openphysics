# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Published problems as documents: run each published_*.json of this folder and compare it with its source.

    python examples/simcase/published_problems.py                        # every quick document, about 8 minutes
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


def thick_wall_cavity(document, fields, result):
    return {"Nusselt number": abs(float(result.summary()["inward_heat_rate_per_depth"]["left"]["value"]))/(0.0257*10)}


def gas_slab(document, fields, result):
    corner = fields["node_coordinates"][fields["triangles"]]
    area = abs(np.linalg.det(corner[:, 1:] - corner[:, :1]))
    flux = (fields["heat_flux"] + fields["radiative_heat_flux"])[:, 0]             # the same at every x
    return {"total heat flux": float((flux*area).sum()/area.sum())/(5.670374419e-8*1000.0**4)}


def last_concentrations(document, fields, result):
    return {name: float(np.asarray(values)[-1].mean()) for name, values in result.concentration.items()}


def absorbing_channel(document, fields, result):
    from scipy.interpolate import LinearNDInterpolator
    nodes, y = fields["node_coordinates"]*1e3, np.linspace(0, 1, 801)
    at = LinearNDInterpolator(nodes, np.column_stack([fields["concentration"].reshape(-1, len(nodes))[-1], fields["velocity"][:len(nodes), 0]]))
    bulk = []
    for x in (12, 16):
        concentration, speed = at(np.column_stack([np.full(801, x), y])).T
        bulk.append(np.trapezoid(concentration*speed, y)/np.trapezoid(speed, y))
    return {"Sherwood number": 1e-3*1e-3**2/(2e-8*4e-3)*math.log(bulk[0]/bulk[1])}  # U H^2/(D dx): on twice the gap


def contact(document, fields, result):
    x = fields["node_coordinates"][fields["contact_node_ids"], 0]*1e3
    pressure, order = np.atleast_2d(fields["contact_pressure"])[-1]/1e6, np.argsort(x)
    last = result.summary()["steps"][-1]["contact"]["line"]
    return x[order], pressure[order], abs(float(last["force_per_depth"]["values"][1]))


def pressed_cylinders(document, fields, result):
    x, pressure, force = contact(document, fields, result)
    return {"force": force/1e3, **{f"pressure at {at} mm": float(np.interp(at, x, pressure)) for at in (0, 0.1, 0.201, 0.301, 0.401)}}


def roller_on_block(document, fields, result):
    x, pressure, force = contact(document, fields, result)
    return {"force": force/1e6, "peak pressure": float(pressure.max()), "half-width": float(np.ptp(x[pressure > 0]))/2}


def freezing_square(document, fields, result):
    liquid = np.asarray(fields["liquid_fraction"]).max(axis=1)
    return {"time to freeze through": float(document["study"]["time"]["values"][int(np.argmax(liquid <= 0))])/100}


def triangle_values(fields, values, points):
    """A linear field at points of a triangle mesh."""
    nodes, cells = fields["node_coordinates"], fields["triangles"]
    corner = nodes[cells]
    inverse = np.linalg.inv((corner[:, 1:] - corner[:, :1]).transpose(0, 2, 1))
    out = []
    for point in np.atleast_2d(points):
        weight = np.einsum("tij,tj->ti", inverse, point - corner[:, 0])
        weight = np.column_stack([1 - weight.sum(axis=1), weight])
        cell = int(np.argmax(weight.min(axis=1)))
        out.append(float(weight[cell] @ values[cells[cell]]))
    return out


def slot_conductor(document, fields, result):
    potential, last = fields["magnetic_vector_potential"]/(4e-7*math.pi), len(fields["magnetic_vector_potential"]) - 1
    points = [(0.5e-3, 0.0), (0.5e-3, 3e-3), (0.5e-3, 6e-3)]
    return {f"potential at {y} mm, {name} period": value for name, k in (("3/4", 3*last//4), ("1", last))
            for y, value in zip((0, 3, 6), triangle_values(fields, potential[k], points))}


def microstrip(document, fields, result):
    return {"capacitance": result.summary()["charge_per_depth"]["outer"]["value"]*1e12}       # 1 V between strip and shield


def flat_bars(document, fields, result):
    corner = fields["node_coordinates"][fields["triangles"]]
    a, b = corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]
    area = abs(a[:, 0]*b[:, 1] - a[:, 1]*b[:, 0])/2
    force, left = -fields["current_density"]*fields["magnetic_flux_density"][:, 1]*area, corner[:, :, 0].mean(axis=1) < 0
    return {"force on the left bar": float(force[left].sum()*1e3), "force on the right bar": float(-force[~left].sum()*1e3)}


def piezoelectric_strip(document, fields, result):
    nodes = fields["node_coordinates"]*1e3
    middle = (nodes[:, 0] > 2.499) & (nodes[:, 0] < 3.501) & (abs(nodes[:, 2] - 0.5) < 1e-6)
    bend = np.polyfit(nodes[middle, 0], fields["displacement"][middle, 2]*1e3, 2)[0]
    return {"voltage from the face to the middle": float(-fields["electric_potential"][middle].mean()), "curvature": float(2e3*bend)}


def strip_load_consolidation(document, fields, result):
    pressure, clock = fields["pore_pressure"]/1e5, fields["time"]/fields["time"][-1]
    depths, times = (1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5), (0.01, 0.02, 0.03, 0.05, 0.09, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1)
    values = triangle_values(fields, pressure[abs(clock - 0.1).argmin()], [(0.0, -z) for z in depths])
    return ({f"depth {z}": value for z, value in zip(depths, values)}
            | {f"time {t}": triangle_values(fields, pressure[abs(clock - t).argmin()], [(0.0, -0.5)])[0] for t in times})


def current_heated_wire(document, fields, result):
    nodes, warm = fields["node_coordinates"], fields["temperature"]*1.8 - 459.67 - 70         # over the air, in degF
    radius = np.hypot(nodes[:, 0], nodes[:, 1])
    return {"rise of the centre": float(warm.max()), "rise of the surface": float(warm[abs(radius - 9.525e-3) < 1e-6].mean()),
            "heat": float(result.balance()["joule_power"]/25.4e-3*3.412142*0.3048)}


RECHARGE = {2: {29.2: 75.8, 99.5: 69.3}, 3: {1.2: 100.2, 69.6: 92.3, 170.2: 76.0}, 4: {1.2: 110.9, 69.6: 100.1, 130.0: 88.5, 169.5: 83.2},
            8: {0.6: 122.3, 9.8: 122.0, 36.2: 118.8, 69.5: 112.2, 130.1: 99.6, 170.0: 92.6}}       # hours: {x: height}, cm


def water_table_recharge(document, fields, result):
    out, heights = {}, np.linspace(0, 2, 401)
    for hour, points in RECHARGE.items():
        k = int(np.argmin(abs(fields["time"] - 3600*hour)))
        for x in points:
            head = np.array(triangle_values(fields, fields["pressure_head"][k], np.column_stack([np.full(401, x/100), heights])))
            i = int(np.flatnonzero((head[:-1] > 0) & (head[1:] <= 0))[0])
            out[f"{hour} h, {x:g} cm"] = float(100*(heights[i] + (heights[1] - heights[0])*head[i]/(head[i] - head[i + 1])))
    return out


def taylor_cylinder(document, fields, result):
    start = fields["node_coordinates"]*1e3
    end = start + fields["displacement"][-1]*1e3
    back, foot = abs(start[:, 2] - 25.4) < 1e-6, abs(start[:, 2]) < 1e-6
    edge = foot & (abs(np.hypot(start[:, 0], start[:, 1]) - 3.81) < 1e-6)
    return {"length over the first length": float(end[back, 2].mean()/25.4),
            "radius of the foot over the first radius": float(np.hypot(end[edge, 0], end[edge, 1]).mean()/3.81)}


def journal_bearing(document, fields, result):
    bearing, gap = result.bearing(), document["physics"]["bearing"]["gap"]
    x, pressure = fields["node_coordinates"][:, 0], fields["pressure"]
    radius, area = 1e-3*float(gap["radius"].split()[0]), np.prod(np.ptp(fields["node_coordinates"], axis=0))/math.pi
    peak = pressure.argmax()
    to_gap = math.degrees((1e-3*float(gap["smallest_gap_at"].split()[0]) - x[peak])/radius)
    attitude = math.degrees(bearing["attitude_angle"])
    return {"Sommerfeld number": bearing["sommerfeld_number"], "peak pressure over the mean": float(pressure[peak]*area/bearing["load"]),
            "load line to the peak": attitude - to_gap, "load line to the smallest gap": attitude}


def tesla_cell(document, fields, result):
    corner, frequency, length = fields["node_coordinates"][fields["triangles"][:, :3]], fields["frequency"], 0.1154
    centre, magnetic, electric = corner.mean(axis=1), fields["magnetic_field"][:, 0], fields["electric_field"][:, 0]
    k = np.argmin(np.hypot(centre[:, 0] - 0.095, centre[:, 1] - 0.110))                    # 1/H passes through zero at a resonance
    inverse = np.real(magnetic[0, k]/magnetic[:, k])
    zero, pi = (frequency[i] - inverse[i]*(frequency[i + 1] - frequency[i])/(inverse[i + 1] - inverse[i]) for i in (0, 2))
    side = corner[:, 1:] - corner[:, :1]
    volume = abs(side[:, 0, 0]*side[:, 1, 1] - side[:, 0, 1]*side[:, 1, 0])*math.pi*centre[:, 0]
    edge = np.sort(fields["triangles"][:, [[0, 1], [1, 2], [2, 0]]], axis=2).reshape(-1, 2)
    _, first, count = np.unique(edge, axis=0, return_index=True, return_counts=True)      # the edges of one triangle only
    first = first[count == 1]
    middle = fields["node_coordinates"][edge[first]].mean(axis=1)
    wall = first[(middle[:, 0] > 1e-9) & (middle[:, 1] > 1e-9) & (middle[:, 1] < length - 1e-9)]//3      # neither axis nor end planes
    near = (centre[:, 0] < 0.006) & (centre[:, 1] > 0.004)
    cosines = np.cos(np.arange(12)*math.pi*centre[near, 1:]/length)
    basis, z = np.hstack([cosines, cosines*centre[near, :1]**2*1e4]), np.linspace(0, length, 801)
    figures = []
    for i in (2, 3):                                     # just below and just above the resonance: the field of the port itself cancels in the mean
        axis, omega = np.linalg.lstsq(basis, electric[i, near, 1], rcond=None)[0][:12], 2*math.pi*frequency[i]
        voltage = abs(np.trapezoid(np.cos(np.outer(z, np.arange(12)*math.pi/length)) @ axis*np.cos(omega*z/299792458), z))
        energy = 2e-7*math.pi*float((abs(magnetic[i])**2*volume).sum())
        figures.append((voltage**2/(2*omega*energy), np.linalg.norm(electric[i, wall], axis=1).max()*length/voltage,
                        4e2*math.pi*abs(magnetic[i, wall]).max()*length/voltage))
    ratio, surface_e, surface_b = np.mean(figures, axis=0)
    return {"frequency": pi/1e6, "coupling": 2*(pi - zero)/(pi + zero), "R/Q of a cell": ratio,
            "surface E over accelerating field": surface_e, "surface B over accelerating field": surface_b}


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
    "thick_wall_cavity": (thick_wall_cavity, {"Nusselt number": (3.42, "", 0.02)}, {"": "1 mm"}, 10),
    "hires": (last_concentrations, {
        "Pr": (0.0007371313, "mol/m^3", 0.005), "Pfr": (0.0001442486, "mol/m^3", 0.005), "PrX": (5.88873e-05, "mol/m^3", 0.005),
        "PfrX": (0.001175651, "mol/m^3", 0.005), "PrX2": (0.002386356, "mol/m^3", 0.02), "PfrX2": (0.006238968, "mol/m^3", 0.02),
        "PfrX2E": (0.002849998, "mol/m^3", 0.02), "E": (0.002850002, "mol/m^3", 0.02)}, None, 15),
    "pollu": (last_concentrations, {                                               # O1D is below the solver's tolerance
        "NO2": (0.05646255, "mol/m^3", 0.005), "NO": (0.1342484, "mol/m^3", 0.005), "O3P": (4.139734e-09, "mol/m^3", 0.005),
        "O3": (0.00552314, "mol/m^3", 0.005), "HO2": (2.018977e-07, "mol/m^3", 0.005), "OH": (1.464542e-07, "mol/m^3", 0.005),
        "HCHO": (0.07784249, "mol/m^3", 0.005), "CO": (0.3245075, "mol/m^3", 0.005), "ALD": (0.007494013, "mol/m^3", 0.005),
        "MEO2": (1.622293e-08, "mol/m^3", 0.005), "C2O3": (1.135864e-08, "mol/m^3", 0.005), "CO2": (0.002230506, "mol/m^3", 0.005),
        "PAN": (0.0002087163, "mol/m^3", 0.005), "CH3O": (1.396921e-05, "mol/m^3", 0.005), "HNO3": (0.008964885, "mol/m^3", 0.005),
        "O1D": (4.352846e-18, "mol/m^3", 0.005), "SO2": (0.00689922, "mol/m^3", 0.005), "SO4": (0.0001007803, "mol/m^3", 0.005),
        "NO3": (1.772147e-06, "mol/m^3", 0.005), "N2O5": (5.682943e-05, "mol/m^3", 0.005)}, None, 20),
    "absorbing_channel": (absorbing_channel, {"Sherwood number": (7.541, "", 0.015)}, {"": "0.025 mm"}, 12),
    "pressed_cylinders": (pressed_cylinders, {
        "force": (10.0, "N/mm", 0.001), "pressure at 0 mm": (9.3514, "MPa", 0.03), "pressure at 0.1 mm": (9.2494, "MPa", 0.03),
        "pressure at 0.201 mm": (8.9366, "MPa", 0.03), "pressure at 0.301 mm": (8.3896, "MPa", 0.03),
        "pressure at 0.401 mm": (7.5581, "MPa", 0.03)}, None, 3),
    "roller_on_block": (roller_on_block, {"force": (35.0, "kN/mm", 0.001), "peak pressure": (3585.0, "MPa", 0.03),
                                          "half-width": (6.21, "mm", "0.31")}, None, 3),
    "freezing_square": (freezing_square, {"time to freeze through": (0.625, "", 0.04)}, None, 2),
    "slot_conductor": (slot_conductor, {                                           # A/mu0; 0.0756 A is 0.5 % of the largest
        "potential at 0 mm, 3/4 period": (-15.120, "A", "0.0756"), "potential at 3 mm, 3/4 period": (-14.649, "A", "0.0756"),
        "potential at 6 mm, 3/4 period": (-4.0, "A", "0.0756"), "potential at 0 mm, 1 period": (-2.988, "A", "0.0756"),
        "potential at 3 mm, 1 period": (-0.867, "A", "0.0756"), "potential at 6 mm, 1 period": (0.0, "A", "0.0756")}, None, 1),
    "microstrip": (microstrip, {"capacitance": (176.92, "pF/m", 0.015)}, None, 1),
    "flat_bars": (flat_bars, {"force on the left bar": (9.716, "mN/m", 0.005), "force on the right bar": (9.716, "mN/m", 0.005)}, None, 1),
    "piezoelectric_strip": (piezoelectric_strip, {"voltage from the face to the middle": (27.379, "V", 0.03), "curvature": (0.2191, "1/m", 0.03)}, None, 10),
    "strip_load_consolidation": (strip_load_consolidation, {
        **{f"depth {z}": (p, "", "0.04") for z, p in ((1, 0.57), (1.5, 0.44), (2, 0.35), (2.5, 0.295), (3, 0.26), (3.5, 0.236), (4, 0.22), (4.5, 0.208), (5, 0.2))},
        **{f"time {t}": (p, "", "0.04") for t, p in ((0.01, 0.77), (0.02, 0.8), (0.03, 0.79), (0.05, 0.73), (0.09, 0.615), (0.1, 0.59), (0.2, 0.42), (0.3, 0.33),
                                                      (0.4, 0.27), (0.5, 0.23), (0.6, 0.2), (0.7, 0.175), (0.8, 0.16), (0.9, 0.145), (1, 0.135))}}, None, 10),
    "current_heated_wire": (current_heated_wire, {"rise of the centre": (349.65, "degF", 0.01), "rise of the surface": (347.56, "degF", 0.01),
                                                  "heat": (341.21, "Btu/(h ft)", 0.01)}, None, 1),
    "water_table_recharge": (water_table_recharge, {f"{hour} h, {x:g} cm": (height, "cm", "6") for hour, points in RECHARGE.items()
                                                    for x, height in points.items()}, None, 5),
    "taylor_cylinder": (taylor_cylinder, {"length over the first length": (0.638, "", 0.10), "radius of the foot over the first radius": (1.78, "", 0.15)}, None, 160),
    "journal_bearing": (journal_bearing, {"Sommerfeld number": (0.1598, "", 0.002), "peak pressure over the mean": (2.49, "", 0.10),
                                          "load line to the peak": (20.0, "deg", "5"), "load line to the smallest gap": (60.0, "deg", "6")}, None, 4),
    "tesla_cell": (tesla_cell, {"frequency": (1300.0, "MHz", 0.003), "coupling": (0.0187, "", 0.05), "R/Q of a cell": (57.56, "ohm", 0.03),
                                "surface E over accelerating field": (2.0, "", 0.05), "surface B over accelerating field": (4.26, "mT/(MV/m)", 0.03)}, None, 3),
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
    return CASES[name][0](document, result.arrays() if hasattr(result, "arrays") else result.fields, result)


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
