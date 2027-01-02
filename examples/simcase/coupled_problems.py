# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Coupled problems with published answers: run each coupled_*.json of this folder and compare it with its source.

    python examples/simcase/coupled_problems.py                          # every document as shipped
    python examples/simcase/coupled_problems.py heated_tube --fine       # one document on its fine mesh

docs/packages/simcase/coupled_problems.md gives the sources, the bounds and the results of the fine meshes.
"""
import argparse
import copy
import json
from pathlib import Path

import numpy as np
from published_problems import difference, temperature_and_speed

HERE = Path(__file__).parent
PSI = 6894.757                                          # Pa


def stress_shape(structure, shape, radii, between=(-np.inf, np.inf)):
    """The hoop and the radial stress at the radii, from a fit of the stress shape {shape(r)} to the constant stress of the
    tetrahedra between two heights, each with the weight of its volume."""
    corner = structure["node_coordinates"][structure["tetrahedra"]]
    centre = corner.mean(axis=1)
    weight = np.sqrt(np.abs(np.linalg.det(corner[:, 1:] - corner[:, :1]))*((centre[:, 2] > between[0]) & (centre[:, 2] < between[1])))
    r = np.hypot(centre[:, 0], centre[:, 1])
    out = centre[:, :2]/r[:, None]
    along = np.column_stack([-out[:, 1], out[:, 0]])
    basis, there = np.column_stack(shape(r)), np.column_stack(shape(np.asarray(radii, dtype=float)))
    return [there @ np.linalg.lstsq(basis*weight[:, None], weight*np.einsum("ti,tij,tj->t", d, structure["stress"][:, :2, :2], d),
                                    rcond=None)[0] for d in (along, out)]


def necked_conductor(document, results):
    return {"rise of the hottest point": float(results["heat"].arrays()["temperature"].max() - 293.15)}


def current_heated_rod(document, results):
    temperature = results["heat"].arrays()["temperature"]
    hoop, _ = stress_shape(results["structure"].arrays(), lambda r: (np.ones_like(r), r**2), [0.0, 5e-3])
    return {"rise of the axis": float(temperature.max() - 300), "hoop stress at the surface": float(hoop[1]/1e6),
            "hoop stress on the axis": float(hoop[0]/1e6)}


def developed(fields, points, speed_axis, weight, wall, conductivity, capacity, half):
    """(heat to the fluid per length, mixed temperature, mean wall temperature) at a section: the heat from the growth of the
    fluid's heat flow between two sections, half a distance apart on either side."""
    turned = dict(fields, velocity=fields["velocity"][:, [speed_axis]])
    shift = np.zeros(3)
    shift[speed_axis] = half
    flow = []
    for step in (-1, 0, 1):
        temperature, speed = temperature_and_speed(turned, "tetrahedra", np.vstack([points + step*shift, wall + step*shift]), len(points))
        flow.append((capacity*(weight*speed*temperature[:len(points)]).sum(), (weight*speed).sum(), temperature[len(points):].mean()))
    mixed = [f[0]/(capacity*f[1]) for f in flow]
    return capacity*flow[1][1]*(mixed[2] - mixed[0])/(2*half), mixed[1], flow[1][2]


def heated_tube(document, results):
    at, w = np.polynomial.legendre.leggauss(6)
    r, turn = (at + 1)/2*1e-3, np.arange(24)*np.pi/12 + 0.1
    ring = lambda radius: np.column_stack([radius*np.cos(turn), radius*np.sin(turn), np.full(24, 10e-3)])  # noqa: E731
    points, weight = np.vstack([ring(x) for x in r]), np.repeat(w/2*1e-3*r*np.pi/12, 24)
    heat, mixed, wall = developed(results["cooling"].arrays(), points, 2, weight, ring(1e-3), 0.6, 4.1e6, 1.5e-3)
    solid = results["structure"].arrays()
    inner, outer = 1e-3, 10e-3/3
    hoop, _ = stress_shape(solid, lambda r: (np.ones_like(r), np.log(r), 1/r**2), [inner, outer], (8e-3, 12e-3))
    nodes = solid["node_coordinates"]
    radius, height = np.hypot(nodes[:, 0], nodes[:, 1]), nodes[:, 2]
    here = (height > 8e-3) & (height < 12e-3)
    # the temperature across the wall, with its growth along the tube: c0 + c1 z + c2 ln r
    drop = np.linalg.lstsq(np.column_stack([np.ones(here.sum()), height[here], np.log(radius[here])]), solid["temperature"][here],
                           rcond=None)[0][2]*np.log(inner/outer)
    return {"Nusselt number": float(heat/(np.pi*0.6*(wall - mixed))), "hoop stress inside, per degree": float(hoop[0]/PSI/-drop),
            "hoop stress outside, per degree": float(hoop[1]/PSI/-drop)}


def pressure_tube(document, results):
    solid = results["structure"].arrays()
    nodes, moved = solid["node_coordinates"], solid["displacement"]
    radius = np.hypot(nodes[:, 0], nodes[:, 1])
    inside = np.abs(radius - 0.1016) < 1e-7
    hoop, radial = stress_shape(solid, lambda r: (np.ones_like(r), 1/r**2), [0.1016, 0.1524, 0.2032])
    return {"displacement of the bore": float(np.einsum("ni,ni->n", moved[inside, :2], nodes[inside, :2]).mean()/0.1016/0.0254),
            "hoop stress inside": float(hoop[0]/PSI), "hoop stress half way": float(hoop[1]/PSI), "hoop stress outside": float(hoop[2]/PSI),
            "radial stress half way": float(radial[1]/PSI)}


def water_cooled_conductor(document, results):
    at, w = np.polynomial.legendre.leggauss(8)
    line, there = at*1e-3, np.full(64, 16e-3)
    y, z = (v.ravel() for v in np.meshgrid(line, line, indexing="ij"))
    end = np.full(8, 1e-3)
    wall = np.vstack([np.column_stack([there[:8], *pair]) for pair in ((line, -end), (line, end), (-end, line), (end, line))])
    heat, mixed, hot = developed(results["cooling"].arrays(), np.column_stack([there, y, z]), 0, np.outer(w, w).ravel()*1e-6, wall, 0.6,
                                 4.1e6, 1.5e-3)
    current = results["current"].arrays()
    corner = current["node_coordinates"][current["tetrahedra"]]
    volume = np.abs(np.linalg.det(corner[:, 1:] - corner[:, :1]))/6
    return {"Nusselt number": float(heat/(4*0.6*(hot - mixed))), "current": float((volume*current["current_density"][:, 0]).sum()/24e-3)}


#: name: (values of a result, {value: (published, unit, bound)}, the sizes of the fine mesh)
CASES = {
    "necked_conductor": (necked_conductor, {"rise of the hottest point": (144.935, "K", 0.01)}, {"": "0.5 mm"}),
    "current_heated_rod": (current_heated_rod, {
        "rise of the axis": (41.6667, "K", 0.01), "hoop stress at the surface": (77.381, "MPa", 0.03),
        "hoop stress on the axis": (-38.690, "MPa", 0.03)}, {"": "0.3 mm"}),
    "heated_tube": (heated_tube, {
        "Nusselt number": (4.364, "", 0.02), "hoop stress inside, per degree": (420.42, "psi/K", 0.04),
        "hoop stress outside, per degree": (-194.58, "psi/K", 0.04)}, {"": "0.45 mm", "bore": "0.25 mm"}),
    "pressure_tube": (pressure_tube, {
        "displacement of the bore": (0.0078666, "in", 0.01), "hoop stress inside": (50000.0, "psi", 0.03),
        "hoop stress half way": (27778.0, "psi", 0.03), "hoop stress outside": (20000.0, "psi", 0.03),
        "radial stress half way": (-7778.0, "psi", "900")}, {"": "8 mm"}),
    "water_cooled_conductor": (water_cooled_conductor, {
        "Nusselt number": (3.608, "", 0.03), "current": (68.050, "A", 0.02)}, {"": "0.35 mm"}),
}


def load(name, fine=False):
    """The document as shipped, or with its fine mesh; nothing else changes."""
    document = json.loads((HERE/f"coupled_{name}.json").read_text(encoding="utf-8"))
    if fine:
        sizes = CASES[name][2]
        document["mesh"]["element_size"] = sizes[""]
        (component,) = document["geometry"]["components"].values()
        for feature in component["features"]:
            if feature["name"] in sizes:
                feature["element_size"] = sizes[feature["name"]]
    return document


def solve(name, document):
    """{value: number} of a document of this folder, or of a changed copy of it."""
    from simcase import Document, run
    return CASES[name][0](document, run(Document.from_dict(copy.deepcopy(document)), verbose=False).results)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("names", nargs="*", metavar="name", help=f"without a name, all: {', '.join(CASES)}")
    parser.add_argument("--fine", action="store_true", help="the fine meshes")
    options = parser.parse_args()
    for name in options.names or CASES:
        print(name)
        for key, value in solve(name, load(name, options.fine)).items():
            published, unit, bound = CASES[name][1][key]
            off, _ = difference(value, published, bound)
            print(f"  {key:32s} {value:10.5g}  published {published:g} {unit:6s} {f'{off:+.3g} {unit}' if isinstance(bound, str) else f'{off:+.2%}'}")


if __name__ == "__main__":
    main()
