# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Published problems as documents: run each verification_*.json of this folder and compare it with its source.

    python examples/simcase/verification_documents.py                      # every document as it is shipped, about 4 minutes
    python examples/simcase/verification_documents.py ball_lens --fine     # one document on its fine mesh

docs/packages/simcase/verification_documents.md gives the sources, the bounds and the results of the fine meshes.
"""
import argparse
import copy
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent


def surface_crack(document, fields):
    crack = document["physics"]["crack"]["crack"]["semi_axes"]
    c, a = (float(crack[axis].split()[0])*1e-3 for axis in "xy")
    x, y, _ = fields["front_position"].T
    angle = np.arctan2(y/a, x/c)/(math.pi/2)
    known = np.isfinite(fields["opening_stress_intensity_factor"][0])
    order = np.argsort(angle[known])
    factor = fields["opening_stress_intensity_factor"][0][known][order]/(100e6*math.sqrt(math.pi*a/(1 + 1.464*(a/c)**1.65)))
    return {f"F at {at:g} of a right angle": float(np.interp(at, angle[known][order], factor)) for at in (0.25, 0.5, 0.75, 1.0)}


def peeled_beam(document, fields):
    opening, force = fields["control_displacement"]/2*1e3, 2*fields["force"]       # of one arm, mm; the document holds half of the width
    return {f"force at {at} mm": float(force[np.argmin(abs(opening - at))])
            for at in (4.85116, 5.00829, 6.74636, 6.97298, 8.9282, 9.12554)}


def rotating_blade(document, fields):
    return {f"{speed} rev/s": float(value) for speed, value in zip((0, 25, 50, 75), fields["frequency"][:, 0])}


def tensioned_microbeam(document, fields):
    return {"frequency": float(fields["frequency"][0])/1e6}


def plate_shear_buckling(document, fields):
    plate = document["physics"]["plate"]
    force = float(plate["membrane_force_per_width"][2].split()[0])*1e3
    width = document["geometry"]["domain"]["ymax"]*1e-3
    stiffness = 200e9*1e-3**3/(12*(1 - 0.3**2))
    return {f"k{i + 1}": float(factor*force*width**2/(math.pi**2*stiffness)) for i, factor in enumerate(fields["load_factor"])}


def long_cylinder_buckling(document, fields):
    return {"critical stress": float(fields["load_factor"][0])*1e6/6.35e-3/1e9}


def slot_conductor(document, fields):
    impedance = complex(fields["impedance_per_length"].ravel()[0])*1e6
    return {"resistance": impedance.real, "reactance": -impedance.imag}             # Z = R - i omega L


def graphite_crucible(document, fields):
    corner = fields["node_coordinates"][fields["triangles"]]
    (x1, y1), (x2, y2) = ((corner[:, k] - corner[:, 0]).T for k in (1, 2))
    volume = 2*math.pi*corner[:, :, 0].mean(axis=1)*abs(x1*y2 - x2*y1)/2
    return {"heat": float(fields["joule_power_density"] @ volume)}


def thermoelectric_generator(document, fields):
    nodes = fields["node_coordinates"]
    foot = (nodes[:, 2] < 1e-9) & (nodes[:, 0] < 11e-3)
    heat = abs(float(fields["reaction_heat_rate"][nodes[:, 2] > 12.5e-3 - 1e-9].sum()))
    current = abs(float(fields["electric_potential"][foot].mean()))/3.92e-3
    power = 3.92e-3*current**2
    return {"heat input": heat, "current": current, "power": power, "efficiency": 100*power/heat}


def peltier_pulse(document, fields):
    time, foil = fields["time"], fields["node_coordinates"][:, 2] > 5.8e-3 - 1e-9
    cold = fields["temperature"][:, foil].mean(axis=1) - 273.0
    pulse = time >= 100
    lowest = int(np.argmin(np.where(pulse, cold, np.inf)))
    return {"steady": float(cold[np.flatnonzero(pulse)[0]]), "lowest": float(cold[lowest]), "time of the lowest": float(time[lowest]) - 100,
            "highest": float(cold[pulse].max())}


def moisture_plate(document, fields):
    nodes = fields["node_coordinates"]
    volume = float(np.prod(np.ptp(nodes, axis=0)))
    quarter = abs(nodes[:, 2] - 1e-3) < 1e-9
    return {"concentration": float(fields["relative_humidity"][-1, quarter].mean()),
            "share of the final uptake": float((fields["moisture_mass"][-1]/volume - 0.01)/0.19)}


def plate_lens(document, fields):
    start, end, speed = fields["position"][0], fields["position"][-1], fields["velocity"][-1]
    slope = speed[:, 0]/speed[:, 2]
    # the exit line of each ray, x = height + slope z, both proportional to the height at the start
    fit = lambda value: float(start[:, 0] @ value/(start[:, 0] @ start[:, 0]))
    angle, height = fit(slope), fit(end[:, 0] - slope*end[:, 2])
    return {"focal length": -1/angle/10e-3, "focus from the middle": -height/angle/10e-3}


def settling_spheres(document, fields):
    diameter = [float(release["particle_diameter"].split()[0])*1e-3 for release in document["physics"]["beads"]["releases"].values()]
    speed = np.linalg.norm(fields["velocity"][-1], axis=1)
    return {name: float(speed[i]*diameter[i]/1e-6) for i, name in enumerate(document["physics"]["beads"]["releases"])}


def ball_lens(document, fields):
    offsets = fields["path_offsets"]
    start = fields["path_position"][offsets[:-1]]
    outward = start[:, :2]/np.linalg.norm(start[:, :2], axis=1)[:, None]
    radius = (start[:, :2]*outward).sum(axis=1)
    slope = (fields["ray_direction"][:, :2]*outward).sum(axis=1)/fields["ray_direction"][:, 2]
    height = (fields["position"][:, :2]*outward).sum(axis=1)
    focus = fields["position"][:, 2] - height/slope
    return {"focal length": float((-radius/slope).mean())*1e3, "back focal length": float(focus.mean())*1e3 - 2.5}


#: document: (its values, {value: (published, unit, bound)}, the fine mesh). A bound is a share of the published value, or a number with the unit if it is a string.
CASES = {
    "surface_crack_semi_ellipse": (surface_crack, dict(zip(
        (f"F at {at:g} of a right angle" for at in (0.25, 0.5, 0.75, 1.0)), ((v, "", 0.03) for v in (1.142, 1.182, 1.218, 1.230)))), "0.3 mm"),
    "surface_crack_half_circle": (surface_crack, dict(zip(
        (f"F at {at:g} of a right angle" for at in (0.25, 0.5, 0.75, 1.0)), ((v, "", 0.03) for v in (1.157, 1.104, 1.075, 1.062)))), "0.2 mm"),
    "peeled_beam": (peeled_beam, {"force at 4.85116 mm": (6.89090, "N", 0.04), "force at 5.00829 mm": (6.78854, "N", 0.04),
                                  "force at 6.74636 mm": (5.83393, "N", 0.04), "force at 6.97298 mm": (5.75772, "N", 0.04),
                                  "force at 8.9282 mm": (5.06475, "N", 0.05), "force at 9.12554 mm": (4.93281, "N", 0.05)}, "0.7 mm"),
    "rotating_blade_flapwise": (rotating_blade, {"0 rev/s": (23.68, "Hz", 0.02), "25 rev/s": (41.74, "Hz", 0.02), "50 rev/s": (72.10, "Hz", 0.02),
                                                 "75 rev/s": (104.27, "Hz", 0.02)}, "7 mm"),
    "rotating_blade_edgewise": (rotating_blade, {"0 rev/s": (23.68, "Hz", 0.02), "25 rev/s": (33.42, "Hz", 0.02), "50 rev/s": (51.95, "Hz", 0.02),
                                                 "75 rev/s": (72.44, "Hz", 0.02)}, "7 mm"),
    "tensioned_microbeam": (tensioned_microbeam, {"frequency": (8.300, "MHz", 0.02)}, "0.125 um"),
    "plate_shear_buckling": (plate_shear_buckling, {"k1": (7.07, "", 0.01), "k2": (7.97, "", 0.01)}, [96, 64]),
    "long_cylinder_buckling": (long_cylinder_buckling, {"critical stress": (0.281, "GPa", 0.02)}, [81, 32]),
    "slot_conductor": (slot_conductor, {"resistance": (175.0, "uOhm/m", 0.01), "reactance": (471.0, "uOhm/m", 0.01)}, "0.314 mm"),
    "graphite_crucible": (graphite_crucible, {"heat": (18.9, "W", 0.03)}, "1 mm"),
    "thermoelectric_generator": (thermoelectric_generator, {"heat input": (11.07, "W", 0.01), "current": (16.37, "A", 0.01),
                                                            "power": (1.05, "W", 0.015), "efficiency": (9.49, "%", 0.01)}, "1.25 mm"),
    "peltier_pulse": (peltier_pulse, {"steady": (-63.0, "C", "2"), "lowest": (-72.0, "C", "3"), "time of the lowest": (1.0, "s", "0.5"),
                                      "highest": (-41.0, "C", "5")}, "0.125 mm"),
    "moisture_plate": (moisture_plate, {"concentration": (0.17105, "kg/m^3", 0.005), "share of the final uptake": (0.8628, "", 0.005)}, "0.125 mm"),
    "plate_lens": (plate_lens, {"focal length": (2.67, "D", 0.03), "focus from the middle": (1.24, "D", 0.03)}, "0.3125 mm"),
    "settling_spheres": (settling_spheres, {"glass_small": (41.17, "", 0.10), "glass_large": (362.70, "", 0.04), "steel": (280.42, "", 0.04)}, None),
    "ball_lens": (ball_lens, {"focal length": (3.67, "mm", 0.01), "back focal length": (1.17, "mm", "0.037")}, "0.4 mm"),
}


def load(name, fine=False):
    """The document as shipped, or with its fine mesh; nothing else changes."""
    document = json.loads((HERE/f"verification_{name}.json").read_text(encoding="utf-8"))
    size = CASES[name][2]
    if fine and size is not None:
        document["mesh"] = {"subdivision_count": size} if isinstance(size, list) else document["mesh"] | {"element_size": size}
        if name == "graphite_crucible":                 # the size of the bodies and the coil, not of the air around them
            document["mesh"]["element_size"] = "50 mm"
            for feature in document["geometry"]["components"]["furnace"]["features"]:
                feature["element_size"] = size
    return document


def solve(name, document):
    """{value: number} of a document of this folder, or of a changed copy of it."""
    from simcase import Document, run
    result = run(Document.from_dict(copy.deepcopy(document)))
    return CASES[name][0](document, result.arrays())


def difference(value, published, bound):
    """(difference, its bound): both a share, or both in the unit of the value when the bound is a string."""
    return (value - published, float(bound)) if isinstance(bound, str) else (value/published - 1, bound)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("names", nargs="*", metavar="name", help=f"all of them by default: {', '.join(CASES)}")
    parser.add_argument("--fine", action="store_true", help="the fine meshes (20 minutes for all of them)")
    options = parser.parse_args()
    for name in options.names or CASES:
        print(name)
        for key, value in solve(name, load(name, options.fine)).items():
            published, unit, bound = CASES[name][1][key]
            off, _ = difference(value, published, bound)
            print(f"  {key:28s} {value:10.5g}  published {published:g} {unit:7s} {f'{off:+.3g} {unit}' if isinstance(bound, str) else f'{off:+.2%}'}")


if __name__ == "__main__":
    main()
