# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Stress intensity factors of cracked plates in tension (NAFEMS fracture tests 1.1, 2.1 and 3).

Plane strain, 100 MPa tension along y, E = 207 GPa, nu = 0.3. K0 = sigma sqrt(pi a). Published targets (NAFEMS R0020,
"2D Test Cases in Linear Elastic Fracture Mechanics", as quoted by the Abaqus Benchmarks Guide 2016, 4.7.1, 4.7.3, 4.7.4):

- centre crack, a/b = 0.5, h/b = 1:                  K_I/K0 = 1.325
- edge crack, a/b = 0.5, h/b = 0.5:                  K_I/K0 = 3.0
- crack at 22.5 deg to the load, a/b = 0.5, h/b = 1.25:  K_I/K0 = 0.190, K_II/K0 = 0.405
- crack at 67.5 deg to the load, same plate:             K_I/K0 = 1.030, K_II/K0 = 0.370

The whole plate is meshed. The crack is a notch whose faces are 1e-9 of the crack length apart, as
``galerkin.fracture`` asks. The mesh is graded towards the crack tips.

    python examples/galerkin/verification_plate_cracks.py [--quick | --smoke]
"""
import numpy as np

from galerkin.elasticity import solve_elasticity
from galerkin.fracture import crack_tip_integrals
from galerkin.mesh import Mesh
from meshine import Domain, generate
from verification_common import run

TITLE = "NAFEMS 2D fracture tests 1.1, 2.1 and 3: cracks in plates"
REFERENCE = {"centre crack K_I/K0": (1.325, ""), "edge crack K_I/K0": (3.0, ""),
             "22.5 deg K_I/K0": (0.190, ""), "22.5 deg K_II/K0": (0.405, ""),
             "67.5 deg K_I/K0": (1.030, ""), "67.5 deg K_II/K0": (0.370, "")}
LADDER = (20, 40, 80)                       # crack half-length over the element size at the tip
CI_LADDER = LADDER[:2]
STEEL, STRESS = dict(youngs_modulus=207e9, poisson_ratio=0.3), 100e6
ANNULI = ((0.15, 0.4), (0.25, 0.6))         # of a
#: name: (half width b, half height h, half crack length a, crack angle from x in rad)
PLATES = {"centre crack": (0.02, 0.02, 0.01, 0.0), "edge crack": (0.02, 0.01, 0.01, 0.0),
          "22.5 deg": (0.05, 0.0625, 0.025, np.radians(67.5)), "67.5 deg": (0.05, 0.0625, 0.025, np.radians(22.5))}


def cracked_plate(width, height, start, end, tips, tip_size, bulk=16):
    """The rectangle [-width/2, width/2] x [-height/2, height/2] with a notch from start to end (points on one line
    through the rectangle); the element size grows away from the points in ``tips``."""
    start, end = np.asarray(start), np.asarray(end)
    length = np.linalg.norm(end - start)
    along = (end - start)/length
    normal = np.array([-along[1], along[0]])
    corners = np.array([(-width/2, -height/2), (width/2, -height/2), (width/2, height/2), (-width/2, height/2)])
    # where the crack's line leaves the rectangle, on both sides
    outline = []
    for p, q in zip(corners, np.roll(corners, -1, axis=0)):
        outline.append(p)
        dp, dq = (p - start) @ normal, (q - start) @ normal
        if dp*dq < 0:
            outline.append(p + (q - p)*dp/(dp - dq))
    outline = np.array(outline)
    side = (outline - start) @ normal
    on = np.abs(side) < 1e-12*length
    ends = outline[on][np.argsort(outline[on] @ along)]
    line = [ends[0]] + [p for p in (start, end) if min(np.linalg.norm(p - e) for e in ends) > 1e-12*length] + [ends[1]]
    domain = Domain(size=width/bulk)
    for name, sign in (('above', 1.0), ('below', -1.0)):
        half = [p for p, s, o in zip(outline, side, on) if s*sign > 0 and not o]
        # the half's own corners, ordered around the rectangle from one end of the line to the other
        reach = [(p @ along) for p in half]
        half = [p for _, p in sorted(zip(reach, half), key=lambda item: -item[0])]
        domain.add_region(name, [tuple(map(float, p)) for p in line + half])

    def size(x, y):
        distance = np.min([np.hypot(x - t[0], y - t[1]) for t in tips], axis=0)
        return np.minimum(tip_size + 3.2/bulk*distance, width/bulk)
    built = generate(domain, size_fn=size, max_points=1_000_000)
    nodes, triangles = np.asarray(built.nodes, float), np.asarray(built.triangles, int).copy()
    regions = np.asarray(built.regions, int)
    # split the nodes between the crack's ends (an end that is not a tip is a mouth and splits too)
    s, d = (nodes - start) @ along, (nodes - start) @ normal
    slack = 1e-9*length
    low = slack if any(np.allclose(start, t) for t in tips) else -slack
    high = length - slack if any(np.allclose(end, t) for t in tips) else length + slack
    slit = np.flatnonzero((np.abs(d) < slack) & (s > low) & (s < high))
    copy_of = np.arange(len(nodes))
    copy_of[slit] = len(nodes) + np.arange(len(slit))
    nodes = np.vstack([nodes, nodes[slit] - 1e-9*length*normal])
    below = regions == list(built.region_names).index('below')
    triangles[below] = copy_of[triangles[below]]
    edges = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis=1)
    unique, count = np.unique(edges, axis=0, return_counts=True)
    exterior = unique[count == 1]
    pair = nodes[exterior]
    tags = {}
    for name, axis, value in (('left', 0, -width/2), ('right', 0, width/2), ('bottom', 1, -height/2), ('top', 1, height/2)):
        tags[name] = exterior[np.all(np.abs(pair[:, :, axis] - value) < 1e-8*length, axis=1)]
    tags['crack'] = exterior[np.all(np.abs((pair - start) @ normal) < 1e-8*length, axis=1)]
    return Mesh(nodes, triangles, {k: np.unique(v) for k, v in tags.items()}, tags)


def plate(name, refinement, bulk=16, rollers=True):
    """((K_I, K_II) of the wider annulus, of the narrower one), over K0. ``rollers=False`` pulls test 3 at both ends, as our
    first model did."""
    b, h, a, angle = PLATES[name]
    if name == "edge crack":                # one crack of length a from the left edge of a plate of width b
        width, start, tip = b, (-b/2, 0.0), np.array((-b/2 + a, 0.0))
        tips, direction = [tip], np.array((1.0, 0.0))
    else:
        width, direction = 2*b, np.array((np.cos(angle), np.sin(angle)))
        start, tip = -a*direction, a*direction
        tips = [start, tip]
    mesh = cracked_plate(width, 2*h, start, tip, tips, a/refinement, bulk)
    corner = [int(np.argmin(np.linalg.norm(mesh.nodes - (x, -h), axis=1))) for x in (-width/2, width/2)]
    if "deg" in name and rollers:           # test 3 is held on rollers along the whole lower edge
        pull = {'top': (0.0, STRESS)}
        held = {(int(i), 1): 0.0 for i in mesh.boundary['bottom']} | {(corner[1], 0): 0.0}
    else:                                   # tests 1.1 and 2.1 are symmetric: pulled at both ends
        pull = {'top': (0.0, STRESS), 'bottom': (0.0, -STRESS)}
        held = {(corner[0], 0): 0.0, (corner[0], 1): 0.0, (corner[1], 1): 0.0}
    result = solve_elasticity(mesh, plane='strain', traction=pull, prescribed_displacement=held, **STEEL)
    k = crack_tip_integrals(result, mesh, position=mesh.nodes[np.argmin(np.linalg.norm(mesh.nodes - tip, axis=1))],
                            crack_direction=direction, plane='strain', traction=pull,
                            integration_annulus_radii=[(p*a, q*a) for p, q in ANNULI], **STEEL)
    k0 = STRESS*np.sqrt(np.pi*a)
    return [(float(abs(i)/k0), float(abs(ii)/k0))
            for i, ii in zip(k.opening_stress_intensity_factor, k.sliding_stress_intensity_factor)][::-1]


def solve(refinement, names=tuple(PLATES)):
    values = {}
    for name in names:
        wide, narrow = plate(name, refinement)
        values[f"{name} K_I/K0"] = wide[0]
        if "deg" in name:
            values[f"{name} K_II/K0"] = wide[1]
        values[f"{name} annulus change"] = max(abs(p - q) for p, q in zip(wide, narrow))
    return values


if __name__ == '__main__':
    run(globals())
