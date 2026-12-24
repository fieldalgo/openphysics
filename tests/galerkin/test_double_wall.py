# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Two plates with air or wool between, in the planar and the 3D pressure solver, against transfer matrices at an angle.

Between hard side walls H apart the mode cos(pi y / H) is a pair of plane waves at the angle sin(t) = pi / (k H), in every layer, and an end of
impedance rho c / cos(t) lets it out exactly. Flat layers do not couple the modes, so the drive may be anything with a part of it: +1 and -1 on
the halves of the end, whose part is 4/pi. The pressure of the mode is read by projection. The thresholds were fixed before the runs (C1 to C5)."""
from pathlib import Path
import sys
import warnings

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "_support"))
import layered_acoustics_reference as R  # noqa: E402

from galerkin.acoustics3d import _TRI5_POINTS, _TRI5_WEIGHTS, solve_acoustic_pressure_3d  # noqa: E402
from galerkin.layered_acoustics import AcousticLayer, AcousticSheet, AcousticStack  # noqa: E402
from galerkin.mesh import Mesh, rectangle_mesh  # noqa: E402
from galerkin.mesh3d import Mesh3D, box_mesh  # noqa: E402
from galerkin.perforated_plates import PerforatedPlate, computed_sharp_edge_end_resistance_factor  # noqa: E402
from galerkin.porous_acoustics import JohnsonChampouxAllard, PorousMaterialWarning  # noqa: E402
from galerkin.quadratic_mesh3d import QuadraticMesh3D  # noqa: E402
from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics  # noqa: E402

AIR = dict(mass_density=R.RHO, speed_of_sound=R.C)
GAS = dict(dynamic_viscosity=R.ETA, thermal_conductivity=R.KAPPA, specific_heat_capacity=R.CP, ambient_temperature=R.T0)
MASS = 10.0
WOOL = JohnsonChampouxAllard(**dict(zip(("porosity", "airflow_resistivity", "tortuosity", "viscous_characteristic_length", "thermal_characteristic_length",
                                         "frame_mass_density"), R.WOOL)), **GAS)
FRONT = 0.05


def plate(f):
    return -2j * np.pi * f * MASS


def height(f, angle):
    return np.pi / (2 * np.pi * f / R.C * np.sin(angle)) if angle else 0.05


def levels(depths, scale):
    """Node positions across the layers and the positions of the thin layers between them."""
    at = np.concatenate([[0.0], np.cumsum([FRONT, *depths, FRONT])])
    counts = [2 * scale, *(max(2, int(np.ceil(d / 0.025))) * scale for d in depths), 2 * scale]
    return np.concatenate([[0.0]] + [np.linspace(a, b, n + 1)[1:] for a, b, n in zip(at, at[1:], counts)]), at[1:-1]


def quiet(call, *args, **options):
    with warnings.catch_warnings():                                        # a plate beside wool is told that it might be a bonded film
        warnings.simplefilter("ignore", PorousMaterialWarning)
        return call(*args, **options)


def planar(f, angle, depths, fillings, between, scale=1):
    """(transmission loss in dB, the result) with ``between`` the impedance or plate on each inner face and ``fillings`` a material or None."""
    x, faces = levels(depths, scale)
    tall, across = height(f, angle), (12 if angle else 2) * scale
    mesh = rectangle_mesh(1.0, tall, len(x) - 1, across)
    nodes = mesh.nodes.copy()
    nodes[:, 0] = x[np.rint(nodes[:, 0] * (len(x) - 1)).astype(int)]
    t = mesh.triangles
    edges = np.unique(np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1), axis=0)
    tags = dict(mesh.boundary_edges)
    left = np.asarray(tags.pop("left"))
    upper = nodes[left].mean(axis=1)[:, 1] > tall / 2
    tags.update(low=left[~upper], high=left[upper])
    tags.update({f"face{j}": edges[np.all(np.abs(nodes[edges][:, :, 0] - at) < 1e-12, axis=1)] for j, at in enumerate(faces)})
    regions = np.searchsorted(faces, nodes[t].mean(axis=1)[:, 0])
    names = [f"layer{j}" for j in range(len(faces) + 1)]
    z = R.Z0 / np.cos(angle)
    r = quiet(solve_boundary_layer_acoustics, Mesh(nodes, t, {}, tags, regions=regions, region_names=names), frequency=f, **AIR, **GAS,
              outward_normal_velocity={"low": -1.0, "high": 1.0 if angle else -1.0}, specific_acoustic_impedance={"right": z}, slip_walls=("top", "bottom"),
              porous_regions={names[j + 1]: one for j, one in enumerate(fillings) if one is not None} or None,
              interior_impedances={f"face{j}": one for j, one in enumerate(between)})
    points, middle = r.mesh.nodes, {tuple(sorted(e)): len(r.mesh.nodes) + i for i, e in enumerate(np.asarray(r.edges).tolist())}
    g, w = np.polynomial.legendre.leggauss(6)
    s = (g + 1) / 2

    def part(*of):
        total = 0.0
        for a, b in (e for tag in of for e in np.asarray(r.mesh.boundary_edges[tag]).tolist()):
            y, p = points[a, 1] + s * (points[b, 1] - points[a, 1]), r.acoustic_pressure[[a, b, middle[min(a, b), max(a, b)]]]
            values = p[0] * (1 - s) * (1 - 2 * s) + p[1] * s * (2 * s - 1) + 4 * p[2] * s * (1 - s)
            total += abs(points[b, 1] - points[a, 1]) / 2 * w @ (values * np.cos(np.pi * y / tall * bool(angle)))
        return total * (2 if angle else 1) / tall
    return loss(part("low", "high"), part("right"), z, angle), r


def loss(front, behind, z, angle):
    return 20 * np.log10(abs((front + z * (4 / np.pi if angle else 1.0)) / 2 / behind))


def known(f, cavity, angle):
    fluid = R.GAS if cavity == "air" else R.pores(f, *R.WOOL)
    return R.transmission_loss(R.sheet(plate(f)) @ R.layer(f, fluid, 0.1, 2 * np.pi * f / R.C * np.sin(angle)) @ R.sheet(plate(f)), angle)


@pytest.mark.parametrize("cavity", ["air", "wool"])
@pytest.mark.parametrize("f", [100.0, 200.0, 500.0])
def test_c1_two_plates_at_four_angles(f, cavity):
    for angle in np.radians([0.0, 45.0, 60.0, 78.0]):
        value, _r = planar(f, angle, [0.1], [WOOL if cavity == "wool" else None], [plate(f)] * 2)
        assert abs(value - known(f, cavity, angle)) <= 0.05, np.degrees(angle)


def test_c3_the_order():
    f, angle = 500.0, np.radians(60.0)
    off = [abs(planar(f, angle, [0.1], [WOOL], [plate(f)] * 2, scale)[0] - known(f, "wool", angle)) for scale in (1, 2)]
    assert np.log2(off[0] / off[1]) >= 3


def test_c4_a_perforated_leaf_and_a_gap_against_the_closed_stack():
    """A plate, 40 mm of air, 50 mm of wool and a perforated plate glued on the wool; at an angle the holes are the same."""
    f, angle = 500.0, np.radians(45.0)
    holes = PerforatedPlate(hole_diameter=3e-3, plate_thickness=1.5e-3, open_area_ratio=0.1, dynamic_viscosity=R.ETA, porous_contact=True,
                            end_resistance_factor=computed_sharp_edge_end_resistance_factor)
    closed = AcousticStack(layers=[AcousticSheet(surface_mass_density=MASS), AcousticLayer(thickness=0.04), AcousticLayer(thickness=0.05, material=WOOL), holes], **AIR)
    # the plain face between air and wool is a layer that is all but not there
    value, _r = planar(f, angle, [0.04, 0.05], [None, WOOL], [plate(f), 1e-4, holes])
    assert abs(value - closed.transmission_loss(frequency=f, incidence_angle=angle)) <= 0.05


def test_c5_power():
    f, angle = 200.0, np.radians(45.0)
    _value, r = planar(f, angle, [0.1], [WOOL], [400.0 + plate(f), plate(f)])
    cloth = r.interior_impedance_dissipation_per_depth
    lost = r.porous_dissipation_per_depth + sum(cloth.values()) + r.impedance_absorbed_power_per_depth
    assert r.porous_dissipation_per_depth > 0 and cloth["face0"] > 0
    assert abs(lost - r.acoustic_input_power_per_depth) <= 1e-10 * r.acoustic_input_power_per_depth


def test_c2_in_3d():
    """A duct one element deep along x, the layers along z, 500 Hz at 45 degrees with wool."""
    f, angle = 500.0, np.radians(45.0)
    z_nodes, faces = levels([0.1], 1)
    tall, across = height(f, angle), 12
    box = box_mesh(0.04, tall, 1.0, 1, across, len(z_nodes) - 1)
    nodes = box.nodes.copy()
    nodes[:, 2] = z_nodes[np.rint(nodes[:, 2] * (len(z_nodes) - 1)).astype(int)]
    front = box.tagged_faces["z0"]
    upper = nodes[front].mean(axis=1)[:, 1] > tall / 2
    every, count = box.faces()
    inside = every[count == 2]
    mesh = QuadraticMesh3D(Mesh3D(nodes, box.tets.copy(), regions=np.searchsorted(faces, nodes[box.tets, 2].mean(axis=1)), region_names=["front", "wool", "back"],
                                  tagged_faces={**{tag: box.tagged_faces[tag] for tag in ("x0", "x1", "y0", "y1")}, "low": front[~upper], "high": front[upper], "end": box.tagged_faces["z1"]},
                                  interior_faces={f"face{j}": inside[np.all(np.abs(nodes[inside, 2] - at) < 1e-12, axis=1)] for j, at in enumerate(faces)}))
    z = R.Z0 / np.cos(angle)
    r = quiet(solve_acoustic_pressure_3d, mesh, frequency=f, **AIR, outward_normal_velocity={"low": -1.0, "high": 1.0}, specific_acoustic_impedance={"end": z},
              porous_regions={"wool": WOOL}, interior_impedances={"face0": plate(f), "face1": plate(f)})
    a, b, c = np.asarray(_TRI5_POINTS).T
    shape = np.stack([a * (2 * a - 1), b * (2 * b - 1), c * (2 * c - 1), 4 * a * b, 4 * b * c, 4 * c * a])

    def part(*tags):
        total = 0.0
        for six in np.concatenate([mesh.tagged_faces[tag] for tag in tags]):
            x = np.asarray(mesh.nodes)[six]
            area = np.linalg.norm(np.cross(x[1] - x[0], x[2] - x[0])) / 2
            total += area * np.asarray(_TRI5_WEIGHTS) @ ((r.acoustic_pressure[six] @ shape) * np.cos(np.pi * (x[:, 1] @ shape) / tall))
        return total * 2 / (tall * 0.04)
    assert abs(loss(part("low", "high"), part("end"), z, angle) - known(f, "wool", angle)) <= 0.1


def test_the_example(capsys):
    import runpy
    runpy.run_path(str(Path(__file__).resolve().parents[2] / "examples/galerkin/double_wall_sound.py"), run_name="__main__")
    rows = [line.split() for line in capsys.readouterr().out.splitlines()[2:]]
    assert len(rows) == 6 and all(row[3] == row[4] for row in rows) and [row[3] for row in rows[:2]] == ["10.51", "19.83"]
