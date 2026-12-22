# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Flux lines and torque of a small four-pole magnet motor at a fixed current (2D section, SI units).

    python examples/galerkin/magnet_motor_torque.py [--quick] [--output magnet_motor_torque.png]

A magnetostatic sweep over rotor angles. ``--quick`` uses a coarse mesh and fewer angles.
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from galerkin.mesh import Mesh, disk_mesh, layered_annulus_mesh  # noqa: E402
from galerkin.rotating_machine import solve_rotating_machine_static  # noqa: E402

ROTOR_IRON, MAGNET, SLIDING, STATOR_BORE, WINDING, YOKE = 0.020, 0.024, 0.025, 0.026, 0.030, 0.040  # m, outer radii
AXIAL_LENGTH = 0.050  # m
REMANENCE, MAGNET_PERMEABILITY, IRON_PERMEABILITY = 1.2, 1.05, 1000.0  # T, -, -
TURNS, CURRENT = 10, 10.0  # turns per coil side, A
SIDE_ANGLE = np.pi / 6  # rad: arc of one coil side; the sides are centred at 0, 90, 180 and 270 degrees


def by_angle(mesh, layer, name):
    """The mesh with region ``layer`` split by ``name(angle)``, the angle being that of each centroid."""
    x, y = mesh.nodes[mesh.triangles].mean(axis=1).T
    angle = np.arctan2(y, x) % (2 * np.pi)
    labels = [name(a) if mesh.region_names[r] == layer else mesh.region_names[r]
              for r, a in zip(mesh.regions, angle)]
    names = sorted(set(labels))
    return Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges,
                [names.index(label) for label in labels], names)


def coil_side(angle):
    quarter = round(angle / (np.pi / 2))
    if abs(angle - quarter * np.pi / 2) > SIDE_ANGLE / 2:
        return "gap_between_sides"
    return "side_plus" if quarter % 2 == 0 else "side_minus"


def radial_magnetization(x, y):
    """Four poles, each a quarter of the ring, magnetized outwards and inwards in turn."""
    pole = np.floor((np.arctan2(y, x) % (2 * np.pi)) / (np.pi / 2))
    return (REMANENCE * np.where(pole % 2 == 0, 1.0, -1.0) / np.hypot(x, y))[:, None] * np.column_stack([x, y])


def motor_meshes(n):
    """Rotor and stator with ``n`` nodes on the sliding circle; ``n / 96`` scales the radial divisions."""
    f = n // 96
    # Alternating diagonals: the default split gives the torque an offset tied to the mesh orientation.
    rotor = disk_mesh([ROTOR_IRON, MAGNET, SLIDING], [6 * f, 3 * f, f], n, ["rotor_iron", "magnet", "rotor_gap"],
                      diagonals="alternating")
    stator = layered_annulus_mesh(SLIDING, [STATOR_BORE, WINDING, YOKE], [f, 3 * f, 4 * f], n,
                                  ["stator_gap", "winding", "yoke"], diagonals="alternating")
    return rotor, by_angle(stator, "winding", coil_side)


def solve(n, steps):
    rotor, stator = motor_meshes(n)
    # Whole mesh pitches over half a turn, which is one electrical period of a four-pole machine.
    angle = 2 * np.pi / n * np.arange(0, n // 2 + 1, n // 2 // steps)
    air = {"rotor_gap": 1.0, "stator_gap": 1.0, "side_plus": 1.0, "side_minus": 1.0, "gap_between_sides": 1.0}
    machine = dict(rotor_angle=angle, length=AXIAL_LENGTH, integration_annulus_radii=(MAGNET, SLIDING),
                   relative_permeability={"rotor_iron": IRON_PERMEABILITY, "yoke": IRON_PERMEABILITY, **air},
                   permanent_magnet={"magnet": (radial_magnetization, MAGNET_PERMEABILITY)},
                   windings={"coil": {"side_plus": 2 * TURNS, "side_minus": -2 * TURNS}},  # two sides per region
                   prescribed_magnetic_vector_potential={"outer": 0.0})
    driven = solve_rotating_machine_static(rotor, stator, current={"coil": CURRENT}, **machine)
    idle = solve_rotating_machine_static(rotor, stator, current={"coil": 0.0}, **machine)
    return rotor, stator, angle, driven, idle


def torque_from_flux_linkage(angle, linkage):
    """I d(lambda)/d(angle) from the magnets' flux linkage alone, by the derivative of its Fourier series."""
    wave = np.fft.rfft(linkage[:-1])
    order = np.arange(len(wave)) * 2 * np.pi / angle[-1]
    order[-1] = 0.0  # the highest harmonic of an even sample count has no defined derivative
    return CURRENT * np.append(d := np.fft.irfft(1j * order * wave, len(linkage) - 1), d[0])


def draw(path, rotor, stator, angle, driven, reference):
    index = int(np.argmax(driven.torque))
    turn = angle[index]
    rotation = np.array([[np.cos(turn), np.sin(turn)], [-np.sin(turn), np.cos(turn)]])
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.0, 4.3), dpi=150, layout="constrained")
    potentials = driven.rotor_magnetic_vector_potential[index], driven.stator_magnetic_vector_potential[index]
    top = max(abs(p).max() for p in potentials)
    levels = np.linspace(-top, top, 22)
    fills = {"rotor_iron": "0.85", "yoke": "0.85", "side_plus": "#f9b998", "side_minus": "#cce3fd"}
    for mesh, nodes, potential in ((rotor, rotor.nodes @ rotation * 1e3, potentials[0]),
                                   (stator, stator.nodes * 1e3, potentials[1])):
        for name, color in fills.items():
            if name in mesh.region_names:
                chosen = mesh.triangles[mesh.regions == mesh.region_names.index(name)]
                left.tripcolor(nodes[:, 0], nodes[:, 1], chosen, np.zeros(len(chosen)), rasterized=True,
                               cmap=matplotlib.colors.ListedColormap([color]))
        left.tricontour(nodes[:, 0], nodes[:, 1], mesh.triangles, potential, levels=levels, colors="0.15",
                        linewidths=0.8, linestyles="solid")
    for radius in (ROTOR_IRON, MAGNET, STATOR_BORE, WINDING, YOKE):
        left.add_patch(plt.Circle((0, 0), radius * 1e3, fill=False, color="0.5", linewidth=0.7))
    for pole in range(4):
        a = turn + (pole + 0.5) * np.pi / 2
        left.text(17 * np.cos(a), 17 * np.sin(a), "NS"[pole % 2], ha="center", va="center", fontsize=11,
                  bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.5})
    left.set(xlabel="x [mm]", ylabel="y [mm]", title=f"Flux lines at {np.degrees(turn):.0f}° rotor angle",
             xlim=(-42, 42), ylim=(-42, 42))
    left.set_aspect("equal")
    right.axhline(0, color="0.6", linewidth=0.8)
    right.plot(np.degrees(angle), driven.torque, color="#257de0", linewidth=2, label="Torque from the field")
    right.plot(np.degrees(angle), reference, "o", color="#f47230", markersize=5,
               label="Current × slope of flux linkage")
    right.set(xlabel="Rotor angle [°]", ylabel="Torque [N m]", title=f"Torque at {CURRENT:g} A",
              xticks=range(0, 181, 45))
    right.margins(y=0.2)
    right.grid(color="0.9")
    right.spines[["top", "right"]].set_visible(False)
    right.legend(frameon=False, loc="upper right", fontsize=9)
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="coarse mesh and fewer angles")
    parser.add_argument("--output", default="magnet_motor_torque.png")
    options = parser.parse_args(argv)
    results = []
    for n, steps in ((96, 24),) if options.quick else ((96, 48), (192, 48), (384, 48)):
        rotor, stator, angle, driven, idle = solve(n, steps)
        reference = torque_from_flux_linkage(angle, idle.flux_linkage["coil"])
        values = {"nodes_on_circle": n, "maximum_torque": float(driven.torque.max()),
                  "angle_of_maximum": float(np.degrees(angle[np.argmax(driven.torque)])),
                  "cogging_torque": float(abs(idle.torque).max()),
                  "difference": float(abs(driven.torque - reference).max() / driven.torque.max())}
        results.append(values)
        print(f"{n:4d} nodes on the circle: largest torque {values['maximum_torque']:.4f} N m at "
              f"{values['angle_of_maximum']:.1f} deg; largest difference from I dlambda/dangle "
              f"{100 * values['difference']:.2f} %; torque without current {values['cogging_torque']:.1e} N m")
    draw(options.output, rotor, stator, angle, driven, reference)
    return results


if __name__ == "__main__":
    main()
