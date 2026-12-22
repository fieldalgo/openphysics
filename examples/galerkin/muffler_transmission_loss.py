# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Transmission loss of a simple expansion-chamber muffler (3D, time-harmonic, SI units).

    python examples/galerkin/muffler_transmission_loss.py [--quick] [--output muffler_transmission_loss.png]

A square duct widens into a chamber and narrows again. By symmetry one quarter of the section is meshed.
``--quick`` uses a coarse mesh and few frequencies.
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from galerkin.acoustics3d import solve_acoustic_pressure_3d  # noqa: E402
from galerkin.mesh3d import Mesh3D, box_mesh  # noqa: E402
from galerkin.quadratic_mesh3d import QuadraticMesh3D  # noqa: E402

DENSITY, SOUND_SPEED = 1.2, 343.0  # kg/m^3, m/s
IMPEDANCE = DENSITY * SOUND_SPEED  # Pa s/m, of a plane wave
PIPE, CHAMBER = 0.04, 0.12  # m: side lengths of the square pipe and of the square chamber
PIPE_LENGTH, CHAMBER_LENGTH = 0.10, 0.24  # m
PISTON_SPEED = 0.01  # m/s
# The chamber's first cross mode that the centred, symmetric pipe can excite; higher waves then propagate in it.
CUT_ON = SOUND_SPEED / CHAMBER  # Hz


def muffler_mesh(cells):
    """Quarter section (y, z >= 0): cubes of side PIPE / 2 / cells, each cut into tetrahedra, second order."""
    h = PIPE / 2 / cells
    total = 2 * PIPE_LENGTH + CHAMBER_LENGTH
    side = CHAMBER / 2
    block = box_mesh(total, side, side, round(total / h), round(side / h), round(side / h))
    x, y, z = block.nodes[block.tets].mean(axis=1).T
    in_pipe = (y < PIPE / 2) & (z < PIPE / 2)
    in_chamber = (x > PIPE_LENGTH) & (x < PIPE_LENGTH + CHAMBER_LENGTH)
    tets = block.tets[in_pipe | in_chamber]
    used, tets = np.unique(tets, return_inverse=True)
    nodes, tets = block.nodes[used], tets.reshape(-1, 4)
    # A face that only one tetrahedron has is on the outside. List its corners so that the normal points outwards.
    faces = tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3)
    opposite = tets.ravel()
    _, first, count = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
    faces, opposite = faces[first[count == 1]], opposite[first[count == 1]]
    a, b, c = np.moveaxis(nodes[faces], 1, 0)
    inward = np.sum(np.cross(b - a, c - a) * (a - nodes[opposite]), axis=1) < 0
    faces[inward] = faces[inward][:, ::-1]
    inlet, outlet = (np.all(abs(nodes[faces, 0] - end) < 1e-9, axis=1) for end in (0.0, total))
    return QuadraticMesh3D(Mesh3D(nodes, tets, tagged_faces={
        "inlet": faces[inlet], "outlet": faces[outlet], "wall": faces[~inlet & ~outlet]}))


def plane_wave_loss(frequency):
    """Transmission loss [dB] when only plane waves exist, from the area ratio and the chamber length."""
    ratio = (CHAMBER / PIPE) ** 2
    phase = 2 * np.pi * np.asarray(frequency) / SOUND_SPEED * CHAMBER_LENGTH
    return 10 * np.log10(1 + 0.25 * (ratio - 1 / ratio) ** 2 * np.sin(phase) ** 2)


def solve(mesh, frequency):
    """Drive the inlet, let the wave leave at the outlet, and compare incident with transmitted power."""
    result = solve_acoustic_pressure_3d(mesh, frequency=frequency, mass_density=DENSITY, speed_of_sound=SOUND_SPEED,
                                        outward_normal_velocity={"inlet": -PISTON_SPEED},  # into the air
                                        specific_acoustic_impedance={"outlet": IMPEDANCE})
    pressure = result.acoustic_pressure
    at = {tag: pressure[mesh.boundary[tag]].mean() for tag in ("inlet", "outlet")}
    incident = (at["inlet"] + IMPEDANCE * PISTON_SPEED) / 2  # the part of the inlet wave that travels inwards
    return pressure, float(20 * np.log10(abs(incident / at["outlet"])))


def draw(path, mesh, pressure, shown, frequencies, loss):
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(8.0, 6.0), dpi=150, layout="constrained",
                                      gridspec_kw={"height_ratios": [1, 1.4]})
    # Outside faces on the z = 0 symmetry plane, mirrored in y; each six-node face is drawn as four triangles.
    faces = mesh.tagged_faces["wall"]
    faces = faces[(abs(mesh.nodes[faces, 2]) < 1e-9).all(axis=1)]
    faces = faces[:, [[0, 3, 5], [3, 1, 4], [5, 4, 2], [3, 4, 5]]].reshape(-1, 3)
    for sign in (1, -1):
        drawn = top.tripcolor(mesh.nodes[:, 0] * 1e3, sign * mesh.nodes[:, 1] * 1e3, faces, abs(pressure),
                              shading="gouraud", cmap="Blues", vmin=0, vmax=abs(pressure).max(), rasterized=True)
    fig.colorbar(drawn, ax=top, label="Pressure amplitude [Pa]")
    top.set(xlabel="x [mm]", ylabel="y [mm]", title=f"Pressure amplitude at {shown:.0f} Hz, mid-plane")
    top.set_aspect("equal")
    curve = np.linspace(1, frequencies[-1], 600)
    bottom.axvspan(CUT_ON, max(frequencies[-1], CUT_ON) * 1.02, color="0.93")
    bottom.plot(curve, plane_wave_loss(curve), color="#257de0", linewidth=2, label="Plane-wave formula")
    bottom.plot(frequencies, loss, "o", color="#f47230", markersize=5, clip_on=False, label="Computed")
    bottom.set(xlabel="Frequency [Hz]", ylabel="Transmission loss [dB]", xlim=(0, frequencies[-1] * 1.02),
               ylim=(0, 1.3 * max(loss)))
    if frequencies[-1] > CUT_ON:
        bottom.text((CUT_ON + frequencies[-1] * 1.02) / 2, 1.2 * max(loss), "formula\nnot valid", ha="center", va="center",
                    fontsize=9)
    bottom.legend(frameon=False, loc="upper left", ncols=2)
    bottom.grid(color="0.9")
    bottom.spines[["top", "right"]].set_visible(False)
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="coarse mesh and few frequencies")
    parser.add_argument("--output", default="muffler_transmission_loss.png")
    options = parser.parse_args(argv)
    peak = SOUND_SPEED / (4 * CHAMBER_LENGTH)  # Hz, chamber a quarter wave long
    if options.quick:
        cells, frequencies = 1, peak * np.array([1.0, 2.0, 3.0])
    else:
        cells, frequencies = 2, np.arange(150.0, 3151.0, 150.0)
    mesh = muffler_mesh(cells)
    solutions = [solve(mesh, f) for f in frequencies]
    loss = np.array([value for _, value in solutions])
    difference = loss - plane_wave_loss(frequencies)
    print(f"{mesh.num_tets} second-order tetrahedra, {mesh.num_nodes} nodes")
    print(f"First cross mode the pipe can excite in the chamber: {CUT_ON:.0f} Hz")
    print("frequency [Hz]  computed [dB]  plane-wave formula [dB]  difference [dB]")
    for f, value, d in zip(frequencies, loss, difference):
        print(f"{f:14.1f}  {value:13.2f}  {value - d:23.2f}  {d:15.2f}{'' if f < CUT_ON else '  (formula not valid)'}")
    shown = 0 if options.quick else int(np.argmin(abs(frequencies - 1000)))
    draw(options.output, mesh, solutions[shown][0], frequencies[shown], frequencies, loss)
    return {"frequency": frequencies, "transmission_loss": loss, "difference": difference}


if __name__ == "__main__":
    main()
