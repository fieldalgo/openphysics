# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.acoustics3d against stored scikit-fem values on the same meshes with the same discretization.

The records are independent scikit-fem P1/P2 solves on the registered M-box and M-oct meshes (rebuilt
by tests/galerkin/reference_values/scikit-fem/acoustics3d_meshes.py with NumPy only). Each level's
canonical mesh hash in the record is checked first against the mesh galerkin solves on; then the
eigenfrequencies agree within 1e-10 relative and the complex nodal pressures within 1e-10 of their
largest magnitude, nodes matched by coordinates. Thresholds registered before the values were seen.
"""
from pathlib import Path

import numpy as np
import pytest

from reference_loader import load_reference
from galerkin.acoustics3d import solve_acoustic_modes_3d, solve_acoustic_pressure_3d
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from test_acoustics3d import C, RHO, RHO_C, V0, canonical_sha256, octant_shell

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
#: each record loaded by a literal file name (the record audit looks for it)
RECORDS = {
    "box_modes": lambda: load_reference(HERE / "acoustics3d_box_modes.json"),
    "tube_p1": lambda: load_reference(HERE / "acoustics3d_tube_p1.json"),
    "tube_p2": lambda: load_reference(HERE / "acoustics3d_tube_p2.json"),
    "shell_p1": lambda: load_reference(HERE / "acoustics3d_shell_p1.json"),
    "shell_p2": lambda: load_reference(HERE / "acoustics3d_shell_p2.json"),
}
FREQUENCY_TOL = 1e-10
PRESSURE_TOL = 1e-10


def lifted(mesh, order):
    return mesh if order == 1 else QuadraticMesh3D.from_mesh(mesh)


def matched_pressure(mesh_space, pressure, coordinates, stored):
    """The galerkin pressure at the record's coordinates (matched to 1e-12), against the stored values."""
    nodes = mesh_space.nodes
    key = {tuple(np.round(p, 12)): i for i, p in enumerate(nodes)}
    assert len(key) == len(nodes)
    index = np.array([key[tuple(np.round(p, 12))] for p in coordinates])
    assert len(set(index)) == len(index) == len(nodes)
    assert np.max(np.abs(nodes[index] - coordinates)) <= 1e-12
    mine = pressure[index]
    return float(np.max(np.abs(mine - stored)) / np.max(np.abs(stored)))


def test_box_eigenfrequencies():
    ref = RECORDS["box_modes"]()
    for level in ref.inputs["levels"]:
        order = 1 if level["element"] == "P1" else 2
        mesh = box_mesh(1.0, 0.8, 0.6, *level["divisions"])
        assert canonical_sha256(mesh) == level["canonical_hash"]
        f = solve_acoustic_modes_3d(lifted(mesh, order), mass_density=RHO, speed_of_sound=C, mode_count=11).frequency
        stored = ref.arrays[f"frequency_P{order}_s{level['s']}"]
        diff = float(np.max(np.abs(f[1:] - stored) / stored))
        print(f"box P{order} s={level['s']}: max relative {diff:.2e}")
        assert diff <= FREQUENCY_TOL, diff


@pytest.mark.parametrize("name,order", [("tube_p1", 1), ("tube_p2", 2)])
def test_tube_pressure(name, order):
    ref = RECORDS[name]()
    impedances = {key: complex(v["real_Pa_s_per_m"], v["imag_Pa_s_per_m"]) for key, v in ref.inputs["impedances"].items()}
    for level in ref.inputs["levels"]:
        n = level["N"]
        mesh = box_mesh(1.0, 0.1, 0.1, *level["divisions"])
        assert canonical_sha256(mesh) == level["canonical_hash"]
        space = lifted(mesh, order)
        for zkey, z in impedances.items():
            p = solve_acoustic_pressure_3d(space, frequency=343.0, mass_density=RHO, speed_of_sound=C,
                                           outward_normal_velocity={"x0": -V0},
                                           specific_acoustic_impedance={"x1": z}).acoustic_pressure
            diff = matched_pressure(space, p, ref.arrays[f"coordinates_N{n}"], ref.arrays[f"pressure_N{n}_{zkey}"])
            print(f"tube P{order} N={n} {zkey}: {diff:.2e}")
            assert diff <= PRESSURE_TOL, diff


@pytest.mark.parametrize("name,order", [("shell_p1", 1), ("shell_p2", 2)])
def test_shell_pressure(name, order):
    ref = RECORDS[name]()
    omega = ref.inputs["omega_rad_per_s"]
    for level in ref.inputs["levels"]:
        mesh = octant_shell(level["N"], level["M"])
        assert canonical_sha256(mesh) == level["canonical_hash"]
        space = lifted(mesh, order)
        p = solve_acoustic_pressure_3d(space, frequency=omega / (2 * np.pi), mass_density=RHO, speed_of_sound=C,
                                       outward_normal_velocity={"inner": -V0},
                                       specific_acoustic_impedance={"outer": RHO_C}).acoustic_pressure
        s = level["s"]
        diff = matched_pressure(space, p, ref.arrays[f"coordinates_s{s}"], ref.arrays[f"pressure_s{s}"])
        print(f"shell P{order} s={s}: {diff:.2e}")
        assert diff <= PRESSURE_TOL, diff
