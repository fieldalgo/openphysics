# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Random base vibration of a clamped aluminium beam under a NAVMAT-type acceleration spectrum."""
import numpy as np

from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.random_vibration3d import solve_random_vibration_3d

G = 9.80665  # m/s^2 per g


def cantilever_random_vibration(*, refinement=2, mode_count=6):
    """Return the mesh and the response to a vertical base PSD with 2 % damping in every mode."""
    # Mirror-symmetric diagonals: lateral modes take no vertical load. Ten-node tetrahedra: linear ones are too stiff in bending.
    mesh = QuadraticMesh3D.from_mesh(box_mesh(0.12, 0.018, 0.012, 8 * refinement, refinement, refinement, diagonals="alternating"))
    clamp = {(node, axis): 0.0 for node in mesh.boundary["x0"] for axis in range(3)}
    # 20-80 Hz rising 3 dB/octave, 0.04 g^2/Hz to 350 Hz, falling 3 dB/octave to 2000 Hz.
    frequency = np.array([20.0, 80.0, 350.0, 2000.0])
    psd = G**2 * np.array([0.01, 0.04, 0.04, 0.007])
    root = np.flatnonzero(np.isin(mesh.tets, mesh.boundary["x0"]).any(axis=1))
    response = solve_random_vibration_3d(
        mesh, youngs_modulus=70e9, poisson_ratio=0.33, mass_density=2700.0, prescribed_displacement=clamp,
        excitation_direction=(0.0, 0.0, 1.0), frequency=frequency, base_acceleration_spectral_density=psd,
        mode_count=mode_count, modal_damping_ratio=0.02, response_nodes=mesh.boundary["x1"],
        response_elements=root,
    )
    return mesh, response


if __name__ == "__main__":
    mesh, response = cantilever_random_vibration()
    print(f"input {response.input_rms_acceleration / G:.3f} g rms over {response.frequency.size} frequencies")
    print("mode   frequency (Hz)   effective mass fraction")
    for i, (f, m) in enumerate(zip(response.natural_frequency, response.effective_mass), start=1):
        print(f"{i:4d}   {f:14.2f}   {m / response.total_mass:23.4f}")
    captured = response.effective_mass.sum() / response.all_mode_effective_mass
    print(f"captured {captured:.4f} of the all-mode effective mass")
    tip = mesh.boundary["x1"]
    print(f"tip: {1e6 * response.rms_displacement[tip, 2].mean():.2f} um rms relative displacement, "
          f"{response.rms_acceleration[tip, 2].mean() / G:.2f} g rms absolute acceleration")
    # The stress has no limit at the edge of the clamped face: this value grows with every refinement.
    print(f"rms axial stress of the elements at the clamp: at most {response.rms_stress[:, 0, 0].max() / 1e6:.2f} MPa on this mesh")
