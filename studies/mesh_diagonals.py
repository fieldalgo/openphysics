# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How far symmetric problems miss their symmetry on structured meshes cut along one diagonal direction.

    python studies/mesh_diagonals.py [case ...]        # all cases in about 20 s; the names are the functions below

Each case is mirror-symmetric (the ring: axisymmetric), so the printed asymmetry is zero for the exact answer. It
is half the largest difference between a field and its mirror image, over the largest value of the field. The
table is in docs/packages/galerkin/mesh_diagonals.md.
"""
from pathlib import Path
import sys

import numpy as np

from galerkin.mesh import layered_annulus_mesh, rectangle_mesh
from galerkin.mesh3d import box_mesh

SPLITS = ("uniform", "alternating")


def say(case, mesh, split, **values):
    print(f"{case:8s} {mesh:12s} {split:12s} " + "  ".join(f"{k} {v:.2e}" for k, v in values.items()), flush=True)


def odd(u):
    return float(abs(u + u[:, ::-1]).max() / 2)


def even(u):
    return float(abs(u - u[:, ::-1]).max() / 2)


def block():
    """Plane strain, bottom clamped, uniform pressure on top."""
    from galerkin.elasticity import solve_elasticity
    for n in (8, 16, 32):
        for split in SPLITS:
            r = solve_elasticity(rectangle_mesh(1.0, 1.0, n, n, split), youngs_modulus=1.0, poisson_ratio=0.3,
                                 plane="strain", traction={"top": (0.0, -1.0)},
                                 prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0})
            u = r.displacement.reshape(n + 1, n + 1, 2)
            say("block", f"{n}x{n}", split, asymmetry=max(odd(u[..., 0]), even(u[..., 1])) / abs(u).max())


def ring():
    """A two-layer ring under inner pressure, held against rigid motion only: no point may turn."""
    from galerkin.elasticity import solve_elasticity
    for n in (24, 48, 96):
        for split in SPLITS:
            k = n // 24
            m = layered_annulus_mesh(0.02, [0.03, 0.05], [2 * k, 3 * k], n, ["a", "b"], diagonals=split)
            r = solve_elasticity(m, youngs_modulus={"a": 200e9, "b": 3e9}, poisson_ratio=0.3, plane="strain",
                                 prescribed_displacement={(0, 1): 0.0, (n // 2, 1): 0.0, (n // 4, 0): 0.0},
                                 traction={"inner": lambda p, normal: -1e6 * normal})
            x, u = m.nodes, r.displacement
            radius = np.hypot(x[:, 0], x[:, 1])
            radial = (u * x).sum(axis=1) / radius
            turning = (u[:, 1] * x[:, 0] - u[:, 0] * x[:, 1]) / radius
            say("ring", f"n_theta {n}", split, asymmetry=abs(turning).max() / abs(radial).max())


def cavity():
    """Stokes flow in a square under a symmetric lid; corner cells cut so that no triangle has three wall nodes."""
    from galerkin.mesh import Mesh
    from galerkin.stokes import solve_stokes
    still = (0.0, 0.0)
    for n in (8, 16):
        for split in SPLITS:
            m = rectangle_mesh(1.0, 1.0, n, n, split)
            t = m.triangles.copy()
            for i, j in ((0, 0), (n - 1, 0), (0, n - 1), (n - 1, n - 1)):
                a, q = j * (n + 1) + i, 2 * (j * n + i)
                b, c, d = a + 1, a + n + 2, a + n + 1
                t[q:q + 2] = [[a, b, c], [a, c, d]] if (i == 0) == (j == 0) else [[a, b, d], [b, c, d]]
            m = Mesh(m.nodes, t, m.boundary, m.boundary_edges)
            r = solve_stokes(m, dynamic_viscosity=1.0, prescribed_velocity={
                "left": still, "right": still, "bottom": still,
                "top": lambda x, y: np.stack([16 * x**2 * (1 - x)**2, 0 * x], -1)})
            v = np.asarray(r.velocity)[:(n + 1)**2].reshape(n + 1, n + 1, 2)
            say("cavity", f"{n}x{n}", split, asymmetry=max(even(v[..., 0]), odd(v[..., 1])) / abs(v).max())


def guide():
    """A square core (relative permittivity 4 in 2): its two lowest modes are one pair."""
    from galerkin.waveguide import solve_waveguide_modes
    for n in (16, 32):
        for split in SPLITS:
            m = rectangle_mesh(3e-6, 3e-6, n, n, split)
            c = m.nodes[m.triangles].mean(axis=1)
            permittivity = np.where((abs(c - 1.5e-6) < 0.5626e-6).all(axis=1), 4.0, 2.0)
            v = np.real(solve_waveguide_modes(m, relative_permittivity=permittivity, vacuum_wavelength=1.55e-6,
                                              target_effective_index=2.0, search_mode_count=2).effective_index)
            say("guide", f"{n}x{n}", split, index_difference=abs(v[0] - v[1]))


def topology():
    """A cantilever clamped on the left, sheared on the right: the design is symmetric top to bottom."""
    from galerkin.topology_optimization import optimize_compliance
    for ny in (20, 40):
        for split in SPLITS:
            nx = 2 * ny
            r = optimize_compliance(rectangle_mesh(2.0, 1.0, nx, ny, split), youngs_modulus=1.0, poisson_ratio=0.3,
                                    plane="stress", volume_fraction=0.4, filter_radius=0.1, iteration_limit=60,
                                    prescribed_displacement={("left", 0): 0.0, ("left", 1): 0.0},
                                    traction={"right": (0.0, -1.0)})
            d = np.asarray(r.filtered_density).reshape(ny, nx, 2).mean(axis=2)
            say("topology", f"{nx}x{ny}", split, density_difference=abs(d - d[::-1]).max() / 2)


def scatter():
    """A plane wave on a cylinder (examples/galerkin/cylinder_scattering.py): symmetric about the wave's axis."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples" / "galerkin"))
    import cylinder_scattering as example
    from galerkin.mesh import annulus_mesh
    for n_r, n_theta in ((24, 128), (48, 256)):
        for split in SPLITS:
            example.annulus_mesh = lambda a, b, c, d, s=split: annulus_mesh(a, b, c, d, s)
            m, u = example.solve(n_r, n_theta)
            w = u.reshape(n_r + 1, n_theta)
            near = np.hypot(m.nodes[:, 0], m.nodes[:, 1]) < 2.4
            exact = example.u_scat_exact(*m.nodes[near].T)
            say("scatter", f"{n_r}x{n_theta}", split, error=np.linalg.norm(u[near] - exact) / np.linalg.norm(exact),
                asymmetry=abs(w - np.roll(w[:, ::-1], 1, axis=1)).max() / 2 / abs(w).max())


def cube():
    """A cube, bottom clamped, uniform pressure on top."""
    from galerkin.elasticity3d import solve_elasticity_3d
    for n in (4, 8):
        for split in SPLITS:
            m = box_mesh(1.0, 1.0, 1.0, n, n, n, split)
            r = solve_elasticity_3d(m, youngs_modulus=1.0, poisson_ratio=0.3, traction={"z1": (0.0, 0.0, -1.0)},
                                    prescribed_displacement={(int(i), c): 0.0 for i in m.boundary["z0"]
                                                             for c in range(3)})
            u = r.displacement.reshape(n + 1, n + 1, n + 1, 3)
            say("cube", f"{n}x{n}x{n}", split, asymmetry=max(abs(u[..., 0] + u[::-1, ..., 0]).max(),
                                                              abs(u[..., 2] - u[::-1, ..., 2]).max()) / 2 / abs(u).max())


def beam():
    """A square cantilever, length/width 10: its first two bending modes are one pair."""
    from galerkin.structural_modes3d import solve_structural_modes_3d
    for k in (1, 2):
        for split in SPLITS:
            m = box_mesh(1.0, 0.1, 0.1, 16 * k, 2 * k, 2 * k, split)
            f = solve_structural_modes_3d(m, youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7800.0, mode_count=2,
                                          prescribed_displacement={(int(i), c): 0.0 for i in m.boundary["x0"]
                                                                   for c in range(3)}).frequency
            say("beam", f"{16 * k}x{2 * k}x{2 * k}", split, first_hz=f[0], pair_difference=f[1] / f[0] - 1)


if __name__ == "__main__":
    for name in sys.argv[1:] or ("block", "ring", "cavity", "guide", "topology", "scatter", "cube", "beam"):
        globals()[name]()
