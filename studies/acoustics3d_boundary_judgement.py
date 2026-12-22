# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The registered judgement runs of galerkin.acoustics3d_boundary that are too long for the test suite.

    python studies/acoustics3d_boundary_judgement.py CASE [ARGUMENT]

spheres K        pulsating, oscillating and rigid unit sphere at ka = K, 162, 642 and 2562 nodes: errors and orders of
                 the surface pressure, the far field and the field at r = 1.1, 1.5 and 3; at K = 3 also the energy checks
fictitious NAME  the mesh's own interior resonance near NAME (pi, j1, 2pi, cube3, cube6) with and without the coupling
sweep PART       61 frequencies, ka = 2 to 7, of the rigid sphere, 162 nodes (PART 0-3: a quarter of them)
monopoles NAME K cube or two spheres with point sources inside (exact outside), three meshes
quadrature K     the default against the refined quadrature, 642 nodes
power            radiated power of the translating and the pulsating sphere, ka = 1e-3 to 3, 162 and 642 nodes, and of
                 the sphere translating in a plane wave, against closed forms
pair M D         power and cost of two spheres of mesh M, centres D m apart, with a point source of equal or opposite
                 strength in each, against the sources' closed form
near             pressure 1e-1 to 1e-6 m from a cube with a point source inside, against the exact field
cost M           time and peak memory of one public solve on the sphere mesh M (10 M^2 + 2 nodes)

Results and thresholds: docs/packages/galerkin/acoustics3d_boundary.md. Prints one line per value; asserts nothing.
"""
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests" / "galerkin"))
import acoustics3d_boundary_cases as cases                                                       # noqa: E402
from galerkin import _boundary_elements3d as elements                                            # noqa: E402
from galerkin import acoustics3d_boundary as module                                              # noqa: E402

WAVE = module.PlaneWave(direction=(0.0, 0.0, 1.0), acoustic_pressure=1.0)


def _surface(mesh):
    return module.ClosedSurface3D(*mesh)


def _result(surface, k, pressure, derivative, wave):
    omega = k * cases.C
    velocity = derivative / (-1j * omega * cases.RHO)
    mean = pressure[surface.triangles].mean(axis=1)
    power = -0.5 * float(np.sum(surface.geometry.area * (mean * velocity.conj()).real))
    return module.AcousticExterior3DResult(surface, cases.frequency(k), cases.RHO, cases.C, wave, pressure, velocity,
                                           power, derivative)


def spheres(k):
    k = float(k)
    angle = np.linspace(0.0, np.pi, 37)
    directions = np.stack([np.sin(angle), 0 * angle, np.cos(angle)], axis=1)
    rows = []
    for m in (4, 8, 16):
        mesh = cases.sphere_mesh(m)
        surface = _surface(mesh)
        cosine = surface.nodes[:, 2]
        tilt = cases.normals(*mesh)[:, 2].astype(complex)
        q = np.stack([np.ones(len(tilt)), tilt, 0 * tilt], axis=1)
        p = module._solve_loads(surface, k, q, [None, None, WAVE])
        exact = [cases.pulsating(k), cases.oscillating(k, cosine), cases.rigid_surface(k, cosine)]
        row = {name: cases.relative_error(*mesh, p[:, i], exact[i])
               for i, name in enumerate(("pulsating", "oscillating", "rigid"))}
        rigid = _result(surface, k, p[:, 2], q[:, 2], WAVE)
        moving = _result(surface, k, p[:, 1], q[:, 1], None)
        reference = cases.rigid_far(k, np.cos(angle))
        far = rigid.far_field_amplitude(directions)
        row["far"] = np.linalg.norm(far - reference) / np.linalg.norm(reference)
        for radius in (1.1, 1.5, 3.0):
            reference = cases.rigid_field(k, radius, np.cos(angle))
            row[f"r={radius}"] = np.linalg.norm(rigid.acoustic_pressure_at(radius * directions) - reference) \
                / np.linalg.norm(reference)
        # far-field integrals: 24 Gauss points in cos(theta), 48 in phi (exact to degree 47)
        z, w = np.polynomial.legendre.leggauss(24)
        phi = 2 * np.pi * np.arange(48) / 48
        s = np.sqrt(1 - z ** 2)
        grid = np.stack([np.outer(s, np.cos(phi)), np.outer(s, np.sin(phi)), np.repeat(z[:, None], 48, 1)], axis=2)
        weight = np.repeat(w, 48) * 2 * np.pi / 48
        # dp/dr = cos(theta) is a velocity amplitude 1/(omega rho)
        power = cases.oscillating_power(k) / (k * cases.C * cases.RHO) ** 2
        by_far = np.sum(weight * np.abs(moving.far_field_amplitude(grid.reshape(-1, 3))) ** 2) / (2 * cases.RHO * cases.C)
        row["power surface/exact"] = abs(moving.radiated_power / power - 1)
        row["power far/exact"] = abs(by_far / power - 1)
        row["power far/surface"] = abs(by_far / moving.radiated_power - 1)
        scattered = np.sum(weight * np.abs(rigid.far_field_amplitude(grid.reshape(-1, 3))) ** 2)
        extinct = 4 * np.pi / k * rigid.far_field_amplitude([[0.0, 0.0, 1.0]])[0].imag
        row["optical theorem"] = abs(extinct / scattered - 1)
        rows.append(row)
        for name, value in row.items():
            order = f" order {np.log2(rows[-2][name] / value):.2f}" if len(rows) > 1 else ""
            print(f"ka={k:g} nodes={surface.num_nodes} {name}: {value:.3e}{order}", flush=True)


def _condition(surface, k, alpha):
    """2-norm condition numbers of the matrix scaled by the lumped mass (judged) and by the full mass (reported)."""
    matrix = elements.assemble(surface.geometry, k, alpha)[0]
    scale = 1 / np.sqrt(surface.geometry.lumped_mass())
    lower = np.linalg.cholesky(surface.geometry.mass().toarray())
    full = np.linalg.solve(lower, np.linalg.solve(lower, matrix.T).T)
    return np.linalg.cond(matrix * scale[:, None] * scale), np.linalg.cond(full)


def _solve_with(surface, k, alpha, q, wave):
    matrix, loads = elements.assemble(surface.geometry, k, alpha, None if q is None else q[:, None])
    loads = np.zeros((surface.num_nodes, 1), complex) if loads is None else loads
    if wave is not None:
        loads[:, 0] += module._incident_load(surface.geometry, k, alpha, wave)
    return np.linalg.solve(matrix, loads[:, 0])


NEAR = {"pi": np.pi, "j1": 4.493409457909064, "2pi": 2 * np.pi, "cube3": np.pi * 3 ** 0.5, "cube6": np.pi * 6 ** 0.5}


def fictitious_frequency(surface, start, low=0.997, high=1.012):
    """The wavenumber near ``start`` where the uncoupled matrix is closest to singular."""
    def smallest(k):
        matrix = elements.assemble(surface.geometry, k, 0j)[0]
        # inverse iteration on A^H A: the smallest singular value
        import scipy.linalg as la
        factor = la.lu_factor(matrix)
        x = np.random.default_rng(0).standard_normal(len(matrix)) + 0j
        for _ in range(6):
            x = la.lu_solve(factor, la.lu_solve(factor, x, trans=2))
            size = np.linalg.norm(x)
            x /= size
        return size ** -0.5
    return minimize_scalar(smallest, bounds=(low * start, high * start), method="bounded",
                           options={"xatol": 1e-7 * start}).x


def fictitious(name, m=None):
    start = NEAR[name]
    cube = name.startswith("cube")
    mesh = cases.cube_mesh(10) if cube else cases.sphere_mesh(8)
    surface = _surface(mesh)
    source = np.array([0.1, 0.05, -0.08])
    k_h = fictitious_frequency(surface, start)

    def error(k, coupled=True):
        alpha = elements.coupling(k, surface.geometry.equivalent_radius) if coupled else 0j
        if cube:
            p = _solve_with(surface, k, alpha, cases.mean_flux(k, *mesh, [source]).astype(complex), None)
            return cases.relative_error(*mesh, p, cases.monopole(k, surface.nodes, source)[0])
        return cases.relative_error(*mesh, _solve_with(surface, k, alpha, None, WAVE),
                                    cases.rigid_surface(k, surface.nodes[:, 2]))
    at, below, above, plain = error(k_h), error(0.97 * k_h), error(1.03 * k_h), error(k_h, False)
    alpha = elements.coupling(k_h, surface.geometry.equivalent_radius)
    lumped, full = _condition(surface, k_h, alpha)
    bare, _ = _condition(surface, k_h, 0j)
    print(f"{name}: k_h/k_0-1 = {k_h / start - 1:.3e}; error uncoupled {plain:.3e}, coupled {at:.3e} "
          f"(uncoupled/coupled {plain / at:.1f}), at 0.97 and 1.03 k_h {below:.3e} {above:.3e} "
          f"(ratio to mean {2 * at / (below + above):.3f}); condition lumped {lumped:.2f}, full mass {full:.2f}, "
          f"uncoupled lumped {bare:.2e}")


def sweep(part):
    mesh = cases.sphere_mesh(4)
    surface = _surface(mesh)
    for n in range(int(part), 61, 4):
        k = 2.0 + 5.0 * n / 60
        alpha = elements.coupling(k, surface.geometry.equivalent_radius)
        error = cases.relative_error(*mesh, _solve_with(surface, k, alpha, None, WAVE),
                                     cases.rigid_surface(k, surface.nodes[:, 2]))
        print(f"{n} {k:.6f} {error:.6e} {_condition(surface, k, alpha)[0]:.3f}", flush=True)


def monopoles(name, k):
    k = float(k)
    cube = name == "cube"
    sources = [np.array([0.1, 0.05, -0.08])] if cube else [np.array([-1.1, 0.2, 0.1]), np.array([1.4, -0.1, 0.2])]
    last = None
    for m in ((4, 8, 16) if cube else (3, 6, 12)):
        mesh = cases.cube_mesh(m) if cube else cases.two_spheres_mesh(m)
        surface = _surface(mesh)
        q = cases.mean_flux(k, *mesh, sources).astype(complex)[:, None]
        p = module._solve_loads(surface, k, q, [None])[:, 0]
        error = cases.relative_error(*mesh, p, sum(cases.monopole(k, surface.nodes, s)[0] for s in sources))
        print(f"{name} k={k:g} nodes={surface.num_nodes}: {error:.3e}"
              + (f" order {np.log2(last / error):.2f}" if last else ""), flush=True)
        last = error


def quadrature(k):
    k = float(k)
    mesh = cases.sphere_mesh(8)
    surface = _surface(mesh)
    cosine = surface.nodes[:, 2]
    tilt = cases.normals(*mesh)[:, 2].astype(complex)
    q = np.stack([np.ones(len(tilt)), tilt, 0 * tilt], axis=1)
    default, refined = (module._solve_loads(surface, k, q, [None, None, WAVE], rule)
                        for rule in (elements.DEFAULT, elements.REFINED))
    exact = [cases.pulsating(k), cases.oscillating(k, cosine), cases.rigid_surface(k, cosine)]
    for i, name in enumerate(("pulsating", "oscillating", "rigid")):
        change = cases.relative_error(*mesh, default[:, i], refined[:, i])
        error = cases.relative_error(*mesh, refined[:, i], exact[i])
        print(f"ka={k:g} {name}: quadrature change {change:.3e}, discretization error {error:.3e}, "
              f"ratio {change / error:.4f}", flush=True)


def _public(surface, k, velocity, wave=None):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)                                    # coarse meshes on purpose
        return module.solve_acoustic_exterior_3d(surface, frequency=cases.frequency(k), mass_density=cases.RHO,
                                                 speed_of_sound=cases.C, outward_normal_velocity=velocity,
                                                 incident=wave)


def power():
    meshes = [cases.sphere_mesh(m) for m in (4, 8)]
    surfaces = [_surface(mesh) for mesh in meshes]
    tilts = [cases.normals(*mesh)[:, 2] for mesh in meshes]
    for k in (1e-3, 1e-2, 3e-2, 0.1, 0.3, 1.0, 3.0):
        for name, exact, shape in (("translating", cases.oscillating_power(k), tilts),
                                   ("pulsating", cases.pulsating_power(k), [np.ones(len(t)) for t in tilts])):
            coarse, fine = (abs(_public(s, k, -v).radiated_power / exact - 1) for s, v in zip(surfaces, shape))
            print(f"ka={k:g} {name}: {fine:.3e} order {np.log2(coarse / fine):.2f}", flush=True)
    for k in (1e-2, 0.1, 1.0, 3.0):
        for ratio in (1.0, 1000.0):                         # the wave's work over the power of the sphere's own sound
            scaled, total = [], []
            for degrees in (0, 45, 90, 135):
                speed = 1e-3 * np.exp(1j * np.radians(degrees))
                own, work = cases.translating_power_in_wave(k, speed, 1.0)
                amplitude = ratio * own / abs(work)
                own, work = cases.translating_power_in_wave(k, speed, amplitude)
                got = _public(surfaces[1], k, -speed * tilts[1],
                              module.PlaneWave(direction=(0, 0, 1), acoustic_pressure=amplitude)).radiated_power
                scaled.append(abs(got - own - work.real) / (own + abs(work)))
                total.append(abs(got / (own + work.real) - 1))
            print(f"in a wave, ka={k:g}, work/own power {ratio:g}: worst of four phases {max(scaled):.3e} of own + |work|, "
                  f"{max(total):.3e} of the total", flush=True)


def _time_power():
    """A list that receives the seconds of every power integral from now on."""
    spent = []
    integrate = elements.far_intensity

    def timed(*arguments):
        begin = time.perf_counter()
        value = integrate(*arguments)
        spent.append(time.perf_counter() - begin)
        return value
    elements.far_intensity = timed
    return spent


def pair(m, distance):
    distance, m = float(distance), int(m)
    mesh = cases.two_spheres_mesh(m, distance)
    surface = _surface(mesh)
    sources = np.array([[0.1 - distance / 2, 0.2, 0.1], [distance / 2 - 0.15, -0.1, 0.2]])
    spent = _time_power()
    for k in (1e-2, 3.0):
        q = np.stack([cases.mean_flux(k, *mesh, [s]) for s in sources], axis=1).astype(complex)
        for sign in (1, -1):
            start = time.perf_counter()
            result = _public(surface, k, q @ [1, sign] / (-1j * k * cases.C * cases.RHO))
            seconds = time.perf_counter() - start
            exact = cases.monopole_pair_power(k, np.linalg.norm(sources[0] - sources[1]), 1, sign)
            by_surface = module._surface_power(surface, result.acoustic_pressure, result.outward_normal_velocity)
            print(f"nodes={surface.num_nodes} apart={distance:g} k={k:g} sign={sign}: {result.radiated_power / exact - 1:.3e}"
                  f", surface integral {by_surface / exact - 1:.3e}; power {spent.pop():.2f} s of {seconds:.1f} s",
                  flush=True)


def near():
    k, source = 2.0, np.array([0.1, 0.05, -0.08])
    for m in (4, 8, 16):
        mesh = cases.cube_mesh(m)
        surface = _surface(mesh)
        q = cases.mean_flux(k, *mesh, [source]).astype(complex)
        p = module._solve_loads(surface, k, q[:, None], [None])[:, 0]
        nodal = np.abs(p / cases.monopole(k, surface.nodes, source)[0] - 1).max()
        origin = surface.geometry.origin
        for d in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
            points = np.array([[0.5 + d, 0.13, 0.21], [0.5 + d, 0.49, 0.21], [0.5 + d, -0.02, 0.031],
                               [0.5 + d / 2 ** 0.5, 0.5 + d / 2 ** 0.5, 0.1]])
            low, high = (np.array([elements.layer_potential(surface.geometry, k, p, q, x - origin, n) for x in points])
                         for n in (7, 14))
            error = np.abs(low / cases.monopole(k, points, source)[0] - 1).max()
            print(f"nodes={surface.num_nodes} d={d:g}: error {error:.3e}, over largest nodal error {error / nodal:.3f}, "
                  f"quadrature change {np.abs(low / high - 1).max():.1e}", flush=True)


def _status(name):
    with open("/proc/self/status", encoding="ascii") as handle:                                    # Linux only
        return next(int(line.split()[1]) * 1024 for line in handle if line.startswith(name))


def cost(m):
    mesh = cases.sphere_mesh(int(m))
    surface = _surface(mesh)
    estimate = elements.workspace_bytes(surface.num_triangles, surface.num_nodes)
    before = _status("VmRSS")
    spent = _time_power()
    start = time.perf_counter()
    result = module.solve_acoustic_exterior_3d(surface, frequency=cases.frequency(3.0), mass_density=cases.RHO,
                                               speed_of_sound=cases.C, incident=WAVE,
                                               outward_normal_velocity=1e-3 * cases.normals(*mesh)[:, 2])
    seconds = time.perf_counter() - start
    rise = _status("VmHWM") - before
    print(f"nodes={surface.num_nodes}: {seconds:.1f} s, power integral {sum(spent):.1f} s, peak rise {rise / 2 ** 20:.0f} MiB, "
          f"estimate {estimate / 2 ** 20:.0f} MiB, ratio {rise / estimate:.3f}, |p| max {abs(result.acoustic_pressure).max():.4f}")


if __name__ == "__main__":
    {"spheres": spheres, "fictitious": fictitious, "sweep": sweep, "monopoles": monopoles, "quadrature": quadrature,
     "power": power, "pair": pair, "near": near, "cost": cost}[sys.argv[1]](*sys.argv[2:])
