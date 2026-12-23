# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The registered judgement runs of galerkin.vibroacoustics3d_exterior that are too long for the test suite.

    python studies/vibroacoustics3d_exterior_judgement.py CASE [ARGUMENTS]

shell KA [P]        steel shell in water under a plane wave and under a uniform body force, 92, 362 and 1,442 wet nodes
                    (P = 1: linear tetrahedra); the finest P = 2 mesh takes about ten minutes and 7 GiB
solid KA            solid polymer sphere in water, plane wave
resonance N M       polymer shell in water: complex resonance of degree N on mesh M, against the series
passive E N         undamped shell of modulus E: fed power at 21 frequencies about the resonance of degree N, with the
                    fluid's dissipation from the far field and with the plain boundary elements
vacuum              steel shell in water at the mesh's own resonance in a vacuum
oneway              the change that fluid loading makes, against the series: steel in water and in air
sweep FLUID PART    61 frequencies, ka = 0.1 to 4 (PART 0-3: a quarter): iterations and residuals
edges SET VALUE     error against edges per shear wavelength of the solid, damping ratio 0.1, with the fluid's force and
                    without it: SET block (VALUE = Young's modulus at 300 Hz) or corner (an L shape, VALUE = frequency)
cost M LAYERS       time and peak memory of one solve

Results and thresholds: docs/packages/galerkin/vibroacoustics3d_exterior.md. Prints one line per value; asserts nothing.
"""
from pathlib import Path
import sys
import time
import warnings

import numpy as np
from scipy.special import eval_legendre

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests" / "galerkin"))
import vibroacoustics3d_exterior_cases as setup                                                  # noqa: E402
from galerkin import _boundary_elements3d as elements                                            # noqa: E402
from galerkin import vibroacoustics3d_exterior as module                                         # noqa: E402
from galerkin import _fluid_impedance3d as impedance                                             # noqa: E402
from galerkin.acoustics3d_boundary import PlaneWave                                              # noqa: E402
from galerkin.mesh3d import Mesh3D                                                               # noqa: E402
from galerkin.quadratic_mesh3d import QuadraticMesh3D                                            # noqa: E402

WAVE = PlaneWave(direction=(0.0, 0.0, 1.0), acoustic_pressure=1.0)
LADDER = ((3, 1), (6, 2), (12, 4))


def _run(mesh, solid, fluid, ka, **loads):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)                                    # coarse meshes on purpose
        return module.solve_vibroacoustic_exterior_3d(mesh, frequency=setup.hertz(np.asarray(ka), fluid), **solid,
                                                      **fluid, **loads)


def _ladder(material, ka, loads, inner=0.8, order=2):
    """Errors on LADDER for several loads, (name, body force or None, wave or None, closed form); the loads of one mesh
    share its two factorizations."""
    last = {}
    for m, layers in LADDER:
        start = time.perf_counter()
        solid = module._Solid(setup.sphere_solid(m, layers, inner=inner, quadratic=order == 2), material["mass_density"],
                              material["youngs_modulus"], material["poisson_ratio"], None)
        factor, fluid = solid.factor, impedance.FluidImpedance
        kept = {}
        solid.factor = lambda *arguments: kept.setdefault("solid", None) or kept.update(solid=factor(*arguments)) \
            or kept["solid"]
        module.FluidImpedance = lambda *arguments: kept.setdefault("fluid", None) or kept.update(fluid=fluid(*arguments)) \
            or kept["fluid"]
        nodes, triangles = solid.surface.nodes, solid.surface.triangles
        for name, body, wave, exact in loads:
            row = module._solve_one(solid, solid.load(body, None), setup.hertz(ka, setup.WATER), 1000.0, 1500.0, 0.0, 0.0,
                                    wave, True, elements.DEFAULT)
            moved = np.einsum("ni,ni->n", row[0].reshape(-1, 3)[solid.wet_nodes], nodes)
            p, u = exact(nodes[:, 2])
            now = np.array([setup.cases.relative_error(nodes, triangles, row[1].acoustic_pressure, p),
                            setup.cases.relative_error(nodes, triangles, moved, u), row[6]])
            before = last.get(name)
            rate = "" if before is None else " orders " + " ".join(f"{v:.2f}" for v in np.log2(before / now))
            print(f"{name} P{order} ka={ka:g} wet={len(nodes)} unknowns={solid.free.size}: pressure {now[0]:.3e} displacement "
                  f"{now[1]:.3e} correction {now[2]:.3e}{rate}; balance {row[5]:.1e} iterations {row[7]} residual "
                  f"{row[8]:.1e} ({time.perf_counter() - start:.0f} s so far)", flush=True)
            last[name] = now
        module.FluidImpedance = fluid


def shell(ka, order=2):
    ka = float(ka)
    series = setup.reference(setup.STEEL, setup.WATER, ka)
    _ladder(setup.STEEL, ka, [("plane wave", None, WAVE, series.plane_wave),
                              ("body force", (0.0, 0.0, 1.0), None, lambda z: series.body_force(1.0, z))],
            order=int(order))


def solid(ka):
    ka = float(ka)
    series = setup.reference(setup.POLYMER, setup.WATER, ka, inner=0.0)
    _ladder(setup.POLYMER, ka, [("solid sphere", None, WAVE, series.plane_wave)], inner=0.0)


class Modal:
    """The shell under the outward traction P_n(cos theta), which no public load gives."""

    def __init__(self, youngs, degree, m, layers):
        material = dict(setup.POLYMER, youngs_modulus=youngs)
        self.solid = module._Solid(setup.sphere_solid(m, layers), material["mass_density"], youngs,
                                   material["poisson_ratio"], None)
        surface = self.solid.surface
        shape = eval_legendre(degree, surface.geometry.centroid[:, 2]
                              / np.linalg.norm(surface.geometry.centroid, axis=1))
        self.force = np.asarray(self.solid.normal.T @ (surface.geometry.area * shape), dtype=complex)

    def __call__(self, ka, dissipation=True):
        """(u . f, fed power, radiated power) at ka."""
        hz = setup.hertz(ka, setup.WATER)
        row = module._solve_one(self.solid, self.force, hz, 1000.0, 1500.0, 0.0, 0.0, None, True, elements.DEFAULT,
                                dissipation)
        return self.force @ row[0], row[2], row[4]


def resonance(degree, m):
    degree, m = int(degree), int(m)
    series = setup.reference(setup.POLYMER, setup.WATER, 1.0)
    exact = series.pole(degree, {2: 0.601, 3: 0.851}[degree])
    modal = Modal(3e9, degree, m, max(1, m // 4))
    ka, width = exact.real, 0.05 * exact.real
    for _ in range(8):                                   # 1/(u . f) is nearly linear about a lightly damped resonance
        low, high = (1.0 / modal(ka + s * width / 2)[0] for s in (-1, 1))
        pole = ka - 0.5 * (low + high) * width / (high - low)
        moved = abs(pole.real - ka)
        ka, width = pole.real, max(4 * moved * 0.1, 3 * abs(pole.imag), 1e-7 * ka)
        if moved < 1e-3 * abs(pole.imag):
            break
    print(f"degree {degree} wet={len(modal.solid.wet_nodes)}: ka {pole.real:.6f} ({pole.real / exact.real - 1:.3e}), "
          f"damping {pole.imag:.4e} (ratio to exact {pole.imag / exact.imag:.4f})", flush=True)


def passive(youngs, degree):
    youngs, degree = float(youngs), int(degree)
    exact = setup.reference(dict(setup.POLYMER, youngs_modulus=youngs), setup.WATER, 1.0).pole(
        degree, {(1e8, 2): 0.111, (3e9, 2): 0.601, (3e9, 3): 0.851}[youngs, degree]).real
    modal = Modal(youngs, degree, 4, 1)
    fed = {}
    for kind in (True, False):
        values = [modal(ka, kind)[1:] for ka in exact * np.linspace(0.97, 1.09, 21)]
        fed[kind] = np.array(values)
    good, plain = fed[True], fed[False]
    print(f"E={youngs:g} degree {degree} about ka={exact:.4f}: far-field dissipation: smallest fed power {good[:, 0].min():.2e} W, "
          f"largest |fed - radiated|/fed {np.abs(good[:, 1] / good[:, 0] - 1).max():.1e}; plain: {np.sum(plain[:, 0] < 0)} of 21 "
          f"negative, smallest {plain[:, 0].min():.2e} W")


def vacuum():
    from scipy.sparse.linalg import eigsh
    mesh = setup.sphere_solid(6, 2)
    solid = module._Solid(mesh, setup.STEEL["mass_density"], setup.STEEL["youngs_modulus"], setup.STEEL["poisson_ratio"], None)
    values = eigsh(solid.stiffness, k=6, M=solid.mass, sigma=(2 * np.pi * 750.0) ** 2, which="LM", return_eigenvectors=False,
                   v0=np.ones(solid.stiffness.shape[0]))
    omega = np.sqrt(values[np.argmin(np.abs(np.sqrt(values) / 1500.0 - 3.0))])
    ka = omega / 1500.0
    out = []
    for factor in (1.0, 0.97, 1.03):
        series = setup.reference(setup.STEEL, setup.WATER, factor * ka)
        result = _run(mesh, setup.STEEL, setup.WATER, factor * ka, incident=WAVE)
        out.append(setup.errors(result, *series.plane_wave(result.surface.nodes[:, 2])) + (result.relative_residual[0],))
    print(f"vacuum resonance ka={ka:.9f}: pressure, displacement {out[0][:2]}, at 0.97 {out[1][:2]}, at 1.03 {out[2][:2]}; "
          f"ratio to mean {[2 * out[0][i] / (out[1][i] + out[2][i]) for i in (0, 1)]}, residual {out[0][2]:.1e}")


def oneway():
    mesh = setup.sphere_solid(6, 2)
    for name, fluid in (("water", setup.WATER), ("air", setup.AIR)):
        for ka in (0.3, 1.0, 3.0):
            series = setup.reference(setup.STEEL, fluid, ka)
            light = setup.reference(setup.STEEL, dict(fluid, fluid_mass_density=1e-9), ka)
            full, alone = (_run(mesh, setup.STEEL, fluid, ka, body_force_density=(0, 0, 1.0), fluid_loading=on)
                           for on in (True, False))
            z = full.surface.nodes[:, 2]
            exact = series.body_force(1.0, z)[1] - light.body_force(1.0, z)[1]
            moved = [np.einsum("ni,ni->n", r.displacement[0][r.wet_nodes], r.surface.nodes) for r in (full, alone)]
            norm = np.linalg.norm
            print(f"{name} ka={ka:g}: loading changes the displacement by {norm(moved[0] - moved[1]) / norm(moved[0]):.3e} "
                  f"(series {norm(exact) / norm(series.body_force(1.0, z)[1]):.3e}); error of the change "
                  f"{norm(moved[0] - moved[1] - exact) / norm(exact):.3e} of it; power one-way/two-way "
                  f"{alone.radiated_power[0] / full.radiated_power[0]:.4f}", flush=True)


def sweep(name, part):
    fluid = {"water": setup.WATER, "air": setup.AIR}[name]
    mesh = setup.sphere_solid(4, 1)
    for ka in np.linspace(0.1, 4.0, 61)[int(part)::4]:
        result = _run(mesh, setup.STEEL, fluid, ka, incident=WAVE, body_force_density=(0.0, 1.0, 0.0))
        print(f"{name} {ka:.4f} {result.iteration_count[0]} {result.relative_residual[0]:.2e} "
              f"{abs(result.power_balance[0]):.1e} {result.dissipation_correction[0]:.2e}", flush=True)


def edges(which, value):
    value = float(value)
    youngs, hz = (value, 300.0) if which == "block" else (3e9, value)
    size, ladder = {"block": ((1.0, 0.8, 0.3), ((16, 12, 4), (8, 6, 2), (4, 3, 1))),
                    "corner": ((0.6, 0.6, 0.6), ((16, 16, 16), (8, 8, 8), (4, 4, 4)))}[which]
    wavelength = np.sqrt(youngs / (2 * 1.35) / 1200.0) / hz
    for loading in (True, False):
        finest = None
        for cells in ladder:
            mesh = setup.boxes([((0, 0, 0), size, cells, which == "corner")], quadratic=False)
            faces = mesh.outward_boundary_faces()
            low = np.all(np.abs(mesh.nodes[faces][:, :, 2]) < 1e-12, axis=1)
            mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces={"z0": faces[low], "rest": faces[~low]})
            corner = mesh.nodes[mesh.tets]
            longest = np.sqrt(np.max(np.sum((corner[:, :, None] - corner[:, None]) ** 2, axis=3)))
            for space in (QuadraticMesh3D.from_mesh(mesh), mesh)[:1 if finest is None else 2]:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", UserWarning)
                    result = module.solve_vibroacoustic_exterior_3d(
                        space, frequency=hz, mass_density=1200.0, youngs_modulus=youngs, poisson_ratio=0.35,
                        fluid_mass_density=1000.0, speed_of_sound=1500.0, traction={"z0": (0.0, 0.0, 100.0)},
                        stiffness_proportional_damping_coefficient=0.2 / (2 * np.pi * hz), fluid_loading=loading)
                moved, keys = result.displacement[0], [tuple(k) for k in np.round(space.nodes * 4800).astype(int)]
                if finest is None:
                    finest = dict(zip(keys, moved))
                exact = np.array([finest[k] for k in keys])
                print(f"{which} {value:g} {'coupled' if loading else 'one-way'} {cells} P{1 + (space is not mesh)}: "
                      f"{wavelength / longest:.2f} edges per shear wavelength, displacement error "
                      f"{np.linalg.norm(moved - exact) / np.linalg.norm(exact):.3f}, {result.iteration_count[0]} iterations",
                      flush=True)


def _status(name):
    with open("/proc/self/status", encoding="ascii") as handle:                                    # Linux only
        return next(int(line.split()[1]) * 1024 for line in handle if line.startswith(name))


def cost(m, layers):
    mesh = setup.sphere_solid(int(m), int(layers))
    solid = module._Solid(mesh, 7800.0, 210e9, 0.3, None)
    geometry = solid.surface.geometry
    estimate = impedance.workspace_bytes(geometry, 1.0)
    before, start = _status("VmRSS"), time.perf_counter()
    impedance.FluidImpedance(geometry, 1.0)
    fluid = time.perf_counter() - start
    peak = _status("VmHWM") - before
    print(f"wet={geometry.num_nodes}: fluid {fluid:.1f} s, peak rise {peak / 2 ** 20:.0f} MiB, estimate "
          f"{estimate / 2 ** 20:.0f} MiB, ratio {peak / estimate:.3f}", flush=True)
    start = time.perf_counter()
    result = _run(mesh, setup.STEEL, setup.WATER, 1.0, incident=WAVE)
    print(f"wet={geometry.num_nodes} solid unknowns {solid.free.size}: whole solve {time.perf_counter() - start:.1f} s, "
          f"{result.iteration_count[0]} iterations, peak of the process {_status('VmHWM') / 2 ** 30:.2f} GiB")


if __name__ == "__main__":
    {"shell": shell, "solid": solid, "resonance": resonance, "passive": passive, "vacuum": vacuum,
     "oneway": oneway, "sweep": sweep, "edges": edges, "cost": cost}[sys.argv[1]](*sys.argv[2:])
