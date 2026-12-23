"""Closed forms and cases for the porous absorber tests, written apart from ``galerkin.porous_acoustics``.

The papers' formulas are in exp(+j omega t) with 40 digits and are conjugated at the end; everything returned follows
exp(-i omega t), per unit of total area and volume."""
from dataclasses import dataclass, replace

import mpmath as mp
import numpy as np

from galerkin.mesh import Mesh
from galerkin.mesh3d import Mesh3D
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from thermoviscous_meshes import grid_mesh

MM = 1e-3


@dataclass(frozen=True)
class Foam:
    """phi, sigma, alpha_inf, Lambda, Lambda', the thermal permeability or None, and the frame's bulk density or None."""
    phi: float = 0.9996
    sigma: float = 18709.0
    turn: float = 1.001
    viscous: float = 70.93e-6
    thermal: float = 159.07e-6
    heat: float = None
    frame: float = None

    def with_(self, **changes):
        return replace(self, **changes)

    def arguments(self, air):
        return dict(porosity=self.phi, airflow_resistivity=self.sigma, tortuosity=self.turn,
                    viscous_characteristic_length=self.viscous, thermal_characteristic_length=self.thermal,
                    dynamic_viscosity=air.eta, thermal_conductivity=air.kappa, specific_heat_capacity=air.cp,
                    ambient_temperature=air.t0, static_thermal_permeability=self.heat, frame_mass_density=self.frame)

    def fluid(self, air):
        """(rho, K): Johnson 1987 and Champoux-Allard/Lafarge as printed; with ``frame``, ``limp_density``."""
        with mp.workdps(40):
            phi, sigma, turn, lv, lt = (mp.mpf(x) for x in (self.phi, self.sigma, self.turn, self.viscous, self.thermal))
            eta, rho0, cp, kappa = (mp.mpf(x) for x in (air.eta, air.rho, air.cp, air.kappa))
            w, j = 2 * mp.pi * mp.mpf(air.frequency), mp.mpc(0, 1)
            gamma = 1 + mp.mpf(air.c) ** 2 / (cp * mp.mpf(air.t0))
            pressure = rho0 * mp.mpf(air.c) ** 2 / gamma
            heat = phi * lt ** 2 / 8 if self.heat is None else mp.mpf(self.heat)
            g = mp.sqrt(1 + j * 4 * turn ** 2 * eta * rho0 * w / (sigma ** 2 * lv ** 2 * phi ** 2))
            density = turn * rho0 / phi * (1 + sigma * phi / (j * w * rho0 * turn) * g)
            g = mp.sqrt(1 + j * 4 * heat ** 2 * cp * rho0 * w / (kappa * lt ** 2 * phi ** 2))
            bulk = gamma * pressure / phi / (gamma - (gamma - 1) / (1 - j * phi * kappa / (heat * cp * rho0 * w) * g))
            rho, bulk = complex(mp.conj(density)), complex(mp.conj(bulk))
        return (rho if self.frame is None else limp_density(self, rho, air)), bulk


def miki(sigma, air):
    """(rho, K) of Miki 1990, eqs. (30) to (34), with rho = Z k / omega and K = Z omega / k."""
    with mp.workdps(40):
        x, w, zc = mp.mpf(air.frequency) / mp.mpf(sigma), 2 * mp.pi * mp.mpf(air.frequency), mp.mpf(air.rho) * mp.mpf(air.c)
        a, b = x ** mp.mpf("-0.632"), x ** mp.mpf("-0.618")
        z = zc * mp.mpc(1 + mp.mpf("0.070") * a, -mp.mpf("0.107") * a)
        k = w / mp.mpf(air.c) * mp.mpc(1 + mp.mpf("0.109") * b, -mp.mpf("0.160") * b)
        return complex(mp.conj(z * k / w)), complex(mp.conj(z * w / k))


def biot_inertia(foam, rigid, air):
    """(rho11, rho12, rho22) of Biot from the rigid-frame equivalent density ``rigid``."""
    rho22 = foam.phi ** 2 * rigid
    rho12 = foam.phi * air.rho - rho22
    return foam.frame - rho12, rho12, rho22


def limp_density(foam, rigid, air):
    """grad p over omega^2 times the total displacement (1 - phi) u + phi U, from the momentum of the frame u and of the
    air U, solved as numbers, for a frame that carries no stress of its own."""
    rho11, rho12, rho22 = biot_inertia(foam, rigid, air)
    frame, fluid = np.linalg.solve(np.array([[rho11, rho12], [rho12, rho22]]), np.array([1 - foam.phi, foam.phi]))
    return complex(1 / ((1 - foam.phi) * frame + foam.phi * fluid))


def soft_frame_impedance(foam, modulus, thickness, air):
    """p / v at the face of a rigidly backed layer whose frame has the longitudinal ``modulus`` (Pa): Biot in the
    displacement-pressure form of Atalla, Panneton and Debergue 1998, as a boundary-value problem in x.

        (E u')' + w^2 r u + g p' = 0,   p'' / (w^2 rho) + p / K = g u',   total displacement p' / (w^2 rho) - g u,

    with p = 1 and E u' = 0 at x = 0, u = 0 and no total displacement at x = thickness."""
    rigid, bulk = foam.with_(frame=None).fluid(air)
    rho11, rho12, rho22 = biot_inertia(foam, rigid, air)
    w2 = air.omega ** 2
    r, g = rho11 - rho12 ** 2 / rho22, foam.phi * rho12 / rho22 - (1 - foam.phi)
    # exp(s x): (E s^2 + w2 r) u + g s p = 0 and -g s u + (s^2 / (w2 rho) + 1 / K) p = 0
    a, b, c = modulus / (w2 * rigid), modulus / bulk + r / rigid + g * g, w2 * r / bulk
    waves = []
    for square in np.roots([a, b, c]):
        s = np.sqrt(square + 0j)
        s = s if s.real < 0 else -s
        waves += [(s, 0.0), (-s, thickness)]                                 # each decays from its own end
    columns = []
    for s, start in waves:
        u, p = -g * s, modulus * s * s + w2 * r
        near, far = np.exp(s * (0 - start)), np.exp(s * (thickness - start))
        total = p * s / (w2 * rigid) - g * u
        columns.append((p * near, modulus * s * u * near, u * far, total * far, total * near))
    m = np.array(columns).T
    scale = np.abs(m).max(axis=1)
    x = np.linalg.solve(m[:4] / scale[:4, None], np.array([1.0, 0, 0, 0]) / scale[:4])
    return complex(1 / (-1j * air.omega * (m[4] @ x)))


def stack_impedance(layers, air):
    """p / v at the face of ``layers`` [(rho, K, thickness)] on a rigid wall, by the transfer matrix of each."""
    total = np.eye(2, dtype=complex)
    for rho, bulk, d in layers:
        k, z = air.omega * np.sqrt(rho / bulk), np.sqrt(rho * bulk)
        total = total @ np.array([[np.cos(k * d), -1j * z * np.sin(k * d)], [-1j * np.sin(k * d) / z, np.cos(k * d)]])
    return complex(total[0, 0] / total[1, 0])


def plain(air):
    return air.rho + 0j, air.rho * air.c ** 2 + 0j


# -- meshes ----------------------------------------------------------------------------------------------------

def layered_mesh(layers, cell, height, rows):
    """2D or (r, z) strip: ``layers`` {name: thickness} along y (metres), ``rows`` cells of ``height`` across; tags as
    ``grid_mesh``, plus the wall ``right`` cut into ``right:<name>``."""
    y, cuts = [0.0], [0.0]
    for d in layers.values():
        n = int(round(d / cell))
        y += (cuts[-1] + d * np.arange(1, n + 1) / n).tolist()
        cuts.append(y[-1])
    return with_regions(grid_mesh(np.linspace(0, height, rows + 1), np.array(y)),
                        list(layers), lambda c: np.searchsorted(cuts, c[:, 1]) - 1, split=("right",))


def with_regions(mesh, names, of, split=()):
    """``mesh`` with the region ``names``[of(centres)], the tags ``split`` cut by region into ``tag:name``."""
    regions = np.asarray(of(mesh.nodes[mesh.triangles].mean(axis=1)))
    tags, member = dict(mesh.boundary_edges), {}
    for t, tri in enumerate(mesh.triangles.tolist()):
        for i in range(3):
            member[frozenset((tri[i], tri[i - 1]))] = regions[t]
    for tag in split:
        edges = np.asarray(tags.pop(tag))
        own = np.array([member[frozenset(e)] for e in edges.tolist()])
        tags.update({f"{tag}:{names[r]}": edges[own == r] for r in np.unique(own)})
    return Mesh(mesh.nodes, mesh.triangles, {}, tags, regions, list(names))


def refined(mesh):
    """Every triangle cut into four; the first nodes are the old ones, then the midpoints in the order of ``edges`` of
    the results, so a solution on the old mesh has its values at the nodes of the new one."""
    tri = np.asarray(mesh.triangles)
    edges = np.unique(np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1), axis=0)
    number = {tuple(e): len(mesh.nodes) + i for i, e in enumerate(edges.tolist())}
    mid = lambda i, j: np.array([number[min(a, b), max(a, b)] for a, b in zip(tri[:, i].tolist(), tri[:, j].tolist())])
    m01, m12, m20 = mid(0, 1), mid(1, 2), mid(2, 0)
    new = np.concatenate([np.stack(x, 1) for x in ((tri[:, 0], m01, m20), (m01, tri[:, 1], m12), (m20, m12, tri[:, 2]),
                                                   (m01, m12, m20))])
    tags = {tag: np.array([pair for a, b in np.asarray(e).tolist() for pair in
                           ((a, number[min(a, b), max(a, b)]), (number[min(a, b), max(a, b)], b))])
            for tag, e in mesh.boundary_edges.items()}
    return Mesh(np.concatenate([mesh.nodes, mesh.nodes[edges].mean(axis=1)]), new, {}, tags,
                np.tile(mesh.regions, 4), list(mesh.region_names)), edges


def extruded(mesh, height):
    """One layer of prisms over ``mesh``, three tetrahedra each (cut from the lowest node numbers, so neighbours agree),
    with ten nodes; the face tags are the edge tags, and a tag of edges inside ``mesh`` becomes one of ``interior_faces``."""
    n, tri = len(mesh.nodes), np.sort(np.asarray(mesh.triangles), axis=1)
    a, b, c = tri.T
    tets = np.concatenate([np.stack(x, 1) for x in ((a, b, c, c + n), (a, b, b + n, c + n), (a, a + n, b + n, c + n))])
    tag_of = {tuple(sorted(e)): tag for tag, edges in mesh.boundary_edges.items() for e in np.asarray(edges).tolist()}
    nodes = np.concatenate([np.column_stack([mesh.nodes, np.full(n, z)]) for z in (0.0, height)])
    parts = dict(regions=np.tile(mesh.regions, 3), region_names=list(mesh.region_names))
    solid = Mesh3D(nodes, tets, **parts)
    faces = solid.outward_boundary_faces()
    under = [tuple(sorted({v % n for v in f})) for f in faces.tolist()]      # an edge below a side face, a triangle below a flat one
    names = np.array([tag_of.get(e, "flat") for e in under])
    every, count = solid.faces()
    inside = every[count == 2]
    over = np.array([tag_of.get(tuple(sorted({v % n for v in f}))) for f in inside.tolist()], dtype=object)
    return QuadraticMesh3D.from_mesh(Mesh3D(nodes, tets, **parts, tagged_faces={t: faces[names == t] for t in np.unique(names)},
                                            interior_faces={t: inside[over == t] for t in set(over) - {None}}))


def layered_box(layers, cell, width, rows, quadratic=True):
    """A bar along x of ``layers`` {name: thickness} with ``rows`` x ``rows`` cells across; faces x0, x1."""
    from galerkin.mesh3d import box_mesh
    length = sum(layers.values())
    box = box_mesh(length, width, width, int(round(length / cell)), rows, rows)
    cuts = np.cumsum([0.0, *layers.values()])
    regions = np.searchsorted(cuts, box.nodes[box.tets].mean(axis=1)[:, 0]) - 1
    out = Mesh3D(box.nodes, box.tets, regions=regions, region_names=list(layers), tagged_faces=box.tagged_faces)
    return QuadraticMesh3D.from_mesh(out) if quadratic else out


def corner_block():
    """P9: 60 x 40 mm of air with 20 x 20 mm of foam in the far lower corner, 4 mm cells; ``right:air`` is the outlet."""
    return with_regions(grid_mesh(np.linspace(0, 60 * MM, 16), np.linspace(0, 40 * MM, 11)), ["air", "foam"],
                        lambda c: ((c[:, 0] > 40 * MM) & (c[:, 1] < 20 * MM)).astype(int), split=("right", "bottom"))
