# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Post hoc diagnostics of the unmet 3D magnetostatics criteria (docs/packages/galerkin/magnetostatics_3d.md).

Not criteria: experiments that test a stated cause of a registered criterion that was not met.
``python tests/galerkin/magnetostatics3d_causes.py <task> ...`` prints JSON.
"""
import json
import sys

import numpy as np
import scipy.sparse.linalg as sla

from magnetostatics3d_cases import BOX_WALLS
from galerkin.magnetostatics3d import solve_magnetostatics_3d
from galerkin.mesh3d import box_mesh

EPS = np.finfo(float).eps


# -- MS-1: the T1 toroid ladder beyond n = 42 ---------------------------------------------------------------

def ms1(n, solver="hx-pcg"):
    """T1 linkage error against the exact L at Kuhn box n (hx-pcg, which matches the direct solve to 1e-10)."""
    import resource
    import time
    from magnetostatics3d_cases import toroid_field, toroid_inductance, toroid_mesh
    from galerkin.magnetostatics3d import curl_current_density
    start = time.perf_counter()
    mesh = toroid_mesh(n)
    res = solve_magnetostatics_3d(mesh, current_density=curl_current_density(mesh, toroid_field),
                                  flux_walls=BOX_WALLS, solver=solver)
    return dict(n=n, solver=solver, path=(res.solver_info or {}).get("path"), tets=int(mesh.num_tets),
                error=float(res.source_work/toroid_inductance() - 1),
                energy_error=float(2*res.magnetic_energy/toroid_inductance() - 1),
                seconds=time.perf_counter() - start,
                peak_gib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20)


# -- MS-2, MS-3, MS-4: values of the Gmsh ladders at a given scale (the jitter rule of the amendment) ---------

I1, I2, I3 = 1297.6, 36298.91349553143, 1580259.8
M2_I = 20114.186182693975
A_R, BR = 0.1, np.array([0.0, 0.0, 1.2])


def m1(s, current):
    """M1: relative error of Lambda = load . a / I on toroid_core_mesh(0.1 s)."""
    from magnetostatics3d_cases import saturated_toroid_reference, toroid_core_mesh, toroid_field
    from galerkin.magnetostatics import FrohlichBH
    from galerkin.magnetostatics3d import curl_current_density
    curve = FrohlichBH(initial_relative_permeability=1000.0, saturation_flux_density=1.6)
    mesh = toroid_core_mesh(0.1*s)
    J = curl_current_density(mesh, lambda p: toroid_field(p, current=current))
    r = solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS, magnetic_material={"core": curve})
    lam = float(r.load @ r.vector_potential)/current
    ref = saturated_toroid_reference(current, 1000.0, 1.6)["flux_linkage"]
    return dict(s=s, current=current, tets=int(mesh.num_tets), error=lam/ref - 1, newton=len(r.newton_history))


def m1_split(s, current):
    """Experiment D for M1: I Lambda = W + W' = sum_T V_T H_T . B_T split into the core and the air, each against its
    exact share (the core share h int_a^b H B 2 pi r dr with H = I/(2 pi r); the air share the remainder)."""
    from scipy.constants import mu_0
    from scipy.integrate import quad
    from magnetostatics3d_cases import (frohlich_flux_density, saturated_toroid_reference, toroid_core_mesh,
                                        toroid_field)
    from galerkin.core.tets import tet_gradients
    from galerkin.magnetostatics import FrohlichBH
    from galerkin.magnetostatics3d import curl_current_density
    curve = FrohlichBH(initial_relative_permeability=1000.0, saturation_flux_density=1.6)
    mesh = toroid_core_mesh(0.1*s)
    J = curl_current_density(mesh, lambda p: toroid_field(p, current=current))
    r = solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS, magnetic_material={"core": curve})
    vol = tet_gradients(mesh)[1]
    B = np.linalg.norm(r.magnetic_flux_density, axis=1)
    core = mesh.regions == 1
    HB = np.where(core, curve._h(B)*B, B*B/mu_0)
    total_ref = saturated_toroid_reference(current, 1000.0, 1.6)["flux_linkage"]*current
    a, b, h = 0.2, 0.5, 0.6
    core_ref = h*quad(lambda x: (current/(2*np.pi*x))*frohlich_flux_density(current/(2*np.pi*x), 1000.0, 1.6)*2*np.pi*x,
                      a, b, epsabs=0.0, epsrel=1e-13, limit=200)[0]
    core_h, air_h = float(np.sum(vol[core]*HB[core])), float(np.sum(vol[~core]*HB[~core]))
    return dict(s=s, current=current, total=(core_h + air_h)/total_ref - 1, core_share=core_ref/total_ref,
                core=core_h/core_ref - 1, air=air_h/(total_ref - core_ref) - 1,
                core_volume=float(vol[core].sum())/(np.pi*(b*b - a*a)*h) - 1,
                identity=float((core_h + air_h - float(r.load @ r.vector_potential))/(core_h + air_h)))


def m2a(clmax):
    """M2(a): relative error of the 3D Lambda' of the coax with the Froehlich sleeve."""
    from magnetostatics3d_cases import coax_iron_mesh, coax_sleeve_reference, region_faces
    from galerkin.magnetostatics import FrohlichBH
    from galerkin.magnetostatics3d import conduction_current_density
    curve = FrohlichBH(initial_relative_permeability=1000.0, saturation_flux_density=1.6)
    mesh = coax_iron_mesh(clmax, "sleeve")
    Ji, _ = conduction_current_density(mesh, "inner", current=1.0, terminals=(region_faces(mesh, "inner", "z0"),
                                                                             region_faces(mesh, "inner", "z1")))
    Jo, _ = conduction_current_density(mesh, "outer", current=1.0, terminals=(region_faces(mesh, "outer", "z1"),
                                                                             region_faces(mesh, "outer", "z0")))
    r = solve_magnetostatics_3d(mesh, current_density=(Ji + Jo)*M2_I, flux_walls=["z0", "z1"],
                                magnetic_material={"iron": curve})
    per_length = float(r.load @ r.vector_potential)/M2_I/clmax
    return dict(clmax=clmax, tets=int(mesh.num_tets), error=per_length/coax_sleeve_reference(M2_I, 1000.0, 1.6) - 1)


def m2a_split(clmax, a=0.1, b=0.3, c=0.4, sleeve=(0.15, 0.25)):
    """Experiment D for M2(a): I Lambda' = sum_T V_T H_T . B_T / clmax per region (inner, gap, outer, iron) against
    the exact per-length shares (H = I r/(2 pi a^2), I/(2 pi r), I (c^2 - r^2)/(2 pi r (c^2 - b^2))), and each
    region's faceted volume against the exact one."""
    from scipy.constants import mu_0
    from scipy.integrate import quad
    from magnetostatics3d_cases import coax_iron_mesh, frohlich_flux_density, region_faces
    from galerkin.core.tets import tet_gradients
    from galerkin.magnetostatics import FrohlichBH
    from galerkin.magnetostatics3d import conduction_current_density
    curve = FrohlichBH(initial_relative_permeability=1000.0, saturation_flux_density=1.6)
    mesh = coax_iron_mesh(clmax, "sleeve")
    Ji, _ = conduction_current_density(mesh, "inner", current=1.0, terminals=(region_faces(mesh, "inner", "z0"),
                                                                             region_faces(mesh, "inner", "z1")))
    Jo, _ = conduction_current_density(mesh, "outer", current=1.0, terminals=(region_faces(mesh, "outer", "z1"),
                                                                             region_faces(mesh, "outer", "z0")))
    r = solve_magnetostatics_3d(mesh, current_density=(Ji + Jo)*M2_I, flux_walls=["z0", "z1"],
                                magnetic_material={"iron": curve})
    vol = tet_gradients(mesh)[1]
    B = np.linalg.norm(r.magnetic_flux_density, axis=1)
    iron = mesh.regions == 3
    HB = np.where(iron, curve._h(B)*B, B*B/mu_0)
    I = M2_I
    kw = dict(epsabs=0.0, epsrel=1e-13, limit=200)
    lin = lambda h, lo, hi: quad(lambda x: mu_0*h(x)**2*2*np.pi*x, lo, hi, **kw)[0]
    exact = {"inner": lin(lambda x: I*x/(2*np.pi*a*a), 0, a),
             "gap": lin(lambda x: I/(2*np.pi*x), a, sleeve[0]) + lin(lambda x: I/(2*np.pi*x), sleeve[1], b),
             "outer": lin(lambda x: I*(c*c - x*x)/(2*np.pi*x*(c*c - b*b)), b, c),
             "iron": quad(lambda x: (I/(2*np.pi*x))*frohlich_flux_density(I/(2*np.pi*x), 1000.0, 1.6)*2*np.pi*x,
                          sleeve[0], sleeve[1], **kw)[0]}
    areas = {"inner": np.pi*a*a, "gap": np.pi*(b*b - a*a) - np.pi*(sleeve[1]**2 - sleeve[0]**2),
             "outer": np.pi*(c*c - b*b), "iron": np.pi*(sleeve[1]**2 - sleeve[0]**2)}
    total = sum(exact.values())
    out = dict(clmax=clmax, total=None)
    numeric = 0.0
    for k, name in enumerate(mesh.region_names):
        mask = mesh.regions == k
        value = float(np.sum(vol[mask]*HB[mask]))/clmax
        numeric += value
        out[name] = dict(share=exact[name]/total, error=value/exact[name] - 1,
                         contribution=(value - exact[name])/total,
                         volume=float(vol[mask].sum())/clmax/areas[name] - 1)
    out["total"] = numeric/total - 1
    return out


def m2a_twin(clmax):
    """M2(a): 3D error, 2D twin error and d = 3D/2D - 1, the twin on the 3D mesh's own z0 triangulation (as the
    registered check, public commit 4bb397d4c, test_m2a_three_d_against_two_d_at_clmax_005)."""
    from scipy.spatial import cKDTree
    from magnetostatics3d_cases import coax_iron_mesh, coax_sleeve_reference, region_faces
    from galerkin.magnetostatics import FrohlichBH, solve_magnetostatics
    from galerkin.magnetostatics3d import conduction_current_density
    from galerkin.mesh import Mesh
    curve = FrohlichBH(initial_relative_permeability=1000.0, saturation_flux_density=1.6)
    mesh = coax_iron_mesh(clmax, "sleeve")
    Ji, _ = conduction_current_density(mesh, "inner", current=1.0, terminals=(region_faces(mesh, "inner", "z0"),
                                                                             region_faces(mesh, "inner", "z1")))
    Jo, _ = conduction_current_density(mesh, "outer", current=1.0, terminals=(region_faces(mesh, "outer", "z1"),
                                                                             region_faces(mesh, "outer", "z0")))
    r = solve_magnetostatics_3d(mesh, current_density=(Ji + Jo)*M2_I, flux_walls=["z0", "z1"],
                                magnetic_material={"iron": curve})
    three = float(r.load @ r.vector_potential)/M2_I/clmax
    f = mesh.tagged_faces["z0"]
    nodes = np.unique(f)
    loc = np.full(mesh.num_nodes, -1)
    loc[nodes] = np.arange(len(nodes))
    tri = loc[f]
    xy = mesh.nodes[nodes][:, :2]
    regions = mesh.regions[cKDTree(mesh.nodes[mesh.tets].mean(axis=1)[:, :2]).query(xy[tri].mean(axis=1))[1]]
    plane = Mesh(xy, tri, {}, regions=regions, region_names=list(mesh.region_names))
    two_r = solve_magnetostatics(plane, relative_permeability={"inner": 1.0, "gap": 1.0, "outer": 1.0},
                                 conductors={"inner": ("inner", M2_I), "outer": ("outer", -M2_I)},
                                 reference_magnetic_vector_potential={0: 0.0}, magnetic_material={"iron": curve})
    P = xy[tri]
    d1, d2 = P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]
    area = 0.5*np.abs(d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0])
    two = float(np.sum(np.asarray(two_r.current_density)*area
                       *np.asarray(two_r.magnetic_vector_potential)[tri].mean(axis=1)))/M2_I
    ref = coax_sleeve_reference(M2_I, 1000.0, 1.6)
    return dict(clmax=clmax, three=three/ref - 1, two=two/ref - 1, d=three/two - 1)


def p3(s, shells=(0.03, 0.06)):
    """P3: sphere (a = 0.1 m) at (0, 0, 0.2) over the natural face z = 0 (mu = infinity plane); the other five faces
    take the exact A of the dipole plus its image at (0, 0, -0.2); F_z on the sphere per shell."""
    from magnetostatics3d_cases import dipole_vector_potential, magnet_spheres_mesh, sphere_moment
    from galerkin.magnetostatics3d import magnetic_force_3d
    m = sphere_moment(A_R, BR)
    image = np.array([-m[0], -m[1], m[2]])
    mesh = magnet_spheres_mesh([(0, 0, 0.2)], A_R, (-.3, -.3, 0.0), (.3, .3, .5), s)
    A1, A2 = dipole_vector_potential(m, (0, 0, 0.2)), dipole_vector_potential(image, (0, 0, -0.2))
    r = solve_magnetostatics_3d(mesh, current_density=np.zeros((mesh.num_tets, 3)),
                                flux_walls=["x0", "x1", "y0", "y1", "z1"], wall_vector_potential=lambda p: A1(p) + A2(p),
                                permanent_magnet={"sphere0": (BR, 1.0)})
    ref = -375.00
    out = dict(s=s, tets=int(mesh.num_tets))
    for t in shells:
        fz = float(magnetic_force_3d(r, body="sphere0", thickness=t).force[2])
        out[f"force {t}"] = fz
        out[f"error {t}"] = fz/ref - 1
    return out


def p2(s, shells=(0.03, 0.06)):
    """P2: the force on sphere 2 (z component, N) and its relative error per shell."""
    from magnetostatics3d_cases import dipole_force, dipole_vector_potential, magnet_spheres_mesh, sphere_moment
    from galerkin.magnetostatics3d import magnetic_force_3d
    m = sphere_moment(A_R, BR)
    c2 = (0, 0, 0.35)
    mesh = magnet_spheres_mesh([(0, 0, 0), c2], A_R, (-.3, -.3, -.3), (.3, .3, .65), s)
    A1, A2 = dipole_vector_potential(m, (0, 0, 0)), dipole_vector_potential(m, c2)
    r = solve_magnetostatics_3d(mesh, current_density=np.zeros((mesh.num_tets, 3)), flux_walls=BOX_WALLS,
                                wall_vector_potential=lambda p: A1(p) + A2(p),
                                permanent_magnet={"sphere0": (BR, 1.0), "sphere1": (BR, 1.0)})
    ref = dipole_force(m, (0, 0, 0), m, c2)[2]
    out = dict(s=s, tets=int(mesh.num_tets), reference=float(ref))
    for t in shells:
        fz = float(magnetic_force_3d(r, body="sphere1", thickness=t).force[2])
        out[f"force {t}"] = fz
        out[f"error {t}"] = fz/ref - 1
    return out


def jitter(kind, base, factors=(0.98, 0.99, 1.0, 1.01, 1.02), **kw):
    fn = {"m1": m1, "m2a": m2a, "p2": p2}[kind]
    return [fn(base*f, **kw) for f in factors]


# -- MS-6: the condition of the layered boxes' cotree system ----------------------------------------------------

def cotree_kappa(result):
    """The registered measure: 1-norm condition estimate of the cotree block of a NumPy solve."""
    cot = result.gauge.cotree_edges
    Kcc = result.stiffness[cot][:, cot].tocsc()
    lu = sla.splu(Kcc)
    inverse = sla.LinearOperator(Kcc.shape, matvec=lu.solve, rmatvec=lambda x: lu.solve(x, trans="T"))
    return float(sla.onenormest(Kcc)*sla.onenormest(inverse))


def layered_box(n, orientation, mu1=1.0, mu2=50.0, b0=1.0):
    box = box_mesh(1.0, 1.0, 1.0, n, n, n)
    first = box.nodes[box.tets].mean(axis=1)[:, 0] < 0.5
    mur = np.where(first, mu1, mu2)
    if orientation == "normal":
        walls, wall = BOX_WALLS, (lambda p: b0*0.5*np.stack([0*p[:, 0], -p[:, 2], p[:, 1]], axis=1))
    else:
        walls, wall = ["x0", "x1", "y0", "y1"], (lambda p: b0*np.stack([0*p[:, 0], p[:, 0], 0*p[:, 0]], axis=1))
    return solve_magnetostatics_3d(box, current_density=np.zeros((box.num_tets, 3)), relative_permeability=mur,
                                   flux_walls=walls, wall_vector_potential=wall)


def ms6(sizes=(2, 4, 6), contrasts=(1.0, 20.0, 50.0, 1000.0)):
    rows = []
    for orientation in ("normal", "parallel"):
        for n in sizes:
            for mu2 in contrasts:
                k = cotree_kappa(layered_box(n, orientation, mu2=mu2))
                rows.append(dict(orientation=orientation, n=n, mu2=mu2, kappa=k, decidable=bool(k*EPS*100 <= 1e-10)))
    return dict(kappa_limit=1e-10/(EPS*100), rows=rows)


if __name__ == "__main__":
    task, *rest = sys.argv[1:]
    if task in ("m1", "m1_split", "m2a", "m2a_split", "m2a_twin", "p2", "p3"):
        args = [float(x) for x in rest]
        print(json.dumps({"m1": lambda: m1(*args), "m1_split": lambda: m1_split(*args), "m2a": lambda: m2a(*args), "m2a_split": lambda: m2a_split(*args),
                          "m2a_twin": lambda: m2a_twin(*args), "p3": lambda: p3(*args),
                          "p2": lambda: p2(*args)}[task]()))
    elif task == "ms1":
        print(json.dumps(ms1(int(rest[0]), *rest[1:])))
    else:
        print(json.dumps({"ms6": ms6}[task](), indent=1))
