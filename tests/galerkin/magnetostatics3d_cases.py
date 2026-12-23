# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Geometry, meshes and independent references of the 3D magnetostatic validation cases.

Used by tests/galerkin/test_magnetostatics3d.py and the convergence series of the docs page.
Case names follow the pre-registration (docs/packages/galerkin/magnetostatics_3d.md):

- T1 toroid: an axisymmetric poloidal current with stream function psi = I f(r) g(z); its H is
  exactly T = psi / (2 pi r) phi_hat, zero outside, so L = mu0/(2 pi) F (h + 2t/3) with no box error.
- T2 coaxial line per unit length (and T3, its 2D A_z twin on the same cross-section).
- T4 permeable sphere in a uniform field, exact tangential A on the box.
- T5 thin rings: Neumann integral of the DC distribution j ~ 1/rho of a torus.
"""
import hashlib
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.constants import mu_0
from scipy.special import ellipe, ellipkm1

from galerkin.mesh3d import Mesh3D, box_mesh

# ----------------------------------------------------------------------------- T1 toroid
TOROID = dict(a=0.2, b=0.5, c=0.6, t=0.1, h=0.6)


def coax_bracket(a, b, c):
    """F = 1/4 + ln(b/a) + [c^4 ln(c/b) - (3c^2 - b^2)(c^2 - b^2)/4] / (c^2 - b^2)^2."""
    return (0.25 + np.log(b / a)
            + (c ** 4 * np.log(c / b) - (3 * c * c - b * b) * (c * c - b * b) / 4) / (c * c - b * b) ** 2)


def toroid_inductance(a=0.2, b=0.5, c=0.6, t=0.1, h=0.6):
    """Exact L of the T1 source (H); the gap share mu0 h ln(b/a) / (2 pi) is the textbook toroid."""
    return mu_0 / (2 * np.pi) * coax_bracket(a, b, c) * (h + 2 * t / 3)


def toroid_field(p, current=1.0, a=0.2, b=0.5, c=0.6, t=0.1, h=0.6):
    """T(p) = I f(r) g(z) / (2 pi r) phi_hat in A/m, (P, 3)."""
    x, y, z = p[:, 0], p[:, 1], p[:, 2]
    r2 = x * x + y * y
    r = np.sqrt(r2)
    f = np.where(r < a, r2 / a ** 2, np.where(r <= b, 1.0,
                 np.where(r < c, (c * c - r2) / (c * c - b * b), 0.0)))
    g = np.clip(np.minimum((z + t) / t, (h + t - z) / t), 0.0, 1.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        s = np.where(r2 > 1e-30, current * f * g / (2 * np.pi * r2), current * g / (2 * np.pi * a * a))
    return np.stack([-y * s, x * s, 0.0 * s], axis=1)


def toroid_mesh(n):
    """Kuhn box [-0.7, 0.7]^2 x [-0.2, 0.8] with n cells across x and y (z aligned with t = 0.1)."""
    nz = max(1, round(n / 1.4))
    mesh = box_mesh(1.4, 1.4, 1.0, n, n, nz)
    mesh.nodes[:] -= np.array([0.7, 0.7, 0.2])
    return mesh


BOX_WALLS = ["x0", "x1", "y0", "y1", "z0", "z1"]

# ----------------------------------------------------------------------------- Gmsh meshes


def gmsh_command():
    try:
        import gmshio
    except ImportError:
        return None
    return gmshio.gmsh_command()


def run_geo(geo, clmax):
    from galerkin.gmsh import read_msh
    with tempfile.TemporaryDirectory() as d:
        src, out = Path(d) / "m.geo", Path(d) / "m.msh"
        src.write_text(geo)
        proc = subprocess.run([*gmsh_command(), "-3", str(src), "-format", "msh41", "-o", str(out),
                               "-v", "1", "-clmax", repr(float(clmax))], capture_output=True, text=True)
        if proc.returncode:
            raise RuntimeError(proc.stdout + proc.stderr)
        return read_msh(out)


def outward_faces(nodes, tets):
    """Exterior faces of a tetrahedral mesh, wound with outward normals."""
    loc = [(0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 3, 1), (1, 2, 3, 0)]
    faces = np.concatenate([tets[:, list(q[:3])] for q in loc])
    other = np.concatenate([tets[:, q[3]] for q in loc])
    _, idx, cnt = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
    keep = idx[cnt == 1]
    faces, other = faces[keep], other[keep]
    p = nodes
    normal = np.cross(p[faces[:, 1]] - p[faces[:, 0]], p[faces[:, 2]] - p[faces[:, 0]])
    flip = np.einsum("fd,fd->f", normal, p[other] - p[faces[:, 0]]) > 0
    faces[flip] = faces[flip][:, [0, 2, 1]]
    return faces


def coax_mesh(a, b, c, length, clmax, layers):
    """Coaxial line r < c, 0 < z < length: regions inner (r<a), gap, outer (b<r<c); faces z0, z1, side."""
    geo = f"""SetFactory("OpenCASCADE");
Disk(1) = {{0,0,0,{a}}}; Disk(2) = {{0,0,0,{b}}}; Disk(3) = {{0,0,0,{c}}};
s() = BooleanFragments{{ Surface{{1,2,3}}; Delete; }}{{}};
Extrude{{0,0,{length}}}{{ Surface{{s()}}; Layers{{{layers}}}; }}
Physical Volume("all") = Volume{{:}};
"""
    raw = run_geo(geo, clmax)
    p = raw.nodes
    cen = p[raw.tets].mean(axis=1)
    r = np.hypot(cen[:, 0], cen[:, 1])
    regions = np.where(r < a, 0, np.where(r < b, 1, 2))
    faces = outward_faces(p, raw.tets)
    zc = p[faces][:, :, 2].mean(axis=1)
    eps = 1e-9 * length
    tags = {"z0": faces[zc < eps], "z1": faces[zc > length - eps],
            "side": faces[(zc >= eps) & (zc <= length - eps)]}
    return Mesh3D(p, raw.tets, regions=regions, region_names=["inner", "gap", "outer"], tagged_faces=tags)


def faces_between(mesh, name, rmin, rmax):
    faces = mesh.tagged_faces[name]
    q = mesh.nodes[faces].mean(axis=1)
    r = np.hypot(q[:, 0], q[:, 1])
    return faces[(r > rmin) & (r < rmax)]


def sphere_box_mesh(radius, half, clmax):
    geo = f"""SetFactory("OpenCASCADE");
Box(1) = {{-{half},-{half},-{half},{2 * half},{2 * half},{2 * half}}}; Sphere(2) = {{0,0,0,{radius}}};
v() = BooleanFragments{{ Volume{{1}}; Delete; }}{{ Volume{{2}}; Delete; }};
Physical Volume("all") = Volume{{:}};
"""
    raw = run_geo(geo, clmax)
    p = raw.nodes
    regions = (np.linalg.norm(p[raw.tets].mean(axis=1), axis=1) > radius).astype(int)
    return Mesh3D(p, raw.tets, regions=regions, region_names=["sphere", "air"],
                  tagged_faces={"box": outward_faces(p, raw.tets)})


def rings_mesh(major, minor, half, near, far, dz=None):
    """Torus ring1 (and ring2 at height dz) made of two half tori, so y = 0 is a mesh plane."""
    rings = (f"Torus(2) = {{0,0,0,{major},{minor},Pi}}; Torus(3) = {{0,0,0,{major},{minor},Pi}};\n"
             "Rotate{{0,0,1},{0,0,0},Pi}{Volume{3};}\n")
    tags = "2,3"
    if dz is not None:
        rings += (f"Torus(4) = {{0,0,{dz},{major},{minor},Pi}}; Torus(5) = {{0,0,{dz},{major},{minor},Pi}};\n"
                  "Rotate{{0,0,1},{0,0,0},Pi}{Volume{5};}\n")
        tags = "2,3,4,5"
    geo = f"""SetFactory("OpenCASCADE");
Box(1) = {{-{half},-{half},-{half},{2 * half},{2 * half},{2 * half}}};
{rings}v() = BooleanFragments{{ Volume{{1}}; Delete; }}{{ Volume{{{tags}}}; Delete; }};
Physical Volume("all") = Volume{{:}};
ts() = Abs(Boundary{{ Volume{{{tags}}}; }});
Field[1] = Distance; Field[1].SurfacesList = {{ts()}}; Field[1].Sampling = 40;
Field[2] = Threshold; Field[2].InField = 1; Field[2].SizeMin = {near}; Field[2].SizeMax = {far};
Field[2].DistMin = {minor / 2}; Field[2].DistMax = {major};
Background Field = 2;
Mesh.MeshSizeExtendFromBoundary = 0; Mesh.MeshSizeFromPoints = 0; Mesh.MeshSizeFromCurvature = 0;
"""
    raw = run_geo(geo, far)
    p = raw.nodes
    cen = p[raw.tets].mean(axis=1)

    def inside(zc):
        return np.hypot(np.hypot(cen[:, 0], cen[:, 1]) - major, cen[:, 2] - zc) < minor

    regions = np.zeros(raw.num_tets, dtype=int)
    regions[inside(0.0)] = 1
    names = ["air", "ring1"]
    if dz is not None:
        regions[inside(dz)] = 2
        names.append("ring2")
    return Mesh3D(p, raw.tets, regions=regions, region_names=names,
                  tagged_faces={"box": outward_faces(p, raw.tets)})


def ring_cut_faces(mesh, region):
    """Interior faces of a ring in the plane y = 0 at x > 0, wound with normal +y."""
    tets = mesh.tets[mesh.regions == mesh.region_names.index(region)]
    loc = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
    faces = np.concatenate([tets[:, list(q)] for q in loc])
    p = mesh.nodes
    on = (np.abs(p[faces][:, :, 1]).max(axis=1) < 1e-9) & (p[faces][:, :, 0].min(axis=1) > 0)
    faces = faces[on]
    _, idx = np.unique(np.sort(faces, axis=1), axis=0, return_index=True)
    faces = faces[idx]
    normal = np.cross(p[faces[:, 1]] - p[faces[:, 0]], p[faces[:, 2]] - p[faces[:, 0]])
    faces[normal[:, 1] < 0] = faces[normal[:, 1] < 0][:, [0, 2, 1]]
    return faces

# ----------------------------------------------------------------------------- T4 sphere


def sphere_fields(radius, mur, b0=1.0):
    """(B inside, A outside (callable), B outside (callable)) of a sphere in B0 z_hat."""
    k = radius ** 3 * (mur - 1) / (mur + 2) * b0
    zhat = np.array([0.0, 0.0, 1.0])

    def a_out(p):
        r = np.linalg.norm(p, axis=1)[:, None]
        zx = np.cross(np.broadcast_to(zhat, p.shape), p)
        return 0.5 * b0 * zx + k * zx / r ** 3

    def b_out(p):
        r = np.linalg.norm(p, axis=1)[:, None]
        n = p / r
        return b0 * zhat + k * (3 * n * (n @ zhat)[:, None] - zhat) / r ** 3

    return 3 * mur / (mur + 2) * b0, a_out, b_out

# ----------------------------------------------------------------------------- T5 rings


def filament_mutual(r1, z1, r2, z2):
    """Mutual inductance of two coaxial circular filaments (H), elliptic-integral form."""
    den = (r1 + r2) ** 2 + (z1 - z2) ** 2
    m = 4 * r1 * r2 / den
    m1 = ((r1 - r2) ** 2 + (z1 - z2) ** 2) / den
    k = np.sqrt(m)
    return mu_0 * np.sqrt(r1 * r2) * ((2 / k - k) * ellipkm1(m1) - 2 / k * ellipe(m))


def _gauss(n, lo, hi):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (hi - lo) * (x + 1) + lo, 0.5 * (hi - lo) * w


def torus_self_inductance(major, minor, n_r=24, n_t=48, n_s=24, n_p=96):
    """L of a torus carrying its DC distribution j = I / (rho C): Neumann double integral.

    The inner integral uses polar coordinates centred on the outer point, which removes the
    logarithmic singularity (integrand s log s); the outer one Gauss in r, trapezoid in angle.
    """
    C = 2 * np.pi * (major - np.sqrt(major ** 2 - minor ** 2))
    rr, wr = _gauss(n_r, 0.0, minor)
    tt = np.arange(n_t) * 2 * np.pi / n_t
    ss, ws = np.polynomial.legendre.leggauss(n_s)
    ph = np.arange(n_p) * 2 * np.pi / n_p
    u = np.stack([np.cos(ph), np.sin(ph)], axis=1)
    total = 0.0
    for r, w_r in zip(rr, wr):
        for t in tt:
            P = np.array([r * np.cos(t), r * np.sin(t)])
            pu = u @ P
            smax = -pu + np.sqrt(pu ** 2 - P @ P + minor ** 2)
            s = 0.5 * smax[:, None] * (ss[None, :] + 1)
            w = 0.5 * smax[:, None] * ws[None, :]
            rho1, rho2 = major + P[0], major + P[0] + s * u[:, 0:1]
            f = filament_mutual(rho1, P[1], rho2, P[1] + s * u[:, 1:2]) / (rho1 * rho2)
            total += np.sum(f * s * w) * (2 * np.pi / n_p) * r * w_r * (2 * np.pi / n_t)
    return total / C ** 2


def torus_mutual_inductance(major, minor, dz, n=16):
    """M of two coaxial tori (same radii, offset dz) with DC distributions; smooth integrand."""
    rr, wr = _gauss(n, 0.0, minor)
    tt = np.arange(2 * n) * np.pi / n
    R, Tt = np.meshgrid(rr, tt, indexing="ij")
    rho = (major + R * np.cos(Tt)).ravel()
    z = (R * np.sin(Tt)).ravel()
    C = 2 * np.pi * (major - np.sqrt(major ** 2 - minor ** 2))
    w = ((wr[:, None] * rr[:, None]) * np.full_like(Tt, np.pi / n)).ravel() / (rho * C)
    return float(np.sum(w[:, None] * w[None, :]
                        * filament_mutual(rho[:, None], z[:, None], rho[None, :], z[None, :] + dz)))


# ----------------------------------------------------------------------------- eddy currents (stage 2)

def wire_mesh(a, b, length, skin, far, layers):
    """Round wire r < a in a return cylinder r < b (side face 'side'), 0 < z < length.

    Cross-section graded: size ``skin`` within 2 skin of the wire surface (both sides), ``far``
    beyond; extruded in ``layers`` layers. Regions wire, air; faces z0, z1, side.
    """
    geo = f"""SetFactory("OpenCASCADE");
Disk(1) = {{0,0,0,{a}}}; Disk(2) = {{0,0,0,{b}}};
s() = BooleanFragments{{ Surface{{1,2}}; Delete; }}{{}};
rim() = Curve In BoundingBox{{-{1.01 * a},-{1.01 * a},-{0.01 * a},{1.01 * a},{1.01 * a},{0.01 * a}}};
Field[1] = Distance; Field[1].CurvesList = {{rim()}}; Field[1].Sampling = 400;
Field[2] = Threshold; Field[2].InField = 1; Field[2].SizeMin = {skin}; Field[2].SizeMax = {far};
Field[2].DistMin = {2 * skin}; Field[2].DistMax = {2 * skin + 4 * far};
Background Field = 2;
Mesh.MeshSizeExtendFromBoundary = 0; Mesh.MeshSizeFromPoints = 0; Mesh.MeshSizeFromCurvature = 0;
Extrude{{0,0,{length}}}{{ Surface{{s()}}; Layers{{{layers}}}; }}
Physical Volume("all") = Volume{{:}};
"""
    raw = run_geo(geo, far)
    p = raw.nodes
    cen = p[raw.tets].mean(axis=1)
    regions = (np.hypot(cen[:, 0], cen[:, 1]) > a).astype(int)
    faces = outward_faces(p, raw.tets)
    zc = p[faces][:, :, 2].mean(axis=1)
    eps = 1e-9 * length
    tags = {"z0": faces[zc < eps], "z1": faces[zc > length - eps],
            "side": faces[(zc >= eps) & (zc <= length - eps)]}
    return Mesh3D(p, raw.tets, regions=regions, region_names=["wire", "air"], tagged_faces=tags)


def wire_impedance_per_length(a, b, sigma, omega):
    """Z' = k J0(ka) / (2 pi a sigma J1(ka)) + j omega mu0 ln(b/a) / (2 pi), exp(+j omega t), k^2 = -j omega mu0 sigma."""
    from scipy.special import jv
    k = np.sqrt(-1j * omega * mu_0 * sigma)
    return k * jv(0, k * a) / (2 * np.pi * a * sigma * jv(1, k * a)) + 1j * omega * mu_0 * np.log(b / a) / (2 * np.pi)


def conducting_sphere_mesh(radius, half, inside, outside):
    """Sphere (region 'sphere') in the box [-half, half]^3 ('air'), size ``inside`` in the sphere and
    ``outside`` beyond (a Ball field), one face tag 'box'."""
    geo = f"""SetFactory("OpenCASCADE");
Box(1) = {{-{half},-{half},-{half},{2 * half},{2 * half},{2 * half}}}; Sphere(2) = {{0,0,0,{radius}}};
v() = BooleanFragments{{ Volume{{1}}; Delete; }}{{ Volume{{2}}; Delete; }};
Physical Volume("all") = Volume{{:}};
Field[1] = Ball; Field[1].Radius = {radius}; Field[1].Thickness = {0.5 * radius};
Field[1].VIn = {inside}; Field[1].VOut = {outside};
Background Field = 1;
Mesh.MeshSizeExtendFromBoundary = 0; Mesh.MeshSizeFromPoints = 0; Mesh.MeshSizeFromCurvature = 0;
"""
    raw = run_geo(geo, outside)
    p = raw.nodes
    regions = (np.linalg.norm(p[raw.tets].mean(axis=1), axis=1) > radius).astype(int)
    return Mesh3D(p, raw.tets, regions=regions, region_names=["sphere", "air"],
                  tagged_faces={"box": outward_faces(p, raw.tets)})


# ----------------------------------------------------------------------------- nonlinear (M1)

def toroid_core_mesh(clmax, a=0.2, b=0.5, c=0.6, t=0.1, h=0.6):
    """The T1 box [-0.7, 0.7]^2 x [-0.2, 0.8], meshed conformingly to the core a < r < b, 0 < z < h
    (regions core, air) and to every surface where the T1 source has a kink (r = a, b, c for
    -t < z < h + t; z = -t, 0, h, h + t for r < c); the six faces tagged x0..z1 as in box_mesh."""
    geo = f"""SetFactory("OpenCASCADE");
Box(1) = {{-0.7,-0.7,-0.2,1.4,1.4,1.0}};
Cylinder(2) = {{0,0,{-t},0,0,{h + 2 * t},{c}}};
Cylinder(3) = {{0,0,{-t},0,0,{h + 2 * t},{b}}};
Cylinder(4) = {{0,0,{-t},0,0,{h + 2 * t},{a}}};
Cylinder(5) = {{0,0,0,0,0,{h},{c}}};
v() = BooleanFragments{{ Volume{{1}}; Delete; }}{{ Volume{{2,3,4,5}}; Delete; }};
Physical Volume("all") = Volume{{:}};
"""
    raw = run_geo(geo, clmax)
    p = raw.nodes
    cen = p[raw.tets].mean(axis=1)
    r = np.hypot(cen[:, 0], cen[:, 1])
    core = (r > a) & (r < b) & (cen[:, 2] > 0) & (cen[:, 2] < h)
    faces = outward_faces(p, raw.tets)
    q = p[faces]
    tags = {}
    for name, axis, value in (("x0", 0, -0.7), ("x1", 0, 0.7), ("y0", 1, -0.7), ("y1", 1, 0.7),
                              ("z0", 2, -0.2), ("z1", 2, 0.8)):
        tags[name] = faces[np.all(np.isclose(q[:, :, axis], value, atol=1e-9), axis=1)]
    return Mesh3D(p, raw.tets, regions=core.astype(int), region_names=["air", "core"], tagged_faces=tags)


def frohlich_flux_density(H, initial_relative_permeability, saturation_flux_density):
    """B(H) = mu0 H + H / (a + b H), a = 1/(mu0 (mu_i - 1)), b = 1/B_s: closed form, no inversion."""
    a = 1.0 / (mu_0 * (initial_relative_permeability - 1.0))
    return mu_0 * H + H / (a + H / saturation_flux_density)


def saturated_toroid_reference(current, mu_i, b_s, a=0.2, b=0.5, c=0.6, t=0.1, h=0.6):
    """Exact Lambda(I) = (1/I) int H.B dV, W = int w dV and W' = int w* dV for the T1 source with a
    Froehlich core in a < r < b, 0 < z < h. H = I f g / (2 pi r) whatever the material (azimuthal,
    axisymmetric); only the core is nonlinear, where f = g = 1, so H = I / (2 pi r) there and the
    correction to the linear result is a 1D integral in r (adaptive quad, rel 1e-13)."""
    from scipy.integrate import quad
    lin_L = toroid_inductance(a, b, c, t, h)                    # (1/I^2) int mu0 H^2 dV
    af = 1.0 / (mu_0 * (mu_i - 1.0))
    bf = 1.0 / b_s

    def H(r):
        return current / (2 * np.pi * r)

    def Bc(r):
        return frohlich_flux_density(H(r), mu_i, b_s)

    def w_core(r):        # int_0^B H dB' = mu0 H^2/2 + (a/b^2)[ln(1+x) - x/(1+x)], x = bH/a
        x = bf * H(r) / af
        return 0.5 * mu_0 * H(r) ** 2 + af / bf ** 2 * (np.log1p(x) - x / (1 + x))

    def ws_core(r):       # int_0^H B dH' = mu0 H^2/2 + (a/b^2)[x - ln(1+x)]
        x = bf * H(r) / af
        return 0.5 * mu_0 * H(r) ** 2 + af / bf ** 2 * (x - np.log1p(x))

    kw = dict(epsabs=0.0, epsrel=1e-13, limit=200)
    dHB = h * quad(lambda r: (H(r) * Bc(r) - mu_0 * H(r) ** 2) * 2 * np.pi * r, a, b, **kw)[0]
    dW = h * quad(lambda r: (w_core(r) - 0.5 * mu_0 * H(r) ** 2) * 2 * np.pi * r, a, b, **kw)[0]
    dWs = h * quad(lambda r: (ws_core(r) - 0.5 * mu_0 * H(r) ** 2) * 2 * np.pi * r, a, b, **kw)[0]
    meanB = quad(lambda r: Bc(r) * 2 * np.pi * r, a, b, **kw)[0] / (np.pi * (b * b - a * a))
    linear = lin_L * current ** 2
    return {"flux_linkage": (linear + dHB) / current, "energy": 0.5 * linear + dW,
            "coenergy": 0.5 * linear + dWs, "core_mean_flux_density": meanB}


def coax_iron_mesh(clmax, kind, a=0.1, b=0.3, c=0.4, sleeve=(0.15, 0.25), block=((0.2, 0.0), 0.06)):
    """M2: the T2 coax, one layer of height clmax, with iron in the gap: kind 'sleeve' (an annulus
    sleeve[0] < r < sleeve[1]) or 'block' (a square of side block[1] centred at block[0]).
    Regions inner, gap, outer, iron; faces z0, z1, side (r = c)."""
    if kind == "sleeve":
        iron = f"Disk(4) = {{0,0,0,{sleeve[0]}}}; Disk(5) = {{0,0,0,{sleeve[1]}}};"
        tags = "1,2,3,4,5"
    else:
        (x0, y0), s = block
        iron = f"Rectangle(4) = {{{x0 - s / 2},{y0 - s / 2},0,{s},{s}}};"
        tags = "1,2,3,4"
    geo = f"""SetFactory("OpenCASCADE");
Disk(1) = {{0,0,0,{a}}}; Disk(2) = {{0,0,0,{b}}}; Disk(3) = {{0,0,0,{c}}}; {iron}
s() = BooleanFragments{{ Surface{{{tags}}}; Delete; }}{{}};
Extrude{{0,0,{clmax}}}{{ Surface{{s()}}; Layers{{1}}; }}
Physical Volume("all") = Volume{{:}};
"""
    raw = run_geo(geo, clmax)
    p = raw.nodes
    cen = p[raw.tets].mean(axis=1)
    r = np.hypot(cen[:, 0], cen[:, 1])
    regions = np.where(r < a, 0, np.where(r < b, 1, 2))
    if kind == "sleeve":
        is_iron = (r > sleeve[0]) & (r < sleeve[1])
    else:
        (x0, y0), s = block
        is_iron = (np.abs(cen[:, 0] - x0) < s / 2) & (np.abs(cen[:, 1] - y0) < s / 2)
    regions[is_iron] = 3
    faces = outward_faces(p, raw.tets)
    zc = p[faces][:, :, 2].mean(axis=1)
    eps = 1e-9 * clmax
    tags = {"z0": faces[zc < eps], "z1": faces[zc > clmax - eps],
            "side": faces[(zc >= eps) & (zc <= clmax - eps)]}
    return Mesh3D(p, raw.tets, regions=regions, region_names=["inner", "gap", "outer", "iron"], tagged_faces=tags)


def coax_sleeve_reference(current, mu_i, b_s, a=0.1, b=0.3, c=0.4, sleeve=(0.15, 0.25)):
    """Exact Lambda' (Wb/m) of the coax with a Froehlich sleeve: H = I/(2 pi r) in the gap whatever the
    material; the linear part is the T2 bracket, the sleeve adds (1/I) int (H B(H) - mu0 H^2) 2 pi r dr."""
    from scipy.integrate import quad
    H = lambda r: current / (2 * np.pi * r)
    extra = quad(lambda r: (H(r) * frohlich_flux_density(H(r), mu_i, b_s) - mu_0 * H(r) ** 2) * 2 * np.pi * r,
                 sleeve[0], sleeve[1], epsabs=0.0, epsrel=1e-13, limit=200)[0]
    return mu_0 / (2 * np.pi) * coax_bracket(a, b, c) * current + extra / current


def region_faces(mesh, region, tag):
    """Faces of boundary ``tag`` that are faces of a tetrahedron of ``region`` (not by face centroid)."""
    tets = mesh.tets[mesh.regions == mesh.region_names.index(region)]
    own = {tuple(sorted(f)) for q in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)) for f in tets[:, list(q)]}
    faces = mesh.tagged_faces[tag]
    return faces[[tuple(sorted(f)) in own for f in faces]]


# ----------------------------------------------------------------------------- magnets and force

def _num(x):
    """The registered number format of the magnet-force meshes: repr(round(x, 12))."""
    return repr(round(float(x), 12))


def magnet_spheres_geo(centres, radius, lo, hi, s=1.0):
    """(.geo text, clmax) of the registered magnet-force mesh rule: Ball fields h_in = radius/5 s,
    h_out = radius/2 s, Thickness radius/2, numbers as repr(round(x, 12)), -clmax = h_out. A single
    sphere at the origin uses the registered P1 form (one Ball field, no centre, no Min field)."""
    f = _num
    h_in, h_out = f(radius / 5 * s), f(radius / 2 * s)
    box = ",".join(f(v) for v in (*lo, *(h - l for h, l in zip(hi, lo))))
    head = f'SetFactory("OpenCASCADE");\nBox(1) = {{{box}}}; '
    if len(centres) == 1 and all(c == 0 for c in centres[0]):
        return (head + f"Sphere(2) = {{0,0,0,{f(radius)}}};\n"
                "v() = BooleanFragments{ Volume{1}; Delete; }{ Volume{2}; Delete; };\n"
                'Physical Volume("all") = Volume{:};\n'
                f"Field[1] = Ball; Field[1].Radius = {f(radius)}; Field[1].Thickness = {f(0.5 * radius)};\n"
                f"Field[1].VIn = {h_in}; Field[1].VOut = {h_out};\n"
                "Background Field = 1;\n"
                "Mesh.MeshSizeExtendFromBoundary = 0; Mesh.MeshSizeFromPoints = 0; Mesh.MeshSizeFromCurvature = 0;\n"), h_out
    spheres = "".join(f"Sphere({k + 2}) = {{{f(c[0])},{f(c[1])},{f(c[2])},{f(radius)}}}; " for k, c in enumerate(centres))
    tags = ",".join(str(k + 2) for k in range(len(centres)))
    fields = "".join(f"Field[{k + 1}] = Ball; Field[{k + 1}].Radius = {f(radius)}; Field[{k + 1}].Thickness = {f(0.5 * radius)};\n"
                     f"Field[{k + 1}].XCenter = {f(c[0])}; Field[{k + 1}].YCenter = {f(c[1])}; Field[{k + 1}].ZCenter = {f(c[2])};\n"
                     f"Field[{k + 1}].VIn = {h_in}; Field[{k + 1}].VOut = {h_out};\n" for k, c in enumerate(centres))
    n = len(centres)
    geo = (head + spheres + "\n"
           f"v() = BooleanFragments{{ Volume{{1}}; Delete; }}{{ Volume{{{tags}}}; Delete; }};\n"
           'Physical Volume("all") = Volume{:};\n'
           + fields +
           f"Field[{n + 1}] = Min; Field[{n + 1}].FieldsList = {{{','.join(str(k + 1) for k in range(n))}}};\n"
           f"Background Field = {n + 1};\n"
           "Mesh.MeshSizeExtendFromBoundary = 0; Mesh.MeshSizeFromPoints = 0; Mesh.MeshSizeFromCurvature = 0;\n")
    return geo, h_out


def run_geo_text(geo, clmax_text):
    """Gmsh -3 -format msh41 -clmax <clmax_text> (the exact text) and galerkin.gmsh.read_msh."""
    from galerkin.gmsh import read_msh
    with tempfile.TemporaryDirectory() as d:
        src, out = Path(d) / "m.geo", Path(d) / "m.msh"
        src.write_text(geo)
        proc = subprocess.run([*gmsh_command(), "-3", str(src), "-format", "msh41", "-o", str(out),
                               "-v", "1", "-clmax", clmax_text], capture_output=True, text=True)
        if proc.returncode:
            raise RuntimeError(proc.stdout + proc.stderr)
        return read_msh(out)


def magnet_spheres_mesh(centres, radius, lo, hi, s=1.0):
    """The mesh of magnet_spheres_geo: regions sphere0, sphere1, ... (tetrahedron centroid within
    radius of the centre) and air; one face tag per box side x0..z1."""
    geo, clmax = magnet_spheres_geo(centres, radius, lo, hi, s)
    raw = run_geo_text(geo, clmax)
    p = raw.nodes
    cen = p[raw.tets].mean(axis=1)
    n = len(centres)
    regions = np.full(raw.num_tets, n)
    for k, c in enumerate(centres):
        regions[np.linalg.norm(cen - np.asarray(c), axis=1) < radius] = k
    faces = outward_faces(p, raw.tets)
    q = p[faces]
    tags = {}
    for name, axis, value in (("x0", 0, lo[0]), ("x1", 0, hi[0]), ("y0", 1, lo[1]), ("y1", 1, hi[1]),
                              ("z0", 2, lo[2]), ("z1", 2, hi[2])):
        tags[name] = faces[np.all(np.isclose(q[:, :, axis], value, atol=1e-9), axis=1)]
    names = [f"sphere{k}" for k in range(n)] + ["air"]
    return Mesh3D(p, raw.tets, regions=regions, region_names=names, tagged_faces=tags)


def dipole_vector_potential(moment, centre):
    """A(p) = mu0/(4 pi) m x r / |r|^3 of a point dipole m (A m^2) at centre."""
    m, c = np.asarray(moment, dtype=float), np.asarray(centre, dtype=float)

    def field(p):
        r = p - c
        return mu_0 / (4 * np.pi) * np.cross(np.broadcast_to(m, r.shape), r) / np.linalg.norm(r, axis=1)[:, None] ** 3
    return field


def dipole_flux_density(moment, centre):
    m, c = np.asarray(moment, dtype=float), np.asarray(centre, dtype=float)

    def field(p):
        r = p - c
        d = np.linalg.norm(r, axis=1)[:, None]
        n = r / d
        return mu_0 / (4 * np.pi) * (3 * n * (n @ m)[:, None] - m) / d ** 3
    return field


def sphere_moment(radius, remanence):
    """m = 4 pi a^3 B_r / (3 mu0) of a uniformly magnetised sphere with mu_rec = 1."""
    return 4 * np.pi * radius ** 3 * np.asarray(remanence, dtype=float) / (3 * mu_0)


def dipole_force(m1, c1, m2, c2):
    """Force on dipole m2 at c2 in the field of m1 at c1: grad(m2 . B1) (exact for rigid spheres)."""
    m1, m2 = np.asarray(m1, float), np.asarray(m2, float)
    r = np.asarray(c2, float) - np.asarray(c1, float)
    d = np.linalg.norm(r)
    n = r / d
    return 3 * mu_0 / (4 * np.pi * d ** 4) * ((n @ m2) * m1 + (n @ m1) * m2 + (m1 @ m2) * n
                                               - 5 * (n @ m1) * (n @ m2) * n)


def magnet_surface_load(space, mask, magnetisation):
    """The magnet load by the independent surface path: int (M x n) . W_e dS over the faceted surface
    of the tetrahedra in ``mask`` (outward n), M constant (A/m); W_e is linear on a face, so the
    three-point edge-midpoint rule is exact. Faces between two magnet tetrahedra are left out (M is
    continuous across them). Equals int M . curl W_e dV exactly."""
    from galerkin.core.tets import tet_gradients
    mesh = space.mesh
    g, _ = tet_gradients(mesh)
    loc = [(0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 3, 1), (1, 2, 3, 0)]
    tets = np.flatnonzero(mask)
    faces = np.concatenate([mesh.tets[tets][:, list(q[:3])] for q in loc])
    owner = np.tile(tets, 4)
    slot = np.repeat(np.arange(4), len(tets))
    _, inv, cnt = np.unique(np.sort(faces, axis=1), axis=0, return_inverse=True, return_counts=True)
    surface = cnt[inv] == 1
    load = np.zeros(space.num_edges)
    I = np.array([0, 0, 0, 1, 1, 2]); J = np.array([1, 2, 3, 2, 3, 3])
    M = np.asarray(magnetisation, dtype=float)
    for f, t, k in zip(faces[surface], owner[surface], slot[surface]):
        p = mesh.nodes[f]
        n = np.cross(p[1] - p[0], p[2] - p[0])
        area = 0.5 * np.linalg.norm(n)
        n = n / (2 * area)
        opposite = mesh.nodes[mesh.tets[t, loc[k][3]]]
        if n @ (opposite - p[0]) > 0:
            n = -n
        K = np.cross(M, n)
        local = [list(mesh.tets[t]).index(v) for v in f]          # local vertex numbers of the face
        total = np.zeros(6)
        for a_, b_ in ((0, 1), (1, 2), (0, 2)):                    # edge midpoints of the face
            lam = np.zeros(4)
            lam[local[a_]] = lam[local[b_]] = 0.5
            W = lam[I, None] * g[t, J] - lam[J, None] * g[t, I]      # (6, 3)
            total += (area / 3) * (W @ K)
        np.add.at(load, space.tet_edges[t], total * space.signs[t])
    return load


# ----------------------------------------------------------------------------- stranded coils (eddy currents)
SOLENOID = dict(a=0.05, a_c=0.06, b_c=0.07, r_o=0.09, n=1000.0, sigma=1e6)
TRANSFORMER = dict(r_w=0.02, r1=0.04, r2=0.045, r3=0.07, r4=0.075, b=0.1, turns=100.0, sigma=1e6)


def disk_layer_geo(radii, rim, size_min, size_max, dist_min):
    """(.geo text, clmax text) of the registered stranded-coil mesh rule: concentric disks of
    ``radii``, a Threshold on the distance to the circle r = ``rim`` (SizeMin ``size_min`` within
    ``dist_min``, SizeMax ``size_max`` beyond dist_min + 4 size_max), one extruded layer of height
    size_min. Numbers as repr(round(x, 12))."""
    f = _num
    disks = " ".join(f"Disk({k + 1}) = {{0,0,0,{f(r)}}};" for k, r in enumerate(radii))
    tags = ",".join(str(k + 1) for k in range(len(radii)))
    box = ",".join(f(v) for v in (-1.01 * rim, -1.01 * rim, -0.01 * rim, 1.01 * rim, 1.01 * rim, 0.01 * rim))
    geo = (f'SetFactory("OpenCASCADE");\n{disks}\n'
           f"s() = BooleanFragments{{ Surface{{{tags}}}; Delete; }}{{}};\n"
           f"rim() = Curve In BoundingBox{{{box}}};\n"
           "Field[1] = Distance; Field[1].CurvesList = {rim()}; Field[1].Sampling = 400;\n"
           f"Field[2] = Threshold; Field[2].InField = 1; Field[2].SizeMin = {f(size_min)}; "
           f"Field[2].SizeMax = {f(size_max)};\n"
           f"Field[2].DistMin = {f(dist_min)}; Field[2].DistMax = {f(dist_min + 4 * size_max)};\n"
           "Background Field = 2;\n"
           "Mesh.MeshSizeExtendFromBoundary = 0; Mesh.MeshSizeFromPoints = 0; Mesh.MeshSizeFromCurvature = 0;\n"
           f"Extrude{{0,0,{f(size_min)}}}{{ Surface{{s()}}; Layers{{1}}; }}\n"
           'Physical Volume("all") = Volume{:};\n')
    return geo, f(size_max)


def disk_layer_mesh(radii, names, rim, size_min, size_max, dist_min):
    """The mesh of disk_layer_geo: region k = tetrahedra whose centroid radius lies below radii[k]
    (and not below radii[k-1]); faces z0, z1 and side (the outer cylinder)."""
    geo, clmax = disk_layer_geo(radii, rim, size_min, size_max, dist_min)
    raw = run_geo_text(geo, clmax)
    p = raw.nodes
    cen = p[raw.tets].mean(axis=1)
    regions = np.searchsorted(np.asarray(radii[:-1]), np.hypot(cen[:, 0], cen[:, 1]))
    faces = outward_faces(p, raw.tets)
    zc = p[faces][:, :, 2].mean(axis=1)
    eps = 1e-6 * size_min
    tags = {"z0": faces[zc < eps], "z1": faces[zc > size_min - eps],
            "side": faces[(zc >= eps) & (zc <= size_min - eps)]}
    return Mesh3D(p, raw.tets, regions=regions, region_names=list(names), tagged_faces=tags)


@lru_cache(maxsize=None)
def solenoid_mesh(s):
    """S1: core / gap / winding / outer; h_b = 0.003125 s (= delta_min/4, delta_min = a/4: the
    registered number; the registration's "min(delta_min/4, a/20)" is a recorded erratum)."""
    g = SOLENOID
    h_b = g["a"] / 16 * s
    return disk_layer_mesh((g["a"], g["a_c"], g["b_c"], g["r_o"]), ("core", "gap", "winding", "outer"),
                           g["a"], h_b, 0.005 * s, g["a"] / 4)


@lru_cache(maxsize=None)
def transformer_mesh(s):
    """S2: wire / air; h_b = 0.00125 s (= delta_min/4, delta_min = r_w/4: the registered number; the
    registration's "min(delta_min/4, r_w/20)" is a recorded erratum)."""
    g = TRANSFORMER
    h_b = g["r_w"] / 16 * s
    radii = (g["r_w"], g["r1"], g["r2"], g["r3"], g["r4"], g["b"])
    mesh = disk_layer_mesh(radii, ("wire", "air1", "air2", "air3", "air4", "air5"), g["r_w"], h_b, 0.005 * s,
                           g["r_w"] / 4)
    regions = np.where(mesh.regions == 0, 0, 1)
    return Mesh3D(mesh.nodes, mesh.tets, regions=regions, region_names=["wire", "air"],
                  tagged_faces=mesh.tagged_faces)


def mesh_sha256(mesh):
    return hashlib.sha256(np.ascontiguousarray(mesh.nodes, dtype="<f8").tobytes()
                          + np.ascontiguousarray(mesh.tets, dtype="<i8").tobytes()).hexdigest()


def solenoid_winding_field(p, n=SOLENOID["n"], a_c=SOLENOID["a_c"], b_c=SOLENOID["b_c"]):
    """S1 T = z_hat tau(r) per ampere: n inside a_c, n (b_c - r)/(b_c - a_c) in the winding, 0 beyond."""
    r = np.hypot(p[:, 0], p[:, 1])
    tau = n * np.clip((b_c - r) / (b_c - a_c), 0.0, 1.0)
    return np.stack([0.0 * tau, 0.0 * tau, tau], axis=1)


def solenoid_impedance_per_length(omega, sigma, g=SOLENOID):
    """Exact Z' = j omega lambda' (ohm/m) of the S1 winding per ampere, exp(+j omega t): core flux
    2 pi a B0 I1(gamma a)/(gamma I0(gamma a)), gamma = sqrt(j omega mu0 sigma) (B0 pi a^2 if sigma = 0),
    B linear across the winding, lambda' = int n/(b_c - a_c) Phi(r) dr."""
    from scipy.special import ive
    a, a_c, b_c, n = g["a"], g["a_c"], g["b_c"], g["n"]
    B0 = mu_0 * n
    if sigma == 0:
        core = B0 * np.pi * a * a
    else:
        gam = np.sqrt(1j * omega * mu_0 * sigma)
        core = 2 * np.pi * a * B0 * ive(1, gam * a) / (gam * ive(0, gam * a))
    C = core + B0 * np.pi * (a_c ** 2 - a ** 2)
    D = b_c - a_c
    P = 2 * np.pi * B0 / D * (b_c / 2 * ((b_c ** 3 - a_c ** 3) / 3 - a_c ** 2 * D)
                              - ((b_c ** 4 - a_c ** 4) / 4 - a_c ** 3 * D) / 3)
    return 1j * omega * (n * C + n / D * P)


def _transformer_f(r, g=TRANSFORMER):
    r1, r2, r3, r4 = g["r1"], g["r2"], g["r3"], g["r4"]
    return np.where(r < r1, 0.0, np.where(r < r2, (r * r - r1 * r1) / (r2 * r2 - r1 * r1),
                    np.where(r <= r3, 1.0, np.where(r < r4, (r4 * r4 - r * r) / (r4 * r4 - r3 * r3), 0.0))))


def transformer_winding_field(p, g=TRANSFORMER):
    """S2 T_t = N f(r)/(2 pi r) phi_hat per ampere."""
    x, y = p[:, 0], p[:, 1]
    r2 = x * x + y * y
    s = g["turns"] * _transformer_f(np.sqrt(r2), g) / (2 * np.pi * np.maximum(r2, 1e-300))
    return np.stack([-y * s, x * s, 0.0 * s], axis=1)


def transformer_mutual_per_length(g=TRANSFORMER):
    """M' = mu0 N F1/(2 pi), F1 = int f/r dr in closed form (H/m)."""
    r1, r2, r3, r4 = g["r1"], g["r2"], g["r3"], g["r4"]
    F1 = (((r2 ** 2 - r1 ** 2) / 2 - r1 ** 2 * np.log(r2 / r1)) / (r2 ** 2 - r1 ** 2) + np.log(r3 / r2)
          + (r4 ** 2 * np.log(r4 / r3) - (r4 ** 2 - r3 ** 2) / 2) / (r4 ** 2 - r3 ** 2))
    return mu_0 * g["turns"] * F1 / (2 * np.pi)


def transformer_self_inductance_per_length(g=TRANSFORMER):
    """L'_t = mu0 N^2/(2 pi) int f^2/r dr (H/m), quad to 1e-13 on each piece."""
    from scipy.integrate import quad
    pieces = ((g["r1"], g["r2"]), (g["r2"], g["r3"]), (g["r3"], g["r4"]))
    tot = sum(quad(lambda r: _transformer_f(np.array(r), g) ** 2 / r, lo, hi, epsabs=0.0, epsrel=1e-13,
                   limit=200)[0] for lo, hi in pieces)
    return mu_0 * g["turns"] ** 2 * tot / (2 * np.pi)
