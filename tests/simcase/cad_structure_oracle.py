# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed forms of the CAD stage 6b corpus (cad_structure_cases.json): static linear elasticity and
thermal stress, isotropic, SI units. Each function takes one dict of parameters; ``evaluate`` names them
for the corpus. Lengths are in metres, except where a name ends in ``_mm``."""


def lame_constants(p):
    """(lambda, mu) of young_modulus E and poisson_ratio nu."""
    e, nu = p["E"], p["nu"]
    return e * nu / ((1 + nu) * (1 - 2 * nu)), e / (2 * (1 + nu))


def bar_extension(p):
    """A prismatic bar of length L and section A pulled by F, free to contract: F L / (E A) (m)."""
    return p["F"] * p["L"] / (p["E"] * p["A"])


def bar_field(p):
    """Its displacement at (x, y, z) with the planes x = y = z = 0 held normal: (F / (E A)) (x, -nu y,
    -nu z) (m), component ``axis``."""
    s = p["F"] / (p["E"] * p["A"])
    return {"x": s * p["x"], "y": -p["nu"] * s * p["y"], "z": -p["nu"] * s * p["z"]}[p["axis"]]


def bar_stress(p):
    """Its uniform axial stress F / A (Pa)."""
    return p["F"] / p["A"]


def patch_field(p):
    """The patch test's linear field u = (d0 + a x, g x, c z) (m), component ``axis``."""
    return {"x": p["d0"] + p["a"] * p["x"], "y": p["g"] * p["x"], "z": p["c"] * p["z"]}[p["axis"]]


def patch_stress(p):
    """Its constant stress, component ``comp`` of xx, yy, zz, yz, xz, xy (Pa): strains a, 0, c and the
    engineering shear g (xy)."""
    lam, mu = lame_constants(p)
    trace = p["a"] + p["c"]
    return {"xx": lam * trace + 2 * mu * p["a"], "yy": lam * trace, "zz": lam * trace + 2 * mu * p["c"],
            "yz": 0.0, "xz": 0.0, "xy": mu * p["g"]}[p["comp"]]


def patch_traction_force(p):
    """The total force (N) of its stress on a face of area A with outward normal ``normal`` (a unit axis
    vector), component ``axis``: A sigma . n."""
    names = {("x", "x"): "xx", ("y", "y"): "yy", ("z", "z"): "zz", ("y", "z"): "yz", ("z", "y"): "yz",
             ("x", "z"): "xz", ("z", "x"): "xz", ("x", "y"): "xy", ("y", "x"): "xy"}
    total = 0.0
    for k, n in zip("xyz", p["normal"]):
        if n:
            total += n * patch_stress(dict(p, comp=names[(p["axis"], k)]))
    return p["A"] * total


def free_thermal_field(p):
    """A body heated uniformly by dT, free to expand from the planes x = y = z = 0: alpha dT (x, y, z) (m),
    component ``axis``."""
    return p["alpha"] * p["dT"] * p[p["axis"]]


def clamped_thermal_field(p):
    """A bar along x held at x = 0 and at its other end, and normal at y = 0 and z = 0, heated uniformly by
    dT: u = (0, alpha (1 + nu) dT y, alpha (1 + nu) dT z) (m), component ``axis``."""
    return 0.0 if p["axis"] == "x" else p["alpha"] * (1 + p["nu"]) * p["dT"] * p[p["axis"]]


def clamped_thermal_stress(p):
    """A bar held at both ends along its axis, free across it, heated uniformly by dT: -E alpha dT (Pa)."""
    return -p["E"] * p["alpha"] * p["dT"]


def thermal_overlap(p):
    """Two blocks of thickness t each, touching, each held at its outer face and heated by dT: each grows
    alpha dT t towards the other, so they overlap by 2 alpha dT t (m)."""
    return 2 * p["alpha"] * p["dT"] * p["t"]


def lame_radial_displacement(p):
    """A thick cylinder a <= r <= b under internal pressure P with free (open) ends: sigma_r = A - B / r^2,
    sigma_theta = A + B / r^2, A = P a^2 / (b^2 - a^2), B = P a^2 b^2 / (b^2 - a^2), the axial stress 0
    and the axial strain constant; u_r = ((1 - nu) A r + (1 + nu) B / r) / E (m)."""
    a, b = p["a"], p["b"]
    big_a = p["P"] * a * a / (b * b - a * a)
    big_b = big_a * b * b
    return ((1 - p["nu"]) * big_a * p["r"] + (1 + p["nu"]) * big_b / p["r"]) / p["E"]


def lame_hoop_stress(p):
    """Its hoop stress A + B / r^2 (Pa)."""
    a, b = p["a"], p["b"]
    big_a = p["P"] * a * a / (b * b - a * a)
    return big_a + big_a * b * b / (p["r"] ** 2)


def heywood_gross_factor(p):
    """Heywood's stress concentration of a central hole of diameter d in a strip of width W under
    tension, on the gross stress: (2 + (1 - d / W)^3) / (1 - d / W)."""
    q = 1 - p["d"] / p["W"]
    return (2 + q ** 3) / q


def timoshenko_cantilever(p):
    """F L^3 / (3 E I) + F L / (kappa G A), I = b h^3 / 12, kappa = 5/6 (m)."""
    inertia = p["b"] * p["h"] ** 3 / 12
    g = p["E"] / (2 * (1 + p["nu"]))
    return p["F"] * p["L"] ** 3 / (3 * p["E"] * inertia) + p["F"] * p["L"] / (5 / 6 * g * p["b"] * p["h"])


def timoshenko_bimetal_curvature(p):
    """Timoshenko's bimetal strip of layer thicknesses t1, t2 (m = t1 / t2) and moduli E1, E2
    (n = E1 / E2), total thickness h: 6 (a2 - a1) dT (1 + m)^2 / (h (3 (1 + m)^2 + (1 + m n)
    (m^2 + 1 / (m n)))) (1/m)."""
    m = p["t1"] / p["t2"]
    n = p["E1"] / p["E2"]
    h = p["t1"] + p["t2"]
    return (6 * (p["a2"] - p["a1"]) * p["dT"] * (1 + m) ** 2
            / (h * (3 * (1 + m) ** 2 + (1 + m * n) * (m * m + 1 / (m * n)))))


def slab_end_displacement(p):
    """A slab held normal on its lateral faces and at z = 0, free at z = L, with a temperature that varies
    in z: sigma_zz = 0 and epsilon_xx = epsilon_yy = 0 give epsilon_zz = alpha (1 + nu) / (1 - nu)
    (T - T_ref), so the free face moves alpha (1 + nu) / (1 - nu) Q / (rho_c A), Q the heat taken in
    since T_ref (J), A the face area (m)."""
    return p["alpha"] * (1 + p["nu"]) / (1 - p["nu"]) * p["Q"] / (p["rho_c"] * p["A"])


def slab_lateral_stress(p):
    """Its lateral stress -E alpha (T - T_ref) / (1 - nu) (Pa)."""
    return -p["E"] * p["alpha"] * p["dT"] / (1 - p["nu"])


FUNCTIONS = {f.__name__: f for f in (
    bar_extension, bar_field, bar_stress, patch_field, patch_stress, patch_traction_force, free_thermal_field,
    clamped_thermal_field, clamped_thermal_stress, thermal_overlap, lame_radial_displacement, lame_hoop_stress,
    heywood_gross_factor, timoshenko_cantilever, timoshenko_bimetal_curvature, slab_end_displacement,
    slab_lateral_stress)}


def evaluate(name, params):
    return FUNCTIONS[name](params)


