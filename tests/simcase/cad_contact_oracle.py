# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed forms of the CAD contact corpus (cad_contact_cases.json), contract version 17 section 11. Scalar
arithmetic only (the math module): no array library and so no BLAS kernel enters a reference.

SI units: Pa, m, N."""


def oedometric_modulus(young, poisson):
    """E (1 - nu) / ((1 + nu)(1 - 2 nu)): the stress over the strain of a solid held against lateral strain."""
    return young * (1 - poisson) / ((1 + poisson) * (1 - 2 * poisson))


def stack_under_pressure(layers, pressure):
    """Blocks stacked along z, sides held by symmetry, the bottom held, ``pressure`` on the top: a uniform
    sigma_zz = -pressure and uniaxial strain in every layer, so the contact pressure is ``pressure`` everywhere.
    ``layers``: [(thickness m, E, nu), ...] from the bottom. Returns the vertical displacement at the top of each
    layer (m, negative)."""
    out, z = [], 0.0
    for thickness, young, poisson in layers:
        z -= pressure * thickness / oedometric_modulus(young, poisson)
        out.append(z)
    return out


def stack_under_displacement(layers, top_displacement):
    """As ``stack_under_pressure`` with the top moved by ``top_displacement`` (m, negative down) instead: the
    pressure it takes, pressure = -top_displacement / sum(H / E_oed), and the displacement at each layer's top."""
    compliance = sum(t / oedometric_modulus(e, nu) for t, e, nu in layers)
    pressure = -top_displacement / compliance
    return pressure, stack_under_pressure(layers, pressure)


def sliding_cantilevers(length, width, thickness, young, force):
    """Two equal cantilevers of ``width`` x ``thickness`` stacked without friction, both clamped at x = 0, ``force``
    at the top one's tip. Euler-Bernoulli: both take the same curvature, so each carries half the moment and the
    contact passes a force of force / 2 at the tip. Returns {tip_m: F L^3 / (6 E I), slip_m: F L^2 t / (4 E I) (the
    relative sliding of the two faces at the free end, t times the slope there), contact_force_n: F / 2,
    bonded_tip_m: F L^3 / (24 E I), the same beams bonded (I of the pair 8 I)}, I = w t^3 / 12 of one beam."""
    inertia = width * thickness ** 3 / 12
    ei = young * inertia
    return {"tip_m": force * length ** 3 / (6 * ei), "slip_m": force * length ** 2 * thickness / (4 * ei),
            "contact_force_n": force / 2, "bonded_tip_m": force * length ** 3 / (24 * ei)}


def compound_cylinder(inner_radius, outer_radius, inner, outer, pressure):
    """Lame's compound cylinder in plane strain: a solid cylinder (``inner`` = (E, nu), radius a) inside a tube
    (``outer``, a to b), touching at r = a, a ``pressure`` on r = b. The solid under its contact pressure q is in
    uniform plane strain (u = -q r / (2 (lambda + mu))), the tube is u = A r + C / r with sigma_rr = 2 (lambda + mu) A
    - 2 mu C / r^2, and q makes the two radial displacements at a equal. Returns {contact_pa: q, u_inner_m: u(a),
    u_outer_m: u(b)} (radial, negative inward)."""
    a, b = inner_radius, outer_radius

    def lame(young, poisson):
        return young * poisson / ((1 + poisson) * (1 - 2 * poisson)), young / (2 * (1 + poisson))
    l1, m1 = lame(*inner)
    l2, m2 = lame(*outer)
    # tube: sigma_rr(a) = -q and sigma_rr(b) = -p. Their difference gives C = (q - p) / (2 m2 (1/a^2 - 1/b^2)), then
    # A = (-p + 2 m2 C / b^2) / (2 (l2 + m2)); both are linear in q: C = c0 + c1 q, A = a0 + a1 q
    k2, d = 2 * (l2 + m2), 1 / a ** 2 - 1 / b ** 2
    c1, c0 = 1 / (2 * m2 * d), -pressure / (2 * m2 * d)
    a1, a0 = 2 * m2 * c1 / b ** 2 / k2, (-pressure + 2 * m2 * c0 / b ** 2) / k2
    # compatibility at a: A a + C / a = -q a / (2 (l1 + m1))
    s = 1 / (2 * (l1 + m1))
    q = -(a0 * a + c0 / a) / (a1 * a + c1 / a + s * a)
    big_a, big_c = a0 + a1 * q, c0 + c1 * q
    return {"contact_pa": q, "u_inner_m": big_a * a + big_c / a, "u_outer_m": big_a * b + big_c / b}


def tipping_resultant(force, eccentricity, half_width):
    """A block pressed on a flat support by a vertical ``force`` at ``eccentricity`` from the middle of its base
    (half-width ``half_width``), nothing else vertical on it and no friction: the contact's total force is ``force``
    and its centre is at ``eccentricity`` (statics); it exists only for |e| < a. Returns (total, centre) or None when
    no equilibrium exists. Part of the base lifts when |e| > a / 3 on a rigid block over an elastic support (the
    kern of a rectangle); on two elastic blocks that bound is only indicative."""
    if abs(eccentricity) >= half_width:
        return None
    return force, eccentricity
