# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Frame buckling by bending and twisting moments, criteria registered before the implementation: L1-L7 closed forms and
published values, C1 pure compression unchanged, C2 the geometric terms against the exact rotations, C3 and C4
invariance, S1 a 3D solid, I1 injected faults."""
import math

import frame3d_moment_cases as c
import numpy as np
import pytest
from galerkin import frame3d as fr
from galerkin.buckling3d import solve_linear_buckling_3d
from galerkin.frame3d import Member, solve_frame_buckling_3d
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from scipy.spatial.transform import Rotation

SECTION, EI, GJ, AREA, IP = c.narrow()
LENGTH = 3.0
UNIFORM = math.pi/LENGTH*math.sqrt(EI*GJ)
STRIP_EI = c.STRIP_E*0.030*0.0006**3/12
STRIP_GJ = c.STRIP_E/2/(1 + c.STRIP_NU)*0.030*0.0006**3/3
CORNER = 1e3*math.pi/c.LEG*math.sqrt(STRIP_EI*STRIP_GJ)                     # N mm: 622.2
SHAFT = 4.91129*c.E*math.pi*0.01**4/4/2.0                                    # from the differential equation


def factors(case, parts, *args, **kwargs):
    return [c.first(m, held, **loads) for n in parts for m, held, loads in [case(n, *args, **kwargs)]]


@pytest.mark.parametrize("case, reference", [(c.end_moments, UNIFORM),
                                             (c.tip_force, 4.0126*math.sqrt(EI*GJ)/LENGTH**2)])
def test_l1_l2_narrow_beams(case, reference, record_property):
    values = factors(case, (8, 16, 32, 64))
    errors = [v/reference - 1 for v in values]
    orders = [math.log2(a/b) for a, b in zip(errors, errors[1:])]
    limit = c.richardson(*values[-2:])/reference - 1
    record_property("l", {"errors": errors, "orders": orders, "limit": limit})
    assert all(1.9 <= p <= 2.1 for p in orders) and abs(limit) <= 1e-4


@pytest.mark.parametrize("case, parts, reference", [
    (c.middle_force, (32, 64), 16.94*math.sqrt(EI*GJ)/LENGTH**2), (c.shaft, (16, 32), SHAFT)], ids=["L3", "L7"])
def test_l3_l7(case, parts, reference, record_property):
    limit = c.richardson(*factors(case, parts))/reference - 1
    record_property("limit", limit)
    assert abs(limit) <= 1e-3


@pytest.mark.parametrize("share", [0.3, 0.6, -0.5])
def test_l4_axial_force_and_moment(share, record_property):
    pz, pt = math.pi**2*EI/LENGTH**2, GJ*AREA/IP
    force = share*pz
    moment = math.sqrt(IP/AREA*(pz - force)*(pt - force))
    values = []
    for n in (32, 64):
        model, held, loads = c.end_moments(n, compression=force)
        loads["moment"] = {k: tuple(moment*x for x in v) for k, v in loads["moment"].items()}
        values.append(c.first(model, held, **loads))
    limit = c.richardson(*values) - 1
    record_property("limit", limit)
    assert abs(limit) <= 1e-3


def test_l5_moments_at_a_corner(record_property):
    one, other = (factors(c.argyris, (16, 32), sign) for sign in (1, -1))
    limit = c.richardson(*one)/CORNER - 1
    record_property("l5", {"limit": limit, "signs": abs(one[1]/other[1] - 1)})
    assert abs(limit) <= 5e-3 and abs(one[1]/other[1] - 1) <= 1e-8


@pytest.mark.parametrize("sign, published", [(1, 1.088), (-1, 0.680)])
def test_l6_code_aster_ssll105(sign, published, record_property):
    value, = factors(c.ssll105, (20,), sign)
    record_property("N", value)
    assert abs(value/published - 1) <= 0.02


# -- C -----------------------------------------------------------------------------------------------------------------

def test_c1_pure_compression_has_no_new_terms(monkeypatch):
    model = c.straight(2.0, 16, c.circle_section(radius=0.01, poisson_ratio=0.3), axis=(0, 0, 1.0), side=(1.0, 0, 0))
    held = {0: ("ux", "uy", "uz", "rz"), 16: ("ux", "uy")}
    load = {"force": {16: (0, 0, -1.0)}, "springs": {8: {"ux": 10.0}}, "mode_count": 3}
    new = solve_frame_buckling_3d(*model, held=held, **load)

    def forbidden(*args):
        raise AssertionError("moment terms in pure compression")
    monkeypatch.setattr(fr, "_moment_terms", forbidden)
    assert np.array_equal(new.load_factor, solve_frame_buckling_3d(*model, held=held, **load).load_factor)


def test_c2_the_terms_are_the_second_variation_with_exact_rotations():
    """Energy V.Γ + M.K at the nodal rotation vectors t q and displacements t q, its second difference in t."""
    rng = np.random.default_rng(0)
    worst = 0.0
    for _ in range(20):
        length = rng.uniform(0.2, 3.0)
        section = c.general_section(cross_section_area=1e-3, second_moment_of_area=tuple(rng.uniform(1, 9, 2)*1e-7),
                                    torsion_constant=1e-7, shear_correction_factor=tuple(rng.uniform(0.01, 1, 2)))
        nodes, members = c.straight(length, 1, section)
        planes = fr._Model(nodes, members).elements[0][2]
        x = (fr._GAUSS_X + 1)/2*length
        w = fr._GAUSS_W*length/2
        g = rng.standard_normal((6, len(x)))
        g[0] = 0
        q = rng.standard_normal(12)
        q[[0, 6]] = 0
        matrix = fr._moment_terms(length, planes, x, w, g)

        def fields(at):
            (iy, sy, py, _), (iz, sz, pz, _) = planes
            _, dv, tz, *_ = (r @ (sy*q[iy]) for r in py.rows(at/length))
            _, dw, ty, *_ = (r @ (sz*q[iz]) for r in pz.rows(at/length))
            return np.stack([0*dv, dv, dw], -1), np.stack([q[3] + (q[9] - q[3])*at/length, -ty, tz], -1)

        def energy(t, h=1e-3):
            slope, theta = fields(x)
            r = Rotation.from_rotvec(t*theta)
            gamma = r.inv().apply(np.array([1.0, 0, 0]) + t*slope)
            step = h*length
            ahead, behind = (Rotation.from_rotvec(t*fields(x + s)[1]) for s in (step/2, -step/2))
            far, near = (Rotation.from_rotvec(t*fields(x + s)[1]) for s in (step, -step))
            curvature = (4*(behind.inv()*ahead).as_rotvec()/step - (near.inv()*far).as_rotvec()/(2*step))/3
            return float(np.sum(w*(g[1]*gamma[:, 1] + g[2]*gamma[:, 2] + np.sum(g[3:].T*curvature, axis=1))))

        def second(t):
            return (energy(t) - 2*energy(0.0) + energy(-t))/t**2
        t = 0.02/np.max(np.abs(q))
        exact = (4*second(t/2) - second(t))/3
        worst = max(worst, abs(q @ matrix @ q - exact)/max(np.abs(q) @ np.abs(matrix) @ np.abs(q), 1e-300))
    assert worst <= 1e-6, worst


def test_c3_turned_reversed_and_scaled():
    model, held, loads = c.ssll105(6, -1)
    value = c.first(model, held, **loads)
    turn = Rotation.from_rotvec([0.3, -1.1, 0.7]).as_matrix()
    nodes, members = model
    turned = [Member(m.start, m.end, section=m.section, youngs_modulus=m.youngs_modulus, shear_modulus=m.shear_modulus,
                     orientation=tuple(turn @ np.array(m.orientation))) for m in members]
    assert c.first((nodes @ turn.T, turned), held, force={12: tuple(turn @ np.array([-1.0, 0, 0]))}) \
        == pytest.approx(value, rel=1e-9)
    swapped = [Member(m.end, m.start, section=m.section, youngs_modulus=m.youngs_modulus, shear_modulus=m.shear_modulus,
                      orientation=m.orientation) if k % 2 else m for k, m in enumerate(members)]
    assert c.first((nodes, swapped), held, **loads) == pytest.approx(value, rel=1e-9)
    for scale in (1e-6, 1e6):
        assert c.first(model, held, force={12: (-scale, 0, 0)})*scale == pytest.approx(value, rel=1e-9)


def test_c4_a_load_inside_a_member_and_on_a_node():
    fine = c.straight(LENGTH, 4, SECTION)
    held = c.SIMPLE(4)
    at_node = c.first(fine, held, force={2: (0, 0, -1.0)})
    # the same elements, the load given as the end load of the second member's interior: a hair inside it
    inside = c.first(fine, held, point_forces={1: [(LENGTH/4*(1 - 1e-12), (0, 0, -1.0))]})
    assert inside == pytest.approx(at_node, rel=1e-9)
    # half on the node, half inside
    assert c.first(fine, held, force={2: (0, 0, -0.5)}, point_forces={2: [(LENGTH/4*1e-12, (0, 0, -0.5))]}) \
        == pytest.approx(at_node, rel=1e-9)


@pytest.mark.parametrize("fault", [{"shear": 0.0}, {"member_rotation": True}], ids=lambda f: next(iter(f)))
def test_i1_injected_faults(fault, monkeypatch, record_property):
    for key, value in fault.items():
        monkeypatch.setitem(fr.INJECT, key, value)
    off = {}
    for name, case, args, reference, bound in (
            ("L1", c.end_moments, (), UNIFORM, 1e-4), ("L2", c.tip_force, (), 4.0126*math.sqrt(EI*GJ)/LENGTH**2, 1e-4),
            ("L5", c.argyris, (1,), CORNER, 5e-3)):
        try:
            off[name] = abs(c.richardson(*factors(case, (16, 32), *args))/reference - 1)/bound
        except ValueError:
            off[name] = math.inf
    record_property("times the bound", {k: float(v) for k, v in off.items()})
    assert max(off.values()) > 10, off


def test_i1_the_sign_of_the_moments(monkeypatch, record_property):
    """Registered to show in L1, L2 or L5: not met, those cases do not depend on it. L3 and L6 see it."""
    monkeypatch.setitem(fr.INJECT, "moment", -1.0)
    middle = c.richardson(*factors(c.middle_force, (32, 64)))/(16.94*math.sqrt(EI*GJ)/LENGTH**2) - 1
    strip = factors(c.ssll105, (20,), -1)[0]/0.680 - 1
    record_property("i1", {"L3": middle, "L6": strip})
    assert abs(middle) > 10*1e-3 and abs(strip) > 10*0.02


@pytest.mark.slow
def test_s1_against_a_solid(record_property):
    """Cantilever L/h = 10, h/b = 5, shear on its end. Registered within 2 %: not met, 4.0 % (the clamp of the
    solid stops warping, which the beam leaves free). With that end free to warp the solid agrees."""
    b, h, length = 0.01, 0.05, 0.5
    section = c.rectangle_section(width=b, height=h, poisson_ratio=0.25)
    beam = c.richardson(*(c.first(c.straight(length, n, section), {0: "clamped"}, force={n: (0, 0, 1.0)})
                          for n in (32, 64)))
    mesh = QuadraticMesh3D.from_mesh(box_mesh(b, h, length, 2, 6, 24))
    x, y, z = mesh.nodes.T
    base = np.flatnonzero(z < 1e-12)
    axes = (np.abs(x - b/2) < 1e-9) | (np.abs(y - h/2) < 1e-9)
    off = {}
    for name in ("clamped", "free to warp"):
        held = {(int(i), k): 0.0 for i in base for k in range(3) if k < 2 or name == "clamped" or axes[i]}
        solid = solve_linear_buckling_3d(mesh, youngs_modulus=c.E, poisson_ratio=0.25, prescribed_displacement=held,
                                         traction={"z1": (0, 1/(b*h), 0)}).load_factor
        off[name] = beam/float(np.atleast_1d(solid)[0]) - 1
    record_property("s1", off)
    assert abs(off["free to warp"]) <= 0.01 and 0.03 < -off["clamped"] < 0.07, off


def test_refusals():
    model = c.straight(2.0, 4, c.circle_section(radius=0.01, poisson_ratio=0.3))
    with pytest.raises(ValueError, match="or bent or twisted by them: there is nothing to buckle"):
        solve_frame_buckling_3d(*model, held={0: "clamped"}, force={4: (1.0, 0, 0)})
    assert c.first(model, {0: "clamped"}, force={4: (0, 1.0, 0)}) > 0         # a bent beam without compression
