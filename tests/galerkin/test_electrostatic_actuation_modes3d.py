# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Natural frequencies of electrostatically actuated 3D solids (galerkin.electrostatic_actuation3d): the registered gates T6, T7,
T9 to T12 and T18 to T20.

Registered before the implementation; numbers are in docs/packages/galerkin/electrostatic_actuation3d.md."""
import numpy as np
import pytest
from electrostatic_actuation3d_cases import boxes, column, mirrored, narrow_beam, plane_strain_beam, slice_of_beam, stub
from scipy.constants import epsilon_0
from scipy.linalg import eigh
from scipy.optimize import brentq

import galerkin._actuation_vibration3d as vibration
import galerkin.electrostatic_actuation3d as actuation
from galerkin import Mesh3D, QuadraticMesh3D
from galerkin.electrostatic_actuation import ActuationConvergenceError, PullInError, solve_electrostatic_actuation_modes_2d
from galerkin.electrostatic_actuation3d import solve_electrostatic_actuation_modes_3d as solve
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d

E, NU, RHO = 1e11, 0.3, 2500.0


def solid_alone(mesh):
    linear = mesh.linear_mesh
    X, tets = np.asarray(linear.nodes), linear.tets[np.asarray(linear.regions) == 0]
    used, new = np.unique(tets, return_inverse=True)
    plain = Mesh3D(X[used], new.reshape(-1, 4))
    faces = plain.outward_boundary_faces()
    p = plain.nodes[faces]
    low, high = plain.nodes.min(axis=0), plain.nodes.max(axis=0)
    small = 1e-9*np.ptp(plain.nodes)
    tags = {f"{'xyz'[k]}{i}": faces[np.all(np.abs(p[..., k] - v[k]) < small, axis=1)] for k in range(3) for i, v in enumerate((low, high))}
    return QuadraticMesh3D(Mesh3D(plain.nodes, plain.tets, tagged_faces=tags))


# --------------------------------------------------------------------------- T6

@pytest.mark.parametrize("stress", [0.0, 3e8, -1e8])
def test_t6_without_a_voltage_it_is_the_prestressed_solid(stress):
    mesh, conditions = slice_of_beam(6, 1, length=20.0)
    r = solve(mesh, youngs_modulus=E, poisson_ratio=NU, mass_density=RHO, initial_stress=np.diag([stress, 0, 0]),
              electric_potential=0.0, mode_count=4, **conditions)
    alone = solid_alone(mesh)
    held = lambda tag, k: {(int(n), c): 0.0 for n in np.unique(alone.tagged_faces[tag]) for c in k}
    supports = {**held("x0", (0, 1, 2)), **held("x1", (0,)), **held("y0", (1,)), **held("y1", (1,))}
    load = {} if not stress else dict(traction={"x1": (stress, 0, 0)}, prestress_displacement={
        **held("x0", (0,)), **held("y0", (1,)), **held("z0", (2,))})
    other = solve_prestressed_modes_3d(alone, youngs_modulus=E, poisson_ratio=NU, mass_density=RHO, prescribed_displacement=supports,
                                       mode_count=4, **load)
    print("T6", r.unbiased_frequency/other.frequency - 1)
    assert r.unbiased_frequency == pytest.approx(other.frequency, rel=1e-8)
    assert r.frequency[0] == pytest.approx(r.unbiased_frequency, rel=1e-10)


# --------------------------------------------------------------------------- T7, T9

def beam_frequency(stress, L=25e-6, b=0.25e-6, h=0.5e-6, modulus=169e9, density=2329.0):
    """The lowest frequency of a clamped beam under an axial stress (Hz): Euler-Bernoulli, both characteristic roots."""
    D, area = modulus*b*h**3/12, b*h
    N, m = stress*area/D*L**2, density*area*L**4/D

    def determinant(w):
        root = np.sqrt(N*N/4 + m*w*w)
        p, q = np.sqrt(root + N/2), np.sqrt(root - N/2)
        return 2*p*q*(1 - np.cosh(p)*np.cos(q)) + (p*p - q*q)*np.sinh(p)*np.sin(q)
    ws = np.linspace(1, 60, 400)/np.sqrt(m)
    signs = [determinant(w) for w in ws]
    k = next(i for i in range(len(ws) - 1) if signs[i]*signs[i + 1] < 0)
    return brentq(determinant, ws[k], ws[k + 1], xtol=1e-6)/(2*np.pi)


#: Batra, Porfiri, Spinello, J. Sound Vib. 309 (2008) 600-612, tables 4 to 6: Hz without a voltage
PUBLISHED = {100e6: 8.3e6, 0.0: 7.0e6, -100e6: 5.3e6}


@pytest.mark.slow
@pytest.mark.parametrize("stress", list(PUBLISHED))
def test_t7_t9_the_narrow_beam_without_a_voltage(stress):
    equation = beam_frequency(stress)
    assert equation == pytest.approx({100e6: 8.382e6, 0.0: 7.005e6, -100e6: 5.235e6}[stress], rel=2e-4)
    mesh, conditions = narrow_beam(1, stress)
    found = solve(mesh, mass_density=2329.0, electric_potential=0.0, **conditions).unbiased_frequency[0]
    print("T7", stress, found, found/equation - 1, "T9", found/PUBLISHED[stress] - 1)
    assert abs(found/equation - 1) <= (0.02 if stress < 0 else 0.01)
    assert abs(found/PUBLISHED[stress] - 1) <= 0.03


# --------------------------------------------------------------------------- T10, T19

def curve_of(mesh, conditions, stress=None):
    keywords = {"youngs_modulus": E, "poisson_ratio": NU, "relative_permittivity": 1.0, "solid_region": "solid", "gap_region": "gap",
                "initial_stress": stress, **conditions}
    trace = actuation._curve(mesh, keywords)
    return trace, vibration.Vibration(trace.curve)


def dense(problem, state):
    m = problem.model
    operator = m.coupled(m.solid_stiffness(state.u), state.beta, m.solve_gap(state.u))
    K = np.stack([operator @ c for c in np.eye(len(m.free))], axis=1)
    return eigh(0.5*(K + K.T), problem.mass.toarray(), eigvals_only=True)


def test_t10_t19_the_lowest_frequency_reaches_zero_at_the_maximum():
    mesh, conditions = slice_of_beam(6, 1, length=20.0)
    trace, problem = curve_of(mesh, conditions, np.diag([1e8, 0, 0]))
    trace.follow(stop_travel=0.6)
    curve, top = trace.curve, trace.states[trace.pull_in]
    problem.lowest = problem.modes(curve.complete(trace.states[0]), 1)[0][0]
    squares = [problem.modes(curve.complete(trace.states[k]), 1)[0][0]/problem.lowest for k in range(trace.pull_in + 1)]
    print("T10", squares[-1], top.values[0])
    assert abs(squares[-1]) <= 1e-3 and np.all(np.diff(squares) < 0)
    near = trace.states[trace.pull_in - 1]
    values, vectors, _ = problem.modes(near, 6)
    assert values == pytest.approx(dense(problem, near)[:6], rel=1e-8)
    assert vectors.T @ (problem.mass @ vectors) == pytest.approx(np.eye(6), abs=1e-9)


def test_t19_a_repeated_frequency_is_found_twice():
    """Two equal beams side by side: every frequency comes twice. The field between them and the walls parts the two."""
    mesh = boxes([0, 2.5, 5, 7.5, 10], [0, 1, 2, 3, 4, 5], [0, 1, 2, 3], lambda x, y, z: (y % 2 > 1) & (abs(z - 1.5) < 0.5),
                 {"clamp": [(0, 0), (0, 10)], "ground": [(2, 0)]})
    conditions = dict(ground="ground", sliding_boundary=(), prescribed_displacement={"clamp": (0, 0, 0)})
    trace, problem = curve_of(mesh, conditions)
    exact = dense(problem, trace.states[0])
    values = problem.modes(trace.states[0], 5)[0]
    assert exact[1] == pytest.approx(exact[0], rel=1e-9) and values == pytest.approx(exact[:5], rel=1e-8)
    r = solve(mesh, youngs_modulus=E, poisson_ratio=NU, mass_density=RHO, electric_potential=5e8, mode_count=2, **conditions)
    assert r.unbiased_frequency[1] == pytest.approx(r.unbiased_frequency[0], rel=1e-8) and r.frequency[0, 1] > (1 + 1e-6)*r.frequency[0, 0]


def test_t19_a_mode_the_iteration_misses_is_noticed(monkeypatch):
    mesh, conditions = slice_of_beam(6, 1, length=20.0)
    trace, problem = curve_of(mesh, conditions)
    right, calls, iterate = problem.modes(trace.states[0], 2)[0], [], vibration.eigsh

    def without_the_lowest(*args, **kwargs):
        calls.append(kwargs["k"])
        if len(calls) > 1:
            return iterate(*args, **kwargs)
        values, vectors = iterate(*args, **{**kwargs, "k": kwargs["k"] + 1})
        keep = np.argsort(values)[1:]
        return values[keep], vectors[:, keep]
    monkeypatch.setattr(vibration, "eigsh", without_the_lowest)
    assert problem.modes(trace.states[0], 2)[0] == pytest.approx(right, rel=1e-9) and len(calls) == 2


# --------------------------------------------------------------------------- T18, T20

def test_t18_a_slice_is_the_plane_strain_engine():
    plane, held, top = plane_strain_beam()
    two = solve_electrostatic_actuation_modes_2d(plane, mass_density=RHO, electric_potential=[0.5*top, 0.9*top], **held)
    exact = two.frequency[:, 0]/two.unbiased_frequency[0]
    errors = []
    for n, m in ((4, 1), (8, 2), (16, 3)):
        mesh, conditions = slice_of_beam(n, m, length=20.0)
        r = solve(mesh, mass_density=RHO, electric_potential=[0.5*top, 0.9*top], youngs_modulus=E, poisson_ratio=NU,
                  arc_step=0.1, **conditions)
        errors.append(np.abs(r.frequency[:, 0]/r.unbiased_frequency[0]/exact - 1))
    print("T18", errors)
    assert np.all(errors[2] < errors[1]) and np.all(errors[1] < errors[0]) and np.max(errors[2]) <= 5e-3


def test_t20_column_softened_by_a_uniform_field():
    """A rod held at the top with the field's negative spring at its end: k cot(k H) = spring/modulus, both exact at the stretch F."""
    H, G, stress = 1e-3, 1e-6, 2e7
    mesh, conditions = column(H, G, 2e-4, (1, 1, 1, 20))
    r = solve(mesh, youngs_modulus=E, poisson_ratio=NU, mass_density=RHO, initial_stress=np.diag([0, 0, stress]), electric_potential=1900.0,
              **conditions)
    M = E*(1 - NU)/((1 + NU)*(1 - 2*NU))
    end = -r.static.displacement[0, np.argmin(np.linalg.norm(mesh.nodes, axis=1)), 2]
    F = 1 + end/H
    modulus, spring = M*(3*F*F - 1)/2 + stress, epsilon_0*1900.0**2/(G - end)**3
    k = brentq(lambda x: x*np.cos(x) - spring*H/modulus*np.sin(x), 1e-6, np.pi/2)/H
    exact = k*np.sqrt(modulus/RHO)/(2*np.pi)
    print("T20", (r.frequency[0, 0]/exact)**2 - 1, spring*H/modulus)
    assert spring*H/modulus > 0.1 and (r.frequency[0, 0]/exact)**2 == pytest.approx(1, abs=1e-7)


# --------------------------------------------------------------------------- T11, T12

def test_t11_units_a_plane_of_symmetry_and_what_the_result_holds():
    found = []
    for scale in (1.0, 1e-9):
        mesh, conditions = stub(1, scale)
        found.append(solve(mesh, mass_density=RHO, electric_potential=5e8*scale, mode_count=2, **conditions))
    assert found[1].frequency*1e-9 == pytest.approx(found[0].frequency, rel=1e-9)
    r = found[0]
    assert r.frequency.shape == (1, 2) and r.mass_normalized_displacement.shape == (1, 2, mesh.num_nodes, 3)
    assert r.frequency[0, 0] < r.unbiased_frequency[0] and "not judged" in r.static.ripples_note and "tilting" in r.static.symmetry_note
    solid = np.unique(mesh.tets[np.asarray(mesh.linear_mesh.regions) == 0])
    assert not np.any(np.delete(r.mass_normalized_displacement, solid, axis=2)) and np.max(r.relative_residual) <= vibration.RESIDUAL
    size = [np.max(np.abs(r.mass_normalized_displacement), axis=(2, 3)) for r in found]
    assert size[1]*1e-9**1.5 == pytest.approx(size[0], rel=1e-6)
    mesh, conditions = stub(1)
    both = {**conditions, "sliding_boundary": ("middle",),
            "prescribed_displacement": {k: v for k, v in conditions["prescribed_displacement"].items() if k != "centre"}}
    whole = solve(mirrored(mesh, 1, 0.0), mass_density=RHO, electric_potential=5e8, mode_count=4, **both)
    for f in found[0].frequency[0]:                                     # the whole has these and those the plane forbids
        assert np.min(np.abs(whole.frequency[0]/f - 1)) <= 1e-6


def test_t12_what_is_refused(monkeypatch):
    mesh, conditions = column(1e-3, 1e-6, 2e-4)
    given = dict(youngs_modulus=E, poisson_ratio=NU, mass_density=RHO, **conditions)
    with pytest.raises(ValueError, match="fixed charge .open circuit."):
        solve(mesh, electric_potential=1.0, electrical_condition="fixed_charge", **given)
    with pytest.raises(PullInError, match="no equilibrium exists"):
        solve(mesh, electric_potential=1e5, **given)
    for change in (dict(mass_density=0.0), dict(mass_density="2500"), dict(mode_count=0), dict(mode_count=10**6)):
        with pytest.raises((TypeError, ValueError)):
            solve(mesh, electric_potential=0.0, **{**given, **change})
    mesh, conditions = stub(1)
    monkeypatch.setattr(vibration, "INNER_MAX", 0)
    with pytest.raises(ActuationConvergenceError, match="no frequencies at 0 V") as stopped:
        solve(mesh, mass_density=RHO, electric_potential=1e8, **conditions)
    assert stopped.value.path.electric_potential == pytest.approx([1e8])
