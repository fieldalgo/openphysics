# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D transient eddy currents (galerkin.transient_eddy_current3d): the registered gates G1-G15.

Gates and predictions were registered before the code, set at two to five times the values of a probe that stepped
the time-harmonic engine's matrices on the unchanged base (G9, G10, G11 and the injection I6 were not probed).
Fine meshes are marked slow; the recorded values are in docs/packages/galerkin/transient_eddy_current_3d.md.
"""
import hashlib

import numpy as np
import pytest
from galerkin.eddy_current3d import (
    Conductor,
    StrandedCoil,
    region_conductivity,
    solve_eddy_current_3d,
)
from galerkin.transient_eddy_current3d import solve_transient_eddy_current_3d
from magnetostatics3d_cases import (
    BOX_WALLS,
    TRANSFORMER,
    gmsh_command,
    region_faces,
    toroid_field,
    toroid_mesh,
    transformer_mesh,
    transformer_mutual_per_length,
    transformer_winding_field,
)
from scipy.constants import mu_0
from transient_eddy_current3d_cases import (
    SIGMA,
    SPHERE,
    energy_residual,
    moment_z,
    orders,
    slab_errors,
    slab_mesh,
    slab_mid_bz,
    slab_wall,
    sphere_initial_moment,
    sphere_loss,
    sphere_mesh,
    sphere_moment,
    sphere_tau,
    sphere_wall,
    wire_case,
    wire_step_current,
    wire_tau,
)

needs_gmsh = pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")
SLAB_TAU = mu_0 * SIGMA * 0.01 ** 2


def at_grid(t, values):
    def f(s):
        return float(values[int(np.argmin(np.abs(t - s)))])
    return f


# ------------------------------------------------------------------------------------------------------ slab

def _slab(nx, steps, scheme="bdf2", **kw):
    mesh, h = slab_mesh(nx)
    t = np.linspace(0, 0.2 * SLAB_TAU, steps + 1)
    r = solve_transient_eddy_current_3d(mesh, time=t, electrical_conductivity=SIGMA,
                                        flux_walls=["x0", "x1", "y0", "y1"], wall_vector_potential=slab_wall(),
                                        time_integration=scheme, **kw)
    return r, h


@pytest.fixture(scope="module")
def slab_errs():
    out = {}
    for nx in (32, 64):
        r, h = _slab(nx, 400)
        out[nx] = slab_errors(r, 400, h)
        if nx == 64:
            out["loss_early"] = (slab_errors(r, 100, h)[2], slab_errors(r, 200, h)[2])
    return out


def test_g1_slab_edge_dofs_and_flux_density(slab_errs, record_property):
    """G1, G1b: edge dofs against the interpolant of the Fourier series; B in L2 (n_x = 32, 64)."""
    e32, e64 = slab_errs[32], slab_errs[64]
    record_property("a_edge", [e32[0], e64[0]])
    record_property("b_l2", [e32[1], e64[1]])
    assert e32[0] <= 4e-4                                     # record 1.37e-4
    assert orders([e32[0], e64[0]])[0] >= 1.8                 # record 1.98
    assert e64[1] <= 5e-3                                     # record 2.18e-3
    assert orders([e32[1], e64[1]])[0] >= 0.9                 # record 1.00


def test_g2_slab_loss(slab_errs, record_property):
    e32, e64 = slab_errs[32], slab_errs[64]
    record_property("loss", [e32[2], e64[2], *slab_errs["loss_early"]])
    assert abs(e64[2]) <= 1e-3
    assert max(abs(x) for x in slab_errs["loss_early"]) <= 2e-3
    assert orders([e32[2], e64[2]])[0] >= 1.8


@pytest.mark.slow
def test_g1_g2_slab_finest_orders(slab_errs, record_property):
    r, h = _slab(128, 400)
    e128 = slab_errors(r, 400, h)
    record_property("e128", list(e128))
    assert orders([slab_errs[64][0], e128[0]])[0] >= 1.8
    assert orders([slab_errs[64][1], e128[1]])[0] >= 0.9
    assert orders([slab_errs[64][2], e128[2]])[0] >= 1.8


@pytest.mark.parametrize("scheme,bound", [("bdf2", 1.8), ("backward_euler", 0.9)])
def test_g3_time_orders(scheme, bound, record_property):
    vals = []
    for steps in (25, 50, 100, 200):
        r, h = _slab(64, steps, scheme)
        vals.append(slab_mid_bz(r, steps, h))
    d = np.abs(np.diff(vals))
    o = np.log2(d[:-1] / d[1:])
    record_property("orders", list(o))
    assert o[-1] >= bound


# ------------------------------------------------------------------------------------------------------ sphere

def _sphere(hin):
    mesh = sphere_mesh(hin)
    sig = np.where(mesh.regions == 0, SIGMA, 0.0)
    t = np.linspace(0, 0.2 * sphere_tau(), 201)
    r = solve_transient_eddy_current_3d(mesh, time=t, electrical_conductivity=sig, flux_walls=["box"],
                                        wall_vector_potential=sphere_wall())
    inside = mesh.regions == 0
    m0 = sphere_initial_moment()
    mm = [(moment_z(r.space, SIGMA, r.electric_field[k], inside) - sphere_moment(t[k])) / m0 for k in (50, 100, 200)]
    pl = [r.joule_power[k] / sphere_loss(t[k]) - 1 for k in (50, 100, 200)]
    return np.array(mm), np.array(pl)


@needs_gmsh
@pytest.mark.slow
def test_g4_sphere_in_a_stepped_field(record_property):
    """G4, G4b: dipole moment and loss against the modal series (exact exterior field on the box)."""
    m5, p5 = _sphere(0.02)
    m8, p8 = _sphere(0.0125)
    record_property("m_over_m0", [list(m5), list(m8)])
    record_property("loss", [list(p5), list(p8)])
    assert np.all(np.abs(m8) <= 1e-2)
    assert np.all(np.log(np.abs(m5) / np.abs(m8)) / np.log(1.6) >= 1.5)
    assert abs(p8[0]) <= 1e-2
    assert np.all(np.abs(p8[1:]) <= 1e-1) and np.all(np.abs(p8[1:]) < np.abs(p5[1:]))


# ------------------------------------------------------------------------------------------------------ sine

def _sine(per_period, periods=5, tree="bfs", **solve_kw):
    from refsol.eddy_current_3d import sphere_fields
    a, b0 = SPHERE["a"], SPHERE["b0"]
    w = 2 / (mu_0 * SIGMA * (a / 2) ** 2)
    kw = {"radius": a, "electrical_conductivity": SIGMA, "frequency": w / (2 * np.pi), "magnetic_flux_density": b0}
    mesh = sphere_mesh(0.02)
    sig = np.where(mesh.regions == 0, SIGMA, 0.0)

    def field(p):
        return np.conj(sphere_fields(p, **kw).magnetic_vector_potential)
    t = np.linspace(0, periods * 2 * np.pi / w, periods * per_period + 1)
    r = solve_transient_eddy_current_3d(mesh, time=t, electrical_conductivity=sig, flux_walls=["box"], tree=tree,
                                        wall_vector_potential=lambda p, s: (field(p) * np.exp(1j * w * s)).real,
                                        **solve_kw)
    return r, mesh, sig, field, w, t


def _sine_errors(per_period, **kw):
    r, mesh, sig, field, w, t = _sine(per_period, **kw)
    h = solve_eddy_current_3d(mesh, angular_frequency=w, electrical_conductivity=sig, flux_walls=["box"],
                              wall_vector_potential=field)
    inside = mesh.regions == 0
    eh = h.electric_field[:, 0]
    mref = moment_z(h.space, SIGMA, eh.real, inside) + 1j * moment_z(h.space, SIGMA, eh.imag, inside)
    last = np.arange(len(t) - 1 - per_period, len(t) - 1)
    ph = np.exp(-1j * w * t[last])
    ahat = 2 / per_period * (r.vector_potential[last].T @ ph)
    ref = h.vector_potential[:, 0]
    mhat = 2 / per_period * sum(moment_z(r.space, SIGMA, r.electric_field[k], inside) * ph[i]
                                for i, k in enumerate(last))
    return np.array([np.linalg.norm(ahat - ref) / np.linalg.norm(ref),
                     abs(np.mean(r.joule_power[last]) / h.dissipated_power[0] - 1), abs(mhat / mref - 1)])


@needs_gmsh
@pytest.mark.slow
def test_g5_sinusoidal_steady_state_reaches_the_harmonic_engine(record_property):
    e100, e200 = _sine_errors(100), _sine_errors(200)
    record_property("errors", [list(e100), list(e200)])
    assert e200[0] <= 1e-4 and e200[1] <= 2e-3 and e200[2] <= 1e-3
    assert np.all(e100 / e200 >= 3)


@needs_gmsh
def test_g12_tree_independence(record_property):
    rb = _sine(100, periods=1, tree="bfs")[0]
    rd = _sine(100, periods=1, tree="dfs")[0]
    dB = np.max(np.abs(rb.magnetic_flux_density - rd.magnetic_flux_density)) / np.max(np.abs(rb.magnetic_flux_density))
    dP = np.max(np.abs(rb.joule_power - rd.joule_power)) / np.max(np.abs(rb.joule_power))
    record_property("dB_dP", [float(dB), float(dP)])
    assert dB <= 1e-10 and dP <= 1e-10


# ------------------------------------------------------------------------------------------------------ wire

def _wire(skin, steps=400, tend=1.0, scheme="bdf2", current=None):
    mesh, term, length = wire_case(skin)
    sig = region_conductivity(mesh, {"wire": SIGMA})
    t = np.linspace(0, tend * wire_tau(), steps + 1)
    kw = {"time": t, "electrical_conductivity": sig, "flux_walls": ["z0", "z1", "side"],
              "conductors": [Conductor("wire", term)], "time_integration": scheme}
    if current is None:
        return solve_transient_eddy_current_3d(mesh, conductor_voltage={0: 1.0}, **kw), length, t, term
    return solve_transient_eddy_current_3d(mesh, conductor_current={0: at_grid(t, current)}, **kw), length, t, term


def _wire_errors(r, length, t):
    return [r.conductor_current[k, 0] / wire_step_current(t[k], length) - 1 for k in (20, 80, 400)]


@needs_gmsh
def test_g6_wire_voltage_step_coarse(record_property):
    r, length, t, _ = _wire(0.01 / 6)
    e = _wire_errors(r, length, t)
    record_property("rel", e)
    assert max(abs(x) for x in e) <= 2e-2                                   # record 5.6e-3
    assert abs(wire_step_current(t[20], length, M=24) / wire_step_current(t[20], length) - 1) <= 1e-9
    assert abs(energy_residual(r)) <= 1e-2                                  # G10


@needs_gmsh
@pytest.mark.slow
def test_g6_g7_wire_fine_and_current_drive(record_property):
    r, length, t, _ = _wire(0.01 / 10)
    e = _wire_errors(r, length, t)
    record_property("rel", e)
    assert max(abs(x) for x in e) <= 1e-2
    rc = _wire(0.01 / 10, current=r.conductor_current[:, 0])[0]
    dv = np.max(np.abs(rc.conductor_voltage[1:, 0] - 1.0))
    da = np.max(np.abs(rc.vector_potential - r.vector_potential)) / np.max(np.abs(r.vector_potential))
    record_property("G7", [float(dv), float(da)])
    assert dv <= 1e-9 and da <= 1e-9


@needs_gmsh
def test_g11_dc_limit(record_property):
    from galerkin.magnetostatics3d import (
        conduction_current_density,
        solve_magnetostatics_3d,
    )
    r, _, _, term = _wire(0.01 / 6, steps=300, tend=30.0)
    d = r.potentials[r.space.edges[:, 1], 0] - r.potentials[r.space.edges[:, 0], 0]
    G = d @ (r.conductance @ d)
    current = r.conductor_current[-1, 0]
    J, _ = conduction_current_density(r.mesh, "wire", current=current, terminals=term)
    ms = solve_magnetostatics_3d(r.mesh, current_density=J, flux_walls=["z0", "z1", "side"])
    dB = np.max(np.abs(ms.magnetic_flux_density - r.magnetic_flux_density[-1])) / np.max(np.abs(ms.magnetic_flux_density))
    record_property("G11", [float(current / G - 1), float(dB)])
    assert abs(current / G - 1) <= 1e-6 and dB <= 1e-6


# ------------------------------------------------------------------------------------------------------ RL, transformer

def _rl(n, R=1e-4, current=None, L=None):
    from galerkin.magnetostatics3d import curl_current_density, inductance_matrix_3d
    mesh = toroid_mesh(n)
    wj = curl_current_density(mesh, toroid_field)
    if L is None:
        L = float(inductance_matrix_3d(mesh, current_densities=[wj], currents=[1.0], flux_walls=BOX_WALLS)[0][0, 0])
    t = np.linspace(0, 5 * L / R, 1001)
    kw = {"time": t, "electrical_conductivity": 0.0, "flux_walls": BOX_WALLS, "stranded_coils": [StrandedCoil(wj, R)]}
    if current is None:
        return solve_transient_eddy_current_3d(mesh, coil_voltage={0: 1.0}, **kw), L, t
    return solve_transient_eddy_current_3d(mesh, coil_current={0: at_grid(t, current)}, **kw), L, t


@pytest.fixture(scope="module")
def rl10():
    return _rl(10)


def test_g8_rl_step(rl10, record_property):
    r, L, t = rl10
    rel = [r.coil_current[k, 0] / (1e4 * (1 - np.exp(-t[k] * 1e-4 / L))) - 1 for k in (200, 400, 1000)]
    record_property("rel", rel)
    assert max(abs(x) for x in rel) <= 1e-4                                 # record 6.1e-6
    assert abs(energy_residual(r)) <= 1e-2                                  # G10


@pytest.mark.slow
def test_g8_rl_step_finer():
    r, L, t = _rl(14)
    rel = [r.coil_current[k, 0] / (1e4 * (1 - np.exp(-t[k] * 1e-4 / L))) - 1 for k in (200, 400, 1000)]
    assert max(abs(x) for x in rel) <= 1e-4


def test_g7_coil_current_drive_round_trip(rl10, record_property):
    r, L, _ = rl10
    rc = _rl(10, current=r.coil_current[:, 0], L=L)[0]
    dv = np.max(np.abs(rc.coil_voltage[1:, 0] - 1.0))
    da = np.max(np.abs(rc.vector_potential - r.vector_potential)) / np.max(np.abs(r.vector_potential))
    record_property("G7", [float(dv), float(da)])
    assert dv <= 1e-9 and da <= 1e-9


@needs_gmsh
def test_g9_current_transformer(record_property):
    """V2 = M' l dI/dt while the wire current ramps, and 0 after, whatever the wire's diffusion."""
    from galerkin.magnetostatics3d import curl_current_density
    g = TRANSFORMER
    mesh = transformer_mesh(1)
    term = (region_faces(mesh, "wire", "z0"), region_faces(mesh, "wire", "z1"))
    w = curl_current_density(mesh, transformer_winding_field)
    T1 = mu_0 * g["sigma"] * g["r_w"] ** 2 / 4
    t = np.linspace(0, 2 * T1, 201)
    r = solve_transient_eddy_current_3d(mesh, time=t, electrical_conductivity=region_conductivity(mesh, {"wire": g["sigma"]}),
                                        flux_walls=["z0", "z1", "side"], conductors=[Conductor("wire", term)],
                                        stranded_coils=[StrandedCoil(w, 0.0)],
                                        conductor_current={0: lambda s: min(s / T1, 1.0)})
    ref = transformer_mutual_per_length() * float(np.ptp(mesh.nodes[:, 2])) / T1
    ramp = np.max(np.abs(r.coil_voltage[3:101, 0] / ref - 1))
    after = np.max(np.abs(r.coil_voltage[103:, 0])) / ref
    record_property("G9", [float(ramp), float(after), energy_residual(r)])
    assert ramp <= 1e-2 and after <= 1e-8
    assert abs(energy_residual(r)) <= 1e-2                                  # G10


# ------------------------------------------------------------------------------------------------------ rest, determinism

def test_g13_rest_stays_rest():
    mesh, _ = slab_mesh(8)
    r = solve_transient_eddy_current_3d(mesh, time=np.linspace(0, 1e-3, 11), electrical_conductivity=SIGMA,
                                        flux_walls=["x0", "x1"])
    assert np.all(r.vector_potential == 0) and np.all(r.joule_power == 0)


def _digest(result):
    h = hashlib.sha256()
    for f in ("vector_potential", "magnetic_flux_density", "electric_field", "conductor_voltage", "conductor_current",
              "coil_current", "coil_voltage", "joule_power", "magnetic_energy"):
        h.update(np.ascontiguousarray(getattr(result, f)).tobytes())
    return h.hexdigest()


def test_g14_determinism_in_process(rl10):
    assert _digest(rl10[0]) == _digest(_rl(10, L=rl10[1])[0])


@pytest.mark.parametrize("kw,factorizations", [({}, 2), ({"time_integration": "backward_euler"}, 1),
                                                ({"backward_euler_steps": 3}, 2)])
def test_one_factorization_is_held_at_a_time(monkeypatch, kw, factorizations):
    """The backward-Euler factorization is released before BDF2's is built (the peak memory of one)."""
    import galerkin.transient_eddy_current3d as T
    live, made = [0], []

    class Held:
        def __init__(self, lu):
            self.lu = lu
            live[0] += 1

        def solve(self, rhs, trans="N"):
            return self.lu.solve(rhs, trans=trans)

        def __del__(self):
            live[0] -= 1

    original = T.splu

    def counted(A, **options):
        made.append(live[0])
        return Held(original(A, **options))
    monkeypatch.setattr(T, "splu", counted)
    mesh, _ = slab_mesh(4)
    r = solve_transient_eddy_current_3d(mesh, time=np.linspace(0, 1e-4, 6), electrical_conductivity=SIGMA,
                                        flux_walls=["x0", "x1", "y0", "y1"], wall_vector_potential=slab_wall(), **kw)
    assert made == [0] * factorizations                     # none alive when the next is built
    monkeypatch.setattr(T, "splu", original)
    again = solve_transient_eddy_current_3d(mesh, time=np.linspace(0, 1e-4, 6), electrical_conductivity=SIGMA,
                                            flux_walls=["x0", "x1", "y0", "y1"], wall_vector_potential=slab_wall(),
                                            **kw)
    assert np.array_equal(r.vector_potential, again.vector_potential)


def test_results_are_read_only(rl10):
    with pytest.raises(ValueError):
        rl10[0].vector_potential[0, 0] = 1.0


# ------------------------------------------------------------------------------------------------------ refusals (G15)

@pytest.fixture(scope="module")
def small():
    mesh, _ = slab_mesh(4)
    return mesh, {"time": np.linspace(0, 1e-4, 3), "electrical_conductivity": SIGMA, "flux_walls": ["x0", "x1"]}


@pytest.mark.parametrize("time,match", [
    ([0.0], "at least two"), ([0.0, 1.0, 0.5], "strictly increasing"), ([0.0, 1.0, 2.5], "uniformly spaced"),
    ([0.0, np.nan], "finite"), ("0 1", "text")])
def test_g15_time_refusals(small, time, match):
    mesh, kw = small
    with pytest.raises((ValueError, TypeError), match=match):
        solve_transient_eddy_current_3d(mesh, **dict(kw, time=time))


def test_g15_argument_refusals(small):
    mesh, kw = small
    with pytest.raises(ValueError, match="time_integration"):
        solve_transient_eddy_current_3d(mesh, **dict(kw, time_integration="crank_nicolson"))
    with pytest.raises(TypeError, match="Mesh3D"):
        solve_transient_eddy_current_3d(None, **kw)
    with pytest.raises(ValueError, match=">= 0"):
        solve_transient_eddy_current_3d(mesh, **dict(kw, electrical_conductivity=-1.0))
    with pytest.raises(TypeError, match="text"):
        solve_transient_eddy_current_3d(mesh, **dict(kw, electrical_conductivity="5.8e7"))
    with pytest.raises(TypeError, match="region_conductivity"):
        solve_transient_eddy_current_3d(mesh, **dict(kw, electrical_conductivity={"all": 1.0}))
    with pytest.raises(TypeError, match="callable"):
        solve_transient_eddy_current_3d(mesh, **dict(kw, wall_vector_potential=1.0))
    with pytest.raises(ValueError, match="unknown conductor"):
        solve_transient_eddy_current_3d(mesh, **dict(kw, conductor_voltage={0: 1.0}))
    with pytest.raises(TypeError, match="Conductor"):
        solve_transient_eddy_current_3d(mesh, **dict(kw, conductors=[("all", None)]))
    with pytest.raises(ValueError, match="shape"):
        solve_transient_eddy_current_3d(mesh, **dict(kw, wall_vector_potential=lambda p, t: np.zeros(3)))
    with pytest.raises(ValueError, match="complex|finite real"):
        solve_transient_eddy_current_3d(mesh, **dict(kw, wall_vector_potential=lambda p, t: np.zeros(p.shape) + 1j))


def test_g15_drive_refusals():
    from galerkin.magnetostatics3d import curl_current_density
    mesh = toroid_mesh(4)
    wj = curl_current_density(mesh, toroid_field)
    kw = {"time": np.linspace(0, 1e-3, 3), "electrical_conductivity": 0.0, "flux_walls": BOX_WALLS}
    with pytest.raises(ValueError, match="resistance > 0"):
        solve_transient_eddy_current_3d(mesh, stranded_coils=[StrandedCoil(wj, 0.0)], coil_voltage={0: 1.0}, **kw)
    with pytest.raises(ValueError, match="both a current and a voltage"):
        solve_transient_eddy_current_3d(mesh, stranded_coils=[StrandedCoil(wj, 1.0)], coil_voltage={0: 1.0},
                                        coil_current={0: 1.0}, **kw)
    with pytest.raises(ValueError, match="finite real number"):
        solve_transient_eddy_current_3d(mesh, stranded_coils=[StrandedCoil(wj, 1.0)], coil_current={0: lambda t: "x"},
                                        **kw)
    with pytest.raises(TypeError, match="map"):
        solve_transient_eddy_current_3d(mesh, stranded_coils=[StrandedCoil(wj, 1.0)], coil_current=[1.0], **kw)
    with pytest.raises(ValueError, match="divergence free"):
        x = mesh.nodes[mesh.tets].mean(axis=1)[:, 0:1]
        solve_transient_eddy_current_3d(mesh, stranded_coils=[StrandedCoil(np.hstack([x, 0 * x, 0 * x]), 1.0)], **kw)
    sig = np.zeros(mesh.num_tets)
    sig[0] = 1.0
    with pytest.raises(ValueError, match="vanish where sigma > 0"):
        solve_transient_eddy_current_3d(mesh, **dict(kw, electrical_conductivity=sig),
                                        stranded_coils=[StrandedCoil(wj + 1.0, 1.0)])
