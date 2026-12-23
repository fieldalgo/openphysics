# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.magnetostatics3d`` and ``em.eddy_current3d``: 3D magnetic fields of stranded solenoids and solid conductors.

The types connect a document to ``galerkin.magnetostatics3d`` and ``galerkin.eddy_current3d``, whose physics their
own tests check. Checks registered before the implementation (2026-12-20), on nested z-aligned cylinders of height
0.5 mm (rod r < 1 mm, gap to 1.5, winding to 2, shell to 3; background not meshed), mesh levels L0-L2 of element size
0.5, 0.354 and 0.25 mm, n = 2000 turns/m, I = 10 A unless noted; every reference is written here with NumPy and
SciPy only:

- MS1 air-core solenoid: L within 1e-2 at L2, decreasing, order >= 1.0; B_z for r < b within 2e-2 (volume L2).
- MS2 linear iron rod (mu_r 100): L within 1e-2 at L2, decreasing; B_z in the rod within 2e-2.
- MS3 Frohlich rod (mu_i 1000, B_s 1.5 T) at H0 = 2e4 A/m: B_z in the rod against B(H0) within 2e-2 at L2,
  decreasing; the magnetic energy within 2e-2. MS3b at H0 = 0.01 A/m against a linear rod of mu_r = mu_i: 1e-4.
  MS3c a 12-point table of the same law: B_z against PCHIP(B) = H0 within 2e-2, decreasing. MS3d at H0 = 2e5 A/m:
  B_z within 2e-2 and the flux linkage against the 1D magnetic circuit within 2e-2.
- MS6 a permanent-magnet rod (B_r 1.2 T, mu_rec 1.05): B_z against B_r, and with the solenoid against
  B_r + mu0 mu_rec n I, within 2e-2.
- MS4 coaxial line at DC: L = mu0 h / (2 pi) [ln(R / a) + 1/4] within 1e-2 at L2, decreasing, order >= 1.0.
- MS5 energy = 1/2 sum L_ij I_i I_j and the linkage and energy forms of L within 1e-10.
- EC1 the rod in the solenoid at delta/a = 1 and 0.5: total loss within 1e-2 at L2, decreasing; the coil impedance
  R within 2e-2 and L within 1e-2 at L2, decreasing. EC2 the induction kind's loss bit for bit. EC3 the coaxial line
  at a/delta = 2: R and L within 2e-2 at L2, decreasing.
- I1 the examples against galerkin calls made here (also on the read-back); I2 mm against m within 1e-10; R the
  refusals; S explain, fix and the saved files.
"""
import copy
import functools
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.special import jv

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.eddy_current3d  # noqa: E402
import galerkin.magnetostatics3d  # noqa: E402
from galerkin.eddy_current3d import Conductor, solve_eddy_current_3d  # noqa: E402
from galerkin.magnetostatics import FrohlichBH  # noqa: E402
from galerkin.magnetostatics3d import curl_current_density, solve_magnetostatics_3d  # noqa: E402
from induction3d_reference import Cylinder  # noqa: E402
from shared_meshes import shared_meshes  # noqa: E402,F401  (the laws of the rod differ, not its meshes)
from simcase import (Document, DocumentError, build_thermal3d_mesh, mesh3d_from_arrays,  # noqa: E402
                     mesh3d_to_arrays, run, solve_magnetic3d)

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
INDUCTION = EXAMPLES / "induction_rod_in_solenoid.json"
STATIC = EXAMPLES / "magnetostatics_iron_rod_in_solenoid.json"
EDDY = EXAMPLES / "eddy_current_coaxial_line.json"
MU0 = 4e-7 * math.pi
A, B_IN, C_OUT, R_SHELL, HEIGHT, SIGMA = 1e-3, 1.5e-3, 2e-3, 3e-3, 0.5e-3, 5.8e7
N, CURRENT = 1 / HEIGHT, 10.0
SIZES = (0.5, 0.5 / 2 ** 0.5, 0.25)            # mesh.element_size (mm) of L0-L2
PER = (2.0, 2 ** 1.5, 4.0)                     # skin depth / rod element size of L0-L2
MUI, BS = 1000.0, 1.5


def _load(path):
    return json.loads(path.read_text(encoding="utf-8"))


COIL = _load(INDUCTION)["physics"]["heat"]["coils"]["solenoid"]


def document(kind, level=2, *, rod, rod_size=None, coils=True, **physics):
    """The registered geometry: the rod's material ``rod`` (a material record), no rod element size unless given."""
    data = _load(INDUCTION)
    data["mesh"]["element_size"] = f"{SIZES[level]!r} mm"
    features = data["geometry"]["components"]["coax"]["features"]
    features[3].pop("element_size")
    if rod_size is not None:
        features[3]["element_size"] = f"{rod_size * 1e3!r} mm"
    features[3]["material"] = "core"
    data["materials"] = {"core": rod, "air": {}}
    entry = {"type": kind}
    if coils:
        entry["coils"] = {"solenoid": copy.deepcopy(COIL)}
    entry.update(physics)
    data["physics"] = {"field": entry}
    return data


def with_current(data, current):
    data["physics"]["field"]["coils"]["solenoid"]["current"] = f"{current!r} A"
    return data


@functools.lru_cache(maxsize=None)
def solved(text):
    return run(Document.from_dict(json.loads(text)), verbose=False)


def result(data):
    return solved(json.dumps(data, sort_keys=True))


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        a = np.ascontiguousarray(np.asarray(a))
        h.update(str(a.dtype).encode())
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def _rel(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), np.finfo(float).tiny))


def _order(errors):
    h = np.log(np.asarray(SIZES))
    return float(np.polyfit(h, np.log(np.abs(errors)), 1)[0])


def _decreasing(errors):
    errors = [abs(e) for e in errors]
    return all(b < a for a, b in zip(errors, errors[1:]))


def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return err.value


# ----------------------------------------------------------------------------- the references

def winding_integral():
    """2 pi int_b^c tau(r)^2 r dr of the registered winding ramp tau = (c - r) / (c - b), by quadrature."""
    return 2 * math.pi * quad(lambda r: ((C_OUT - r) / (C_OUT - B_IN)) ** 2 * r, B_IN, C_OUT, epsabs=0.0,
                              epsrel=1e-13)[0]


def frohlich_b(h):
    """B(H) = mu0 H + H / (a + b H), a = 1/(mu0 (mu_i - 1)), b = 1/B_s."""
    a, b = 1 / (MU0 * (MUI - 1)), 1 / BS
    return MU0 * h + h / (a + b * h)


def frohlich_h(b):
    """H(B) of the Frohlich law by root finding (independent of any closed-form inverse)."""
    return brentq(lambda h: frohlich_b(h) - b, 0.0, 1e9, xtol=1e-14, rtol=1e-15, maxiter=500) if b > 0 else 0.0


TABLE_B = np.array([0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.4])


def table_h():
    return np.array([frohlich_h(b) for b in TABLE_B])


def table_b_of_h(h0):
    """B such that PCHIP(B) = H0 for the 12-point table (vacuum slope beyond its last point)."""
    curve = PchipInterpolator(TABLE_B, table_h())
    return brentq(lambda b: float(curve(b)) - h0, 0.0, TABLE_B[-1], xtol=1e-15, rtol=1e-15)


def frohlich_model():
    return {"bh_model": {"type": "frohlich", "initial_relative_permeability": MUI,
                         "saturation_flux_density": f"{BS} T"}}


def table_model():
    return {"bh_model": {"type": "table", "magnetic_flux_density": {"unit": "T", "values": TABLE_B.tolist()},
                         "magnetic_field": {"unit": "A/m", "values": table_h().tolist()}}}


def rod_mask(res):
    return np.asarray(res.mesh.regions) == list(res.mesh.region_names).index("rod")


def centroids(res):
    return np.asarray(res.mesh.nodes)[np.asarray(res.mesh.tets)].mean(axis=1)


def bz_error(res, mask, expected):
    """Volume-weighted relative L2 of B_z over ``mask`` against ``expected``."""
    v = res.mesh.volumes()[mask]
    bz = np.asarray(res.magnetic_flux_density)[mask, 2]
    return float(np.sqrt(np.sum(v * (bz - expected) ** 2) / np.sum(v * expected ** 2)))


# ----------------------------------------------------------------------------- MS: magnetostatics

def air_inductance(core_area_term=0.0):
    return MU0 * N ** 2 * HEIGHT * (core_area_term + math.pi * (B_IN ** 2 - A ** 2) + winding_integral())


def test_ms1_the_air_core_solenoid_converges_to_its_inductance():
    exact = air_inductance(math.pi * A ** 2)
    found = [result(document("em.magnetostatics3d", level, rod={})) for level in range(3)]
    errors = [r.inductance[0, 0] / exact - 1 for r in found]
    assert abs(errors[2]) <= 1e-2 and _decreasing(errors) and _order(errors) >= 1.0, errors
    inside = np.hypot(*centroids(found[2])[:, :2].T) < B_IN
    assert bz_error(found[2], inside, MU0 * N * CURRENT) <= 2e-2


def test_ms2_a_linear_iron_rod_converges_to_its_inductance():
    exact = air_inductance(100 * math.pi * A ** 2)
    found = [result(document("em.magnetostatics3d", level, rod={"relative_permeability": 100})) for level in range(3)]
    errors = [r.inductance[0, 0] / exact - 1 for r in found]
    assert abs(errors[2]) <= 1e-2 and _decreasing(errors), errors
    assert bz_error(found[2], rod_mask(found[2]), 100 * MU0 * N * CURRENT) <= 2e-2


def nonlinear_energy(h0, b0):
    """The rod's int_0^B0 H dB (by quadrature of the inverse law) times its volume, plus the air parts of MS1."""
    rod = quad(frohlich_h, 0.0, b0, epsabs=0.0, epsrel=1e-12, limit=200)[0] * math.pi * A ** 2 * HEIGHT
    air = 0.5 * MU0 * h0 ** 2 * HEIGHT * (math.pi * (B_IN ** 2 - A ** 2) + winding_integral())
    return rod + air


def test_ms3_a_saturating_frohlich_rod_converges_to_the_closed_form():
    h0 = N * CURRENT
    b0 = frohlich_b(h0)
    found = [result(document("em.magnetostatics3d", level, rod=frohlich_model())) for level in range(3)]
    errors = [bz_error(r, rod_mask(r), b0) for r in found]
    assert errors[2] <= 2e-2 and _decreasing(errors), errors
    assert abs(found[2].magnetic_energy / nonlinear_energy(h0, b0) - 1) <= 2e-2
    assert found[2].magnetic_coenergy > 0 and found[2].inductance is None
    assert found[2].summary()["newton"]["relative_residual"] <= 1e-10


def test_ms3b_the_frohlich_rod_at_a_low_field_is_the_linear_rod_of_its_initial_permeability():
    current = 0.01 / N
    nonlinear = result(with_current(document("em.magnetostatics3d", 2, rod=frohlich_model()), current))
    linear = result(with_current(document("em.magnetostatics3d", 2, rod={"relative_permeability": MUI}), current))
    mask = rod_mask(linear)
    assert bz_error(nonlinear, mask, np.asarray(linear.magnetic_flux_density)[mask, 2]) <= 1e-4


def test_ms3c_a_table_curve_converges_to_its_own_law():
    b0 = table_b_of_h(N * CURRENT)
    found = [result(document("em.magnetostatics3d", level, rod=table_model())) for level in range(3)]
    errors = [bz_error(r, rod_mask(r), b0) for r in found]
    assert errors[2] <= 2e-2 and _decreasing(errors), errors


def test_ms3d_deep_saturation_and_the_magnetic_circuit_linkage():
    h0 = 2e5
    b0 = frohlich_b(h0)
    res = result(with_current(document("em.magnetostatics3d", 2, rod=frohlich_model()), h0 / N))
    assert bz_error(res, rod_mask(res), b0) <= 2e-2
    linkage = N * HEIGHT * (b0 * math.pi * A ** 2 + MU0 * h0 * (math.pi * (B_IN ** 2 - A ** 2) + winding_integral()))
    assert abs(res.flux_linkage[0] / linkage - 1) <= 2e-2


def magnet(remanence="1.2 T", recoil=1.05):
    return {"remanent_flux_density": ["0 T", "0 T", remanence], "relative_permeability": recoil}


def test_ms6_a_permanent_magnet_rod_alone_and_in_the_solenoid():
    alone = result(document("em.magnetostatics3d", 2, rod=magnet(), coils=False))
    assert bz_error(alone, rod_mask(alone), 1.2) <= 2e-2
    driven = result(document("em.magnetostatics3d", 2, rod=magnet()))
    assert bz_error(driven, rod_mask(driven), 1.2 + MU0 * 1.05 * N * CURRENT) <= 2e-2


def coax(kind, level=2, rod=None, rod_size=None, **physics):
    return document(kind, level, rod=rod or {}, rod_size=rod_size, coils=False,
                    conductors={"inner": {"region": "rod", "terminals": ["rod.bottom", "rod.top"],
                                          "current": "10 A"}},
                    flux_walls=["z0", "z1", "shell.side"], **physics)


def test_ms4_the_coaxial_line_at_dc_converges_to_its_inductance():
    exact = MU0 * HEIGHT / (2 * math.pi) * (math.log(R_SHELL / A) + 0.25)
    found = [result(coax("em.magnetostatics3d", level)) for level in range(3)]
    errors = [r.inductance[0, 0] / exact - 1 for r in found]
    assert abs(errors[2]) <= 1e-2 and _decreasing(errors) and _order(errors) >= 1.0, errors


@pytest.mark.parametrize("case", ["MS1", "MS2", "MS4"])
def test_ms5_the_energy_and_the_two_forms_of_the_inductance_agree(case):
    data = {"MS1": lambda: document("em.magnetostatics3d", 2, rod={}),
            "MS2": lambda: document("em.magnetostatics3d", 2, rod={"relative_permeability": 100}),
            "MS4": lambda: coax("em.magnetostatics3d")}[case]()
    res = result(data)
    current = np.full(1, CURRENT)
    assert abs(0.5 * current @ res.inductance @ current / res.magnetic_energy - 1) <= 1e-10
    assert _rel(res.inductance_energy_form, res.inductance) <= 1e-10


# ----------------------------------------------------------------------------- EC: eddy currents

def frequency(delta):
    return 2 / (MU0 * SIGMA * delta ** 2) / (2 * math.pi)


def rod_in_solenoid(ratio, level):
    delta = ratio * A
    return document("em.eddy_current3d", level, rod={"electrical_conductivity": f"{SIGMA} S/m"},
                    rod_size=delta / PER[level], frequency=f"{frequency(delta)!r} Hz")


def solenoid_impedance(ratio):
    """Z = j omega mu0 n^2 h [pi (b^2 - a^2) + 2 pi int tau^2 r dr + pi a^2 2 J1(ka) / (ka J0(ka))], exp(+j omega t)."""
    delta = ratio * A
    omega = 2 * math.pi * frequency(delta)
    k = (1 - 1j) / delta
    core = math.pi * A ** 2 * 2 * jv(1, k * A) / (k * A * jv(0, k * A))
    return 1j * omega * MU0 * N ** 2 * HEIGHT * (math.pi * (B_IN ** 2 - A ** 2) + winding_integral() + core), omega


@pytest.mark.parametrize("ratio", [1.0, 0.5], ids=["delta-a", "delta-half-a"])
def test_ec1_the_rod_in_the_solenoid_converges_in_loss_and_impedance(ratio):
    ref = Cylinder(a=A, sigma=SIGMA, frequency=frequency(ratio * A), h0=N * CURRENT, k_in=1.0, k_out=1.0,
                   outer=R_SHELL, wall=300.0)
    z, omega = solenoid_impedance(ratio)
    found = [result(rod_in_solenoid(ratio, level)) for level in range(3)]
    loss = [r.induced_power / (ref.loss_per_length * HEIGHT) - 1 for r in found]
    rl = [r.resistance_inductance() for r in found]
    resistance = [x[0][0, 0] / z.real - 1 for x in rl]
    inductance = [x[1][0, 0] / (z.imag / omega) - 1 for x in rl]
    assert abs(loss[2]) <= 1e-2 and _decreasing(loss), loss
    assert abs(resistance[2]) <= 2e-2 and _decreasing(resistance), resistance
    assert abs(inductance[2]) <= 1e-2 and _decreasing(inductance), inductance
    # the public impedance is R - i omega L
    assert np.array_equal(found[2].impedance(), np.conj(found[2].eddy_current.impedance))


def test_ec2_the_eddy_kind_gives_the_induction_kinds_loss_bit_for_bit():
    data = _load(INDUCTION)
    heat = run(Document.from_dict(data), verbose=False)
    entry = data["physics"]["heat"]
    data["physics"]["heat"] = {"type": "em.eddy_current3d", "frequency": entry["frequency"], "coils": entry["coils"]}
    for m in data["materials"].values():
        m.pop("thermal_conductivity")
    eddy = run(Document.from_dict(data), verbose=False)
    assert _sha(eddy.loss_density) == _sha(heat.loss_density)
    assert eddy.induced_power == heat.induced_power
    assert eddy.region_power == dict(heat.solved.region_power)


def test_ec3_the_coaxial_line_at_two_skin_depths():
    delta = A / 2
    omega = 2 * math.pi * frequency(delta)
    k = (1 - 1j) / delta
    z = HEIGHT * (k * jv(0, k * A) / (2 * math.pi * A * SIGMA * jv(1, k * A))
                  + 1j * omega * MU0 / (2 * math.pi) * math.log(R_SHELL / A))
    found = [result(coax("em.eddy_current3d", level, rod={"electrical_conductivity": f"{SIGMA} S/m"},
                         rod_size=delta / PER[level], frequency=f"{frequency(delta)!r} Hz")) for level in range(3)]
    rl = [r.resistance_inductance() for r in found]
    resistance = [x[0][0, 0] / z.real - 1 for x in rl]
    inductance = [x[1][0, 0] / (z.imag / omega) - 1 for x in rl]
    assert abs(resistance[2]) <= 2e-2 and _decreasing(resistance), resistance
    assert abs(inductance[2]) <= 2e-2 and _decreasing(inductance), inductance


# ----------------------------------------------------------------------------- I1, I2

def winding():
    """The registered winding field, written here: T = z_hat (turns / (z1 - z0)) tau(r) chi(z) per ampere."""
    def field(p):
        r = np.hypot(p[:, 0], p[:, 1])
        tau = np.clip((C_OUT - r) / (C_OUT - B_IN), 0.0, 1.0)
        inside = ((p[:, 2] >= 0.0) & (p[:, 2] <= HEIGHT)).astype(float)
        out = np.zeros_like(p)
        out[:, 2] = 1 / HEIGHT * tau * inside
        return out
    return field


def static_direct(data):
    built = build_thermal3d_mesh(data)
    mesh = getattr(built, "mesh", built)
    source = curl_current_density(mesh, winding()) * CURRENT
    res = solve_magnetostatics_3d(mesh, current_density=source, relative_permeability=np.ones(mesh.num_tets),
                                  magnetic_material={"rod": FrohlichBH(initial_relative_permeability=MUI,
                                                                       saturation_flux_density=BS)})
    return _sha(res.magnetic_flux_density, res.vector_potential, res.magnetic_energy, res.magnetic_coenergy)


def static_sha(r):
    return _sha(r.magnetic_flux_density, r.vector_potential, r.magnetic_energy, r.magnetic_coenergy)


def eddy_direct(data):
    """The coaxial example: the walls retagged here (z0, z1 and the outer faces), the terminals the walls' faces
    inside the rod."""
    from galerkin.mesh3d import Mesh3D
    built = build_thermal3d_mesh(data)
    mesh = getattr(built, "mesh", built)
    nodes = np.asarray(mesh.nodes)
    faces = {k: np.asarray(v) for k, v in mesh.tagged_faces.items()}
    outer = faces["void"]
    walls = {"z0": faces["z0"], "z1": faces["z1"], "shell.side": outer}
    mesh = Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=mesh.region_names, tagged_faces=walls)

    def on_rod(f):
        return f[np.all(np.hypot(nodes[f][:, :, 0], nodes[f][:, :, 1]) <= A * (1 + 1e-9), axis=1)
                 & np.all(np.isin(f, np.asarray(mesh.tets)[rod_of(mesh)]), axis=1)]
    sigma = np.where(rod_of(mesh), SIGMA, 0.0)
    eddy = solve_eddy_current_3d(mesh, angular_frequency=2 * math.pi * float(data["physics"]["line"]["frequency"]
                                                                              .split()[0]),
                                 electrical_conductivity=sigma, relative_permeability=np.ones(mesh.num_tets),
                                 flux_walls=["z0", "z1", "shell.side"],
                                 conductors=[Conductor("rod", (on_rod(faces["z0"]), on_rod(faces["z1"])))])
    return _sha(eddy.magnetic_flux_density, eddy.electric_field, eddy.impedance)


def rod_of(mesh):
    return np.asarray(mesh.regions) == list(mesh.region_names).index("rod")


def eddy_sha(r):
    e = r.eddy_current
    return _sha(e.magnetic_flux_density, e.electric_field, e.impedance)


@pytest.fixture(scope="module")
def static_example():
    return run(Document.load(str(STATIC)), verbose=False)


@pytest.fixture(scope="module")
def eddy_example():
    return run(Document.load(str(EDDY)), verbose=False)


def test_i1_the_magnetostatic_example_equals_the_direct_engine_calls(static_example):
    data = _load(STATIC)
    expected = static_direct(data)
    assert static_sha(static_example) == expected
    back = mesh3d_from_arrays(mesh3d_to_arrays(build_thermal3d_mesh(data), data), data)
    assert static_sha(solve_magnetic3d(Document.from_dict(data), back, verbose=False)) == expected


def test_i1_the_eddy_current_example_equals_the_direct_engine_calls(eddy_example):
    data = _load(EDDY)
    expected = eddy_direct(data)
    assert eddy_sha(eddy_example) == expected
    back = mesh3d_from_arrays(mesh3d_to_arrays(build_thermal3d_mesh(data), data), data)
    assert eddy_sha(solve_magnetic3d(Document.from_dict(data), back, verbose=False)) == expected


def in_metres(data):
    comp = data["geometry"]["components"]["coax"]
    comp["length_unit"] = "m"
    comp["domain"] = {k: v / 1000 for k, v in comp["domain"].items()}
    for f in comp["features"]:
        for key in ("cx", "cy", "r", "zmin", "zmax"):
            f[key] = f[key] / 1000
        if "element_size" in f:
            f["element_size"] = f"{float(f['element_size'].split()[0]) / 1000!r} m"
    data["mesh"]["element_size"] = f"{float(data['mesh']['element_size'].split()[0]) / 1000!r} m"
    for entry in data["physics"].values():
        for coil in (entry.get("coils") or {}).values():
            for key in ("inner_radius", "outer_radius", "zmin", "zmax"):
                coil[key] = f"{float(coil[key].split()[0]) / 1000!r} m"
            coil["center"] = ["0 m", "0 m"]
    return data


def test_i2_the_same_documents_in_metres_give_the_same_fields(static_example, eddy_example):
    metres = run(Document.from_dict(in_metres(_load(STATIC))), verbose=False)
    assert _rel(metres.magnetic_flux_density, static_example.magnetic_flux_density) <= 1e-10
    assert abs(metres.magnetic_energy / static_example.magnetic_energy - 1) <= 1e-10
    metres = run(Document.from_dict(in_metres(_load(EDDY))), verbose=False)
    assert _rel(metres.magnetic_flux_density, eddy_example.magnetic_flux_density) <= 1e-10
    assert _rel(metres.impedance(), eddy_example.impedance()) <= 1e-10


# ----------------------------------------------------------------------------- R: refusals

@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    for module, name in ((galerkin.eddy_current3d, "solve_eddy_current_3d"),
                         (galerkin.magnetostatics3d, "solve_magnetostatics_3d"),
                         (galerkin.magnetostatics3d, "inductance_matrix_3d")):
        monkeypatch.setattr(module, name, boom)


def _coil(**changes):
    return {"solenoid": {**copy.deepcopy(COIL), **changes}}


def _conductor(**changes):
    return {"inner": {"region": "rod", "terminals": ["rod.bottom", "rod.top"], "current": "10 A", **changes}}


S, E = "em.magnetostatics3d", "em.eddy_current3d"
P = "physics.field"
REFUSALS = [  # (type, physics changes, rod material, code, path)
    (S, dict(coils={}), {}, "E-KEY-MISSING", f"{P}.coils"),
    (E, dict(coils={}, frequency="1 kHz"), {}, "E-KEY-MISSING", f"{P}.coils"),
    (S, dict(coils={f"c{k}": _coil()["solenoid"] for k in range(9)}), {}, "E-DOMAIN", f"{P}.coils"),
    (S, dict(coils=_coil(inner_radius="2 mm")), {}, "E-DOMAIN", f"{P}.coils.solenoid.inner_radius"),
    (S, dict(coils=_coil(zmax="0 mm")), {}, "E-DOMAIN", f"{P}.coils.solenoid.zmax"),
    (S, dict(coils=_coil(turns=0)), {}, "E-DOMAIN", f"{P}.coils.solenoid.turns"),
    (S, dict(coils=_coil(current="0 A")), {}, "E-DOMAIN", f"{P}.coils.solenoid.current"),
    (S, dict(conductors=_conductor(current="-1 A"), flux_walls=["z0", "z1"]), {}, "E-DOMAIN",
     f"{P}.conductors.inner.current"),
    (S, dict(conductors=_conductor(region="core"), flux_walls=["z0", "z1"]), {}, "E-SELECTION-UNKNOWN",
     f"{P}.conductors.inner.region"),
    (S, dict(conductors=_conductor(terminals=["rod.bottom", "rod.bottom"]), flux_walls=["z0", "z1"]), {},
     "E-CONTRACT", f"{P}.conductors.inner.terminals"),
    (S, dict(conductors=_conductor(terminals=["rod.bottom"]), flux_walls=["z0", "z1"]), {}, "E-CONTRACT",
     f"{P}.conductors.inner.terminals"),
    (S, dict(conductors=_conductor(terminals=["rod.bottom", "nowhere"]), flux_walls=["z0", "z1"]), {},
     "E-SELECTION-UNKNOWN", f"{P}.conductors.inner.terminals[1]"),
    (S, dict(conductors=_conductor()), {}, "E-KEY-MISSING", f"{P}.flux_walls"),
    (S, dict(flux_walls=["nowhere"]), {}, "E-SELECTION-UNKNOWN", f"{P}.flux_walls"),
    (E, dict(frequency="0 Hz"), {}, "E-DOMAIN", f"{P}.frequency"),
    (E, dict(), {}, "E-KEY-MISSING", f"{P}.frequency"),
    (S, dict(frequency="1 kHz"), {}, "E-CONTRACT", f"{P}.frequency"),
    (S, dict(element_order=2), {}, "E-CONTRACT", f"{P}.element_order"),
    (S, dict(relative_permeability=2), {}, "E-CONTRACT", f"{P}.relative_permeability"),
    (E, dict(frequency="1 kHz"), {"electrical_conductivity": "-1 S/m"}, "E-DOMAIN",
     "materials.core.electrical_conductivity"),
    (S, dict(), {"relative_permeability": 0}, "E-DOMAIN", "materials.core.relative_permeability"),
    (S, dict(), {"relative_permeability": {"re": 2, "im": 1}}, "E-CONTRACT", "materials.core.relative_permeability"),
    (S, dict(), {**frohlich_model(), "relative_permeability": 2}, "E-CONTRACT",
     "materials.core.relative_permeability"),
    (S, dict(), {"bh_model": {"type": "spline"}}, "E-VALUE-FORM", "materials.core.bh_model.type"),
    (S, dict(), {"bh_model": {"type": "frohlich", "initial_relative_permeability": 1,
                              "saturation_flux_density": "1.5 T"}}, "E-DOMAIN",
     "materials.core.bh_model.initial_relative_permeability"),
    (S, dict(), {"bh_model": {"type": "frohlich", "initial_relative_permeability": 1000,
                              "saturation_flux_density": "0 T"}}, "E-DOMAIN",
     "materials.core.bh_model.saturation_flux_density"),
    (S, dict(), {"bh_model": {"type": "frohlich", "initial_relative_permeability": 1000}}, "E-KEY-MISSING",
     "materials.core.bh_model.saturation_flux_density"),
    (S, dict(), {"bh_model": {"type": "table", "magnetic_flux_density": {"unit": "T", "values": [0, 1]},
                              "magnetic_field": {"unit": "A/m", "values": [0, 100]}}}, "E-DOMAIN",
     "materials.core.bh_model"),
    (S, dict(coils={"a": COIL, "b": COIL}), frohlich_model(), "E-CONTRACT", f"{P}.coils"),
    (S, dict(), {**frohlich_model(), "remanent_flux_density": ["0 T", "0 T", "1 T"]}, "E-CONTRACT",
     "materials.core.remanent_flux_density"),
    (S, dict(), {"remanent_flux_density": ["0 T", "1 T"]}, "E-CONTRACT", "materials.core.remanent_flux_density"),
    (E, dict(frequency="1 kHz"), frohlich_model(), "E-CONTRACT", "materials.core.bh_model"),
    (E, dict(frequency="1 kHz"), magnet(), "E-CONTRACT", "materials.core.remanent_flux_density"),
]


@pytest.mark.parametrize("kind,physics,rod,code,path", REFUSALS, ids=[str(i) for i in range(len(REFUSALS))])
def test_r_refusals_by_name_before_meshing(kind, physics, rod, code, path, no_solve, monkeypatch):
    import simcase.thermal3d as t3

    def no_mesh(*args, **kwargs):
        raise AssertionError("a mesh was built")
    monkeypatch.setattr(t3, "build", no_mesh)
    data = document(kind, 0, rod=copy.deepcopy(rod))
    entry = data["physics"]["field"]
    for key, value in physics.items():
        entry[key] = copy.deepcopy(value)
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == (code, path), str(err)


def test_r_bh_model_and_remanence_are_refused_for_other_physics():
    data = _load(INDUCTION)
    data["materials"]["copper"].update(frohlich_model())
    err = _refusal(lambda: Document.from_dict(data).validate())
    assert (err.code, err.path) == ("E-CONTRACT", "materials.copper.bh_model") and "em.magnetostatics3d" in str(err)
    data = _load(INDUCTION)
    data["materials"]["copper"]["remanent_flux_density"] = ["0 T", "0 T", "1 T"]
    err = _refusal(lambda: Document.from_dict(data).validate())
    assert (err.code, err.path) == ("E-CONTRACT", "materials.copper.remanent_flux_density")


def test_r_a_terminal_off_the_flux_walls_is_refused_on_the_mesh(no_solve):
    data = coax(S, 0)
    data["physics"]["field"]["flux_walls"] = ["z1", "shell.side"]
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-CONTRACT", f"{P}.conductors.inner.terminals[0]") and "flux wall" in str(err)


def test_r_a_coil_through_a_conductor_and_a_coil_off_the_mesh_are_refused(no_solve):
    data = document(E, 0, rod={"electrical_conductivity": "1 S/m"}, frequency="1 kHz",
                    coils=False)
    data["physics"]["field"]["coils"] = _coil(inner_radius="0.5 mm", outer_radius="1.5 mm")
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-CONTRACT", f"{P}.coils.solenoid") and "conducting" in str(err)
    data = document(S, 0, rod={})
    data["physics"]["field"]["coils"] = _coil(zmin="1 mm", zmax="2 mm")
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-CONTRACT", f"{P}.coils.solenoid") and "no current" in str(err)


# ----------------------------------------------------------------------------- S: explain, fix, saved files

def test_s_explain_fix_and_the_saved_files(static_example, eddy_example, tmp_path, capsys):
    from simcase.cli import main
    data = _load(STATIC)
    data["physics"]["field"]["coils"]["solenoid"]["current"] = "10A"
    data["materials"]["iron"]["bh_model"]["saturation_flux_density"] = "1.5T"
    path = tmp_path / "iron.json"
    path.write_text(json.dumps(data, indent=1), encoding="utf-8")
    assert main(["fix", "--in-place", str(path)]) == 0
    fixed = json.loads(path.read_text(encoding="utf-8"))
    assert fixed["physics"]["field"]["coils"]["solenoid"]["current"] == "10 A"
    assert fixed["materials"]["iron"]["bh_model"]["saturation_flux_density"] == "1.5 T"
    assert main(["validate", str(path)]) == 0
    capsys.readouterr()
    assert main(["explain", "--json", str(path)]) == 0
    rows = {r["path"]: r for r in json.loads(capsys.readouterr().out)}
    assert rows["materials.iron.bh_model.saturation_flux_density"]["value"] == 1.5
    assert rows["materials.iron.bh_model.initial_relative_permeability"]["value"] == 1000
    assert rows["physics.field.coils.solenoid.current"]["value"] == 10.0
    assert static_sha(run(Document.from_dict(fixed), verbose=False)) == static_sha(static_example)
    data = _load(EDDY)
    data["physics"]["line"]["conductors"]["inner"]["current"] = "10A"
    path.write_text(json.dumps(data, indent=1), encoding="utf-8")
    assert main(["fix", "--in-place", str(path)]) == 0
    capsys.readouterr()
    assert main(["explain", "--json", str(path)]) == 0
    rows = {r["path"]: r for r in json.loads(capsys.readouterr().out)}
    assert rows["physics.line.conductors.inner.current"]["value"] == 10.0
    assert rows["physics.line.frequency"]["unit"] == "Hz"
    table = document(S, 0, rod=table_model())
    path.write_text(json.dumps(table, indent=1), encoding="utf-8")
    capsys.readouterr()
    assert main(["explain", "--json", str(path)]) == 0
    rows = {r["path"]: r for r in json.loads(capsys.readouterr().out)}
    assert rows["materials.core.bh_model.magnetic_field"]["unit"] == "A/m"
    assert rows["materials.core.bh_model.magnetic_flux_density"]["value"] == TABLE_B.tolist()
    for res, layout in ((static_example, "em.magnetostatics3d-result-v1"),
                        (eddy_example, "em.eddy_current3d-result-v1")):
        out = Path(res.save(tmp_path / layout))
        summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
        assert summary["result_format"] == layout and summary["field_layout"] == "magnetic3d-p1-tet-regions-v1"
        with np.load(out / "fields.npz") as z:
            assert z["relative_permeability"].shape == (res.mesh.num_tets,)
            for name, array in res.arrays().items():
                assert np.array_equal(z[name], array), name
    summary = static_example.summary()
    assert summary["newton"]["iterations"] >= 1 and summary["nonlinear_regions"] == ["rod"]
    assert summary["ports"]["solenoid"]["flux_linkage"]["unit"] == "Wb"
    summary = eddy_example.summary()
    assert summary["ports"]["inner"]["kind"] == "conductor" and summary["field_units"]["joule_power_density"] == "W/m^3"
    assert summary["impedance_matrix"]["im"][0][0] < 0      # R - i omega L


# --------------------------------------------------------------------------- a nonlinear solve that does not converge

def test_a_nonlinear_solve_that_does_not_converge_is_refused_as_stopped(monkeypatch):
    """Registered 2026-12-23: galerkin.magnetostatics3d raises ValueError when its Newton stops, which the kind
    gave as E-CONTRACT ("refused the document"). It is E-SOLVE-STOPPED at the physics entry, with the engine's
    iteration words and one next step. Forced by a tolerance the iteration cannot reach."""
    monkeypatch.setattr(galerkin.magnetostatics3d, "NEWTON_TOLERANCE", 0.0)
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(document("em.magnetostatics3d", 0, rod=frohlich_model())), verbose=False)
    e = caught.value
    assert e.code == "E-SOLVE-STOPPED" and e.path == "physics.field", (e.code, e.path, str(e))
    assert str(e).startswith("physics.field: the nonlinear em.magnetostatics3d solve did not converge; no result is returned. "
                             "The engine: Newton did not reach a relative residual and correction of 0 within "
                             "iteration_limit = 50 iterates"), str(e)
    assert str(e).endswith("Next step: run it at a smaller coil or conductor current first, where the bh_model "
                           "saturates less, and raise the current over several runs"), str(e)


def test_a_linear_refusal_of_the_engine_stays_a_contract_refusal(monkeypatch):
    """The engine's other ValueErrors keep E-CONTRACT."""
    def refuse(*args, **kwargs):
        raise ValueError("the cotree block is singular: the domain is not topologically trivial")
    import simcase.em_magnetic3d as kind
    monkeypatch.setattr(kind, "solve_magnetostatics", refuse)
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(document("em.magnetostatics3d", 0, rod=frohlich_model())), verbose=False)
    assert caught.value.code == "E-CONTRACT", str(caught.value)
