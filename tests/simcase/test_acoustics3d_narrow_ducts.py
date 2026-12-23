# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``acoustics.pressure3d`` with ``narrow_ducts``: the engine's narrow-tube and slit fluid behind a document key.

Pre-registered (fixed before implementation, 2026-12-21; never loosened):
- N1: simcase.run, solve_acoustics3d on the run's mesh and galerkin's solve_acoustic_pressure_3d on that mesh with
  narrow_regions the test builds from NarrowDuct have the same SHA-256 of the pressure.
- N2: (n1) against the exact two-segment 1D solution and (n2) at 1 and 10 kHz against the exact one-segment
  solution, at every node: rel <= 5e-3 at element size 0.1 mm, and the error at 0.1 mm at most 1/1.5 of the error
  at 0.2 mm.
- N3: without narrow_ducts the engine is called as before (every existing test and fixture unchanged; here: no
  narrow_regions argument and no summary key).
- N4: the refusals, with code and path.
- N5: the summary's effective fluids equal NarrowDuct.effective_fluid (bit for bit).
(n1) is examples/simcase/acoustic_narrow_slit_duct.json; (n2) is the same duct all narrow (a circle of radius
0.2 mm), rigid far end, at 1 and 10 kHz.
"""

from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import Document, run  # noqa: E402
from simcase import acoustics3d as a3  # noqa: E402
from simcase.diagnostics import DocumentError  # noqa: E402

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "acoustic_narrow_slit_duct.json"
AIR = dict(dynamic_viscosity=1.81e-5, thermal_conductivity=0.0257, specific_heat_capacity=1005.0,
           ambient_temperature=293.15)
RHO, C, V0, L = 1.2, 343.0, 1e-3, 10e-3


def n1(size="0.1 mm") -> dict:
    d = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    d["mesh"]["element_size"] = size
    return d


def n2(size="0.1 mm") -> dict:
    d = n1(size)
    d["geometry"]["components"]["duct"]["features"][0]["layers"] = [
        {"name": "duct", "thickness": 10, "material": "vent_air"}]
    del d["materials"]["air"]
    d["physics"]["response"]["frequency"] = {"unit": "kHz", "values": [1, 10]}
    d["physics"]["response"]["narrow_ducts"] = {
        "vent_air": {"cross_section": "circle", "radius": "0.2 mm", "ambient_temperature": "293.15 K"}}
    return d


def sha(a) -> str:
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def fluid(duct, f):
    return duct.effective_fluid(frequency=f, mass_density=RHO, speed_of_sound=C)


def exact_two_segment(z, f, duct, a):
    """p(z) of a narrow fluid on [0, a] and air on [a, L], 1 mm/s out of z0 (v_n outward), rigid at L."""
    w = 2 * np.pi * f
    rho1, k_eff = fluid(duct, f)
    k1, k2 = w * np.sqrt(rho1 / k_eff), w / C
    m = np.array([[0, -k1 / (1j * w * rho1), 0],
                  [np.cos(k1 * a), np.sin(k1 * a), -np.cos(k2 * (L - a))],
                  [-k1 * np.sin(k1 * a) / (1j * w * rho1), k1 * np.cos(k1 * a) / (1j * w * rho1),
                   -k2 * np.sin(k2 * (L - a)) / (1j * w * RHO)]], dtype=complex)
    c1, c2, b = np.linalg.solve(m, np.array([V0, 0, 0], dtype=complex))
    return np.where(z <= a, c1 * np.cos(k1 * z) + c2 * np.sin(k1 * z), b * np.cos(k2 * (L - z)))


def exact_one_segment(z, f, duct):
    """p(z) of a narrow fluid on [0, L], 1 mm/s out of z0, rigid at L: p = B cos(k (L - z))."""
    w = 2 * np.pi * f
    rho1, k_eff = fluid(duct, f)
    k = w * np.sqrt(rho1 / k_eff)
    b = V0 * 1j * w * rho1 / (-k * np.sin(k * L))       # -v(0) = v0, v = dp/dz / (i w rho)
    return b * np.cos(k * (L - z))


def rel(p, ref) -> float:
    return float(np.abs(p - ref).max() / np.abs(ref).max())


def slit():
    from galerkin.acoustics3d import NarrowDuct
    return NarrowDuct(cross_section="slit", gap=20e-6, **AIR)


def circle():
    from galerkin.acoustics3d import NarrowDuct
    return NarrowDuct(cross_section="circle", radius=0.2e-3, **AIR)


# ----------------------------------------------------------------------------- N1

@pytest.mark.parametrize("case", ["n1", "n2"])
def test_n1_run_solve_on_mesh_and_galerkin_have_one_sha(case):
    from galerkin.acoustics3d import solve_acoustic_pressure_3d
    doc = n1() if case == "n1" else n2()
    whole = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    again = simcase.solve_acoustics3d(Document.from_dict(copy.deepcopy(doc)), whole.mesh, verbose=False)
    load_mesh, kwargs = a3.solver_inputs(whole.doc, whole.mesh, whole.built)   # the boundary tags only
    kwargs = {k: v for k, v in kwargs.items() if k != "narrow_regions"}
    duct = slit() if case == "n1" else circle()
    direct = np.array([solve_acoustic_pressure_3d(load_mesh, frequency=float(f), narrow_regions={"vent_air": duct},
                                                  **kwargs).acoustic_pressure for f in whole.frequency])
    got = {sha(whole.acoustic_pressure), sha(again.acoustic_pressure), sha(direct)}
    print(f"N1 {case}: {len(got)} distinct SHA-256 of the pressure")
    assert len(got) == 1


# ----------------------------------------------------------------------------- N2

def errors(case, size):
    doc = n1(size) if case == "n1" else n2(size)
    r = run(Document.from_dict(doc), verbose=False)
    z = np.asarray(r.mesh.nodes)[:, 2]
    out = []
    for j, f in enumerate(r.frequency):
        ref = exact_two_segment(z, f, slit(), 5e-3) if case == "n1" else exact_one_segment(z, f, circle())
        out.append(rel(np.asarray(r.acoustic_pressure)[j], ref))
    return out


@pytest.mark.parametrize("case", ["n1", "n2"])
def test_n2_the_exact_duct_solutions(case):
    fine, coarse = errors(case, "0.1 mm"), errors(case, "0.2 mm")
    print(f"N2 {case}: rel at 0.1 mm {[f'{e:.3g}' for e in fine]}, at 0.2 mm {[f'{e:.3g}' for e in coarse]}")
    for e, c in zip(fine, coarse):
        assert e <= 5e-3
        assert e <= c / 1.5


# ----------------------------------------------------------------------------- N3

def test_n3_without_narrow_ducts_the_engine_call_is_unchanged():
    d = Document.load(str(EXAMPLE.parent / "acoustic_duct.json"))
    d.validate()
    r = run(Document.load(str(EXAMPLE.parent / "acoustic_duct.json")), verbose=False)
    _mesh, kwargs = a3.solver_inputs(r.doc, r.mesh, r.built)
    assert "narrow_regions" not in kwargs and a3.narrow_regions(r.doc) == {}
    assert "narrow_ducts" not in r.summary()


# ----------------------------------------------------------------------------- N4

def refusal(doc):
    with pytest.raises(DocumentError) as err:
        d = Document.from_dict(doc)
        d.validate()
    e = err.value
    errs = [x for x in e.diagnostics if x.severity == "error"] if e.diagnostics else []
    return (errs[0].code, errs[0].path, errs[0].message) if len(errs) == 1 else (e.code, e.path, str(e))


def nd(doc):
    return doc["physics"]["response"]["narrow_ducts"]


def cases():
    out = {}
    d = n1(); nd(d)["nowhere"] = nd(d).pop("vent_air")
    out["an unknown region"] = (d, "E-SELECTION-UNKNOWN", "physics.response.narrow_ducts.nowhere")
    d = n1(); nd(d)["vent_air"]["radius"] = "0.1 mm"
    out["a radius on a slit"] = (d, "E-CONTRACT", "physics.response.narrow_ducts.vent_air.radius")
    d = n1(); del nd(d)["vent_air"]["gap"]
    out["a slit without its gap"] = (d, "E-KEY-MISSING", "physics.response.narrow_ducts.vent_air.gap")
    d = n1(); nd(d)["vent_air"]["gap"] = "0 um"
    out["a size of 0"] = (d, "E-DOMAIN", "physics.response.narrow_ducts.vent_air.gap")
    d = n1(); nd(d)["vent_air"]["cross_section"] = "square"
    out["an unknown cross-section"] = (d, None, "physics.response.narrow_ducts.vent_air.cross_section")
    d = n1(); del d["materials"]["vent_air"]["dynamic_viscosity"]
    out["a gas property missing"] = (d, "E-PROPERTY-MISSING", "materials.vent_air.dynamic_viscosity")
    d = n1(); p = d["physics"]["response"]
    p["type"] = "acoustics.modes3d"; p["mode_count"] = 2
    for k in ("frequency", "outward_normal_velocity"):
        del p[k]
    for k in a3.NARROW_MATERIAL_KEYS:              # read by the pressure type only, so refused first otherwise
        del d["materials"]["vent_air"][k]
    out["on acoustics.modes3d"] = (d, None, "physics.response.narrow_ducts")
    return out


@pytest.mark.parametrize("case", list(cases()))
def test_n4_refusals(case):
    doc, code, path = cases()[case]
    got = refusal(doc)
    print(f"N4 {case}: {got}")
    assert got[1] == path
    if code is not None:
        assert got[0] == code


def test_n4_specific_heat_capacity_is_refused_by_a_type_that_does_not_read_it():
    d = json.loads((EXAMPLE.parent / "acoustic_box_modes.json").read_text(encoding="utf-8"))
    mname = next(iter(d["materials"]))
    d["materials"][mname]["specific_heat_capacity"] = "1005 J/(kg K)"
    got = refusal(d)
    assert got[1] == f"materials.{mname}.specific_heat_capacity"
    assert "is read by acoustics.pressure3d (the gas of a narrow duct), acoustics.thermoviscous2d and " in got[2]


# ----------------------------------------------------------------------------- N5

def test_n5_the_summary_s_effective_fluids_are_the_engine_s():
    r = run(Document.from_dict(n2()), verbose=False)
    s = r.summary()["narrow_ducts"]["vent_air"]
    assert s["cross_section"] == "circle" and s["radius"] == {"value": 2e-4, "unit": "m"}
    for row, f in zip(s["effective_fluid"], r.frequency):
        rho, k = fluid(circle(), float(f))
        assert (row["mass_density"]["re"], row["mass_density"]["im"]) == (rho.real, rho.imag)
        assert (row["bulk_modulus"]["re"], row["bulk_modulus"]["im"]) == (k.real, k.imag)
