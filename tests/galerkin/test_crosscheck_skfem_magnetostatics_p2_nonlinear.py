# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""P2 magnetostatics with a Froehlich B-H material against stored scikit-fem values of the same discretization.

The independent records (``magnetostatics_p2_nonlinear_c2_plate.json``, ``..._n3_solenoid.json``) solve the
same meshes (the registered grid lines and split, counter-clockwise vertex order), the same P2 space, the
nonlinear energy at Dunavant's degree-4 points and an exact Newton. Registered before the values: the mesh
hashes (vertex-ordered H-ord and order-free H-can, coordinates in metres, '%.12e') are checked first; then
every quantity agrees to 1e-9 relative, the registered max(1e-9, 10 x (sum of both tools' rounding floors))
with floors below 1e-12. The plate: two conductors at +5500 A, k = 1..4, the single-excitation secant matrix
Lambda_i(I e_j)/I, the operating secant Lambda_i(I, I)/I and the incremental matrix f_i^T T^-1 f_j (H/m per
metre of depth). The deep solenoid, k = 1, 2, 4, 8: flux linkage and energy. Levels 3 and 4 of the plate take
minutes and are marked slow (for run time; the levels are the registered ones).
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

from reference_loader import load_reference
from galerkin import _electrostatics_p2 as p2
from galerkin.magnetostatics import incremental_inductance_matrix, solve_magnetostatics
from test_magnetostatics_nonlinear_solver import DEEP, IRON, _solenoid, _two_wires_over_a_plate, field_at

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
MM, CURRENT, NAMES = 1e-3, 5500.0, ("left", "right")


def plate():
    return load_reference(HERE / "magnetostatics_p2_nonlinear_c2_plate.json")


def solenoid():
    return load_reference(HERE / "magnetostatics_p2_nonlinear_n3_solenoid.json")


def hashes(mesh):
    """(H-ord, H-can) of the engine's P2 element nodes (vertices, then the midpoints of (0,1), (1,2), (2,0))."""
    X = p2.element_nodes(mesh, p2.space(mesh), {})
    ordered = hashlib.sha256("\n".join(",".join("%.12e" % v for v in t.reshape(-1)) for t in X).encode()).hexdigest()
    opposite = {0: 4, 1: 5, 2: 3}
    rows = sorted(";".join(sorted(",".join("%.12e" % v for v in (*t[k], *t[opposite[k]])) for k in range(3))) for t in X)
    return ordered, hashlib.sha256("\n".join(rows).encode()).hexdigest()


def close(value, stored):
    value, stored = np.asarray(value, dtype=float), np.asarray(stored, dtype=float)
    return float(np.max(np.abs(value - stored)/np.abs(stored)))


def test_records_and_every_mesh_hash():
    for ref, levels, make in ((plate(), (1, 2, 3, 4), lambda k: _two_wires_over_a_plate(k)[0]),
                              (solenoid(), (1, 2, 4, 8), lambda k: _solenoid(k, IRON)[0])):
        assert ref.record["comparison"] == "same-discretization"
        assert ref.record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_magnetostatics_p2_nonlinear.py"]
        assert list(ref.inputs["levels_k"]) == list(levels)
        for k in levels:
            stored = ref.inputs["mesh_hashes"][f"k{k}"]
            assert hashes(make(k)) == (stored["H_ord"], stored["H_can"]), k


@pytest.mark.parametrize("k", [1, 2, pytest.param(3, marks=pytest.mark.slow), pytest.param(4, marks=pytest.mark.slow)])
def test_plate_against_the_record(k, record_property):
    ref = plate()
    level = list(ref.inputs["levels_k"]).index(k)
    mesh, kwargs = _two_wires_over_a_plate(k)
    stored = ref.inputs["mesh_hashes"][f"k{k}"]
    assert hashes(mesh) == (stored["H_ord"], stored["H_can"])
    single = np.zeros((2, 2))
    for j, excited in enumerate(NAMES):
        result = solve_magnetostatics(mesh, conductors={n: (n, CURRENT if n == excited else 0.0) for n in NAMES},
                                      element_order=2, **kwargs)
        single[:, j] = [result.flux_linkage_per_depth[n]/CURRENT for n in NAMES]
    both = {n: (n, CURRENT) for n in NAMES}
    result = solve_magnetostatics(mesh, conductors=both, element_order=2, **kwargs)
    operating = [result.flux_linkage_per_depth[n]/CURRENT for n in NAMES]
    incremental = incremental_inductance_matrix(mesh, conductors=both, element_order=2, **kwargs)
    differences = dict(single=close(single, ref.arrays["L_secant_single"][level]),
                       operating=close(operating, ref.arrays["L_secant_operating"][level]),
                       incremental=close(incremental, ref.arrays["L_incremental"][level]))
    record_property(f"plate_k{k}", differences)
    assert max(differences.values()) <= 1e-9, differences


def test_solenoid_against_the_record(record_property):
    ref = solenoid()
    current = field_at(DEEP)/(1*MM)*MM*2*MM
    assert float(np.asarray(ref.arrays["current"])) == pytest.approx(current, rel=1e-12, abs=0)
    linkage, energy = [], []
    for k in ref.inputs["levels_k"]:
        mesh, kwargs = _solenoid(k, IRON)
        result = solve_magnetostatics(mesh, conductors={"coil": ("coil", current)}, element_order=2, **kwargs)
        linkage.append(result.flux_linkage["coil"])
        energy.append(result.magnetic_energy)
    differences = dict(linkage=close(linkage, ref.arrays["flux_linkage"]), energy=close(energy, ref.arrays["energy"]))
    record_property("solenoid", differences)
    assert max(differences.values()) <= 1e-9, differences
