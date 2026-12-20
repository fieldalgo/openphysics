# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``simcase.solve_em_driven3d`` and ``simcase.check_em_driven3d``: the kind solved on a given mesh.

``solve_em_driven3d(doc, mesh)`` is ``run``'s solve split out with no numerical change: on two-port guides it
equals ``simcase.run`` bit for bit in the scattering matrix and in every saved field, on
``build_thermal3d_mesh``'s mesh and on that mesh read back through ``mesh3d_to_arrays`` /
``mesh3d_from_arrays``.
"""

import copy

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_em_driven3d, mesh3d_from_arrays,  # noqa: E402
                     mesh3d_to_arrays, solve_em_driven3d)

A, B, L = 0.02, 0.01, 0.04


def guide(m, order, physics=None):
    """The registered validation guide (vacuum, 10 GHz), two ports, h = a / (2 m)."""
    comp = {"dimension": "3d", "length_unit": "m",
            "domain": {"xmin": 0, "xmax": A, "ymin": 0, "ymax": B, "zmin": 0, "zmax": L},
            "background": {"material": "physmat:vacuum"}, "features": [],
            "selections": {"port_in": {"boundary": "domain.z0"}, "port_out": {"boundary": "domain.z1"}}}
    entry = {"type": "em.driven3d", "frequency": "10 GHz", "ports": ["port_in", "port_out"], "element_order": order}
    entry.update(physics or {})
    return {"openphysics": "0.3", "name": "rectangular guide", "geometry": {"version": 1, "components": {"guide": comp}},
            "materials": {}, "physics": {"em1": entry}, "mesh": {"element_size": f"{A / (2 * m)!r} m"}}


def same_bits(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes()


def assert_equal_results(got, ref):
    assert same_bits(got.scattering_parameter, ref.scattering_parameter)
    assert len(got.fields) == len(ref.fields) == 2
    for f, g in zip(got.fields, ref.fields):
        assert same_bits(f.electric_field, g.electric_field)
        assert same_bits(f.electric_field_line_integral, g.electric_field_line_integral)
        assert same_bits(f.scattering_parameter, g.scattering_parameter)
    a, b = got.arrays(), ref.arrays()
    assert set(a) == set(b)
    for key in a:
        assert same_bits(a[key], b[key]), key
    sa, sb = got.summary(), ref.summary()
    sa.pop("timing"), sb.pop("timing")
    assert sa == sb


@pytest.mark.parametrize("m,order", [(1, 1), (2, 1), (1, 2), (2, 2)])
def test_i5_solve_on_the_mesh_equals_run_bit_for_bit(m, order):
    data = guide(m, order)
    ref = simcase.run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    built = build_thermal3d_mesh(data)
    assert_equal_results(solve_em_driven3d(copy.deepcopy(data), built, verbose=False), ref)
    back = mesh3d_from_arrays(mesh3d_to_arrays(built, data), data)
    assert_equal_results(solve_em_driven3d(Document.from_dict(copy.deepcopy(data)), back, verbose=False), ref)


def test_the_given_mesh_takes_no_mesh_time():
    data = guide(1, 1)
    result = solve_em_driven3d(data, build_thermal3d_mesh(data), verbose=False)
    assert result.timings["mesh"] == 0.0 and result.timings["solve"] > 0.0


def test_the_solve_uses_the_mesh_it_is_given(monkeypatch):
    # nothing is meshed: building a mesh inside the solve would fail here
    data = guide(1, 1)
    built = build_thermal3d_mesh(data)
    from simcase import thermal3d

    def boom(*args, **kwargs):
        raise AssertionError("a mesh was built")
    monkeypatch.setattr(thermal3d, "build", boom)
    monkeypatch.setattr(thermal3d, "build_thermal3d_mesh", boom)
    result = solve_em_driven3d(data, built, verbose=False)
    assert len(result.mesh.nodes) == len(built.mesh.nodes)


def test_a_document_of_another_kind_is_refused():
    data = guide(1, 1, {"type": "em.cavity3d", "search": "near_target", "mode_count": 1, "boundary": "pec",
                        "target_frequency": "10 GHz", "ports": None, "frequency": None, "element_order": None})
    data["physics"]["em1"] = {k: v for k, v in data["physics"]["em1"].items() if v is not None}
    built = build_thermal3d_mesh(guide(1, 1))
    for fn, name in ((solve_em_driven3d, "solve_em_driven3d"), (check_em_driven3d, "check_em_driven3d")):
        with pytest.raises(DocumentError) as err:
            fn(data, built)
        assert (err.value.code, err.value.path) == ("E-CONTRACT", "physics")
        assert str(err.value).startswith(f"{name} takes an em.driven3d document")


def test_another_route_s_mesh_is_refused():
    data = guide(1, 1)
    built = build_thermal3d_mesh(data)
    with pytest.raises(DocumentError) as err:
        solve_em_driven3d(data, built.mesh, verbose=False)
    assert err.value.path == "geometry.components.guide" and "build_thermal3d_mesh" in str(err.value)


def test_check_passes_a_solvable_document_and_solves_nothing(monkeypatch):
    from galerkin import maxwell3d
    data = guide(1, 2)
    built = build_thermal3d_mesh(data)

    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(maxwell3d, "scattering_matrix_3d", boom)
    monkeypatch.setattr(maxwell3d, "solve_time_harmonic_electric_field_3d", boom)
    assert check_em_driven3d(data, built) is None


def test_check_refuses_a_mesh_over_the_limit_as_run_does(monkeypatch):
    from simcase import em_driven3d
    monkeypatch.setattr(em_driven3d, "MAXIMUM_UNKNOWNS", {1: 10, 2: 10})
    data = guide(1, 1)
    built = build_thermal3d_mesh(data)
    with pytest.raises(DocumentError) as checked:
        check_em_driven3d(data, built)
    with pytest.raises(DocumentError) as ran:
        simcase.run(Document.from_dict(data), verbose=False)
    assert checked.value.code == ran.value.code == "E-MESH-COUNT"
    assert str(checked.value) == str(ran.value)


def test_the_solver_s_port_refusal_comes_with_the_solve_in_the_kind_s_words():
    # a 10 mm x 10 mm cross-section: both ports are square, refused by the solver before any factorization
    data = guide(1, 1)
    data["geometry"]["components"]["guide"]["domain"]["xmax"] = B
    built = build_thermal3d_mesh(data)
    check_em_driven3d(data, built)
    with pytest.raises(DocumentError) as err:
        solve_em_driven3d(data, built, verbose=False)
    with pytest.raises(DocumentError) as ran:
        simcase.run(Document.from_dict(data), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "physics.em1.ports")
    assert str(err.value) == str(ran.value) and "'port_in'" in str(err.value)


def test_the_caller_s_document_is_not_changed():
    data = guide(1, 1)
    before = copy.deepcopy(data)
    doc = Document.from_dict(data)
    solve_em_driven3d(doc, build_thermal3d_mesh(data), verbose=False)
    assert data == before
    assert len(doc.diagnostics) == 0
