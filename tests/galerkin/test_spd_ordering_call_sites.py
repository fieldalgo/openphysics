# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Which SuperLU factors use the symmetric ordering, and which keep SciPy's defaults.

Written with the change (2026-12-18). Symmetric positive definite systems are factored with
``galerkin.core.solve.spd_options()`` (``MMD_AT_PLUS_A``, SymmetricMode, no pivoting): the supported elastic
free block, the steady 3D heat direct solves (linear and ten-node) and the transient 3D heat step matrix
without thermal contact. This test spies on ``splu`` where those factors are made and asserts the options at
each of these call sites, and SciPy's default ordering and pivoting (or the path's own ordering) where the
system is not known to be symmetric positive definite: transient heat with thermal contact, an elastic
spring interface, Stokes. In ``_elasticity3d`` and ``_thermal3d`` the module's ``splu`` takes the symmetric
options when called without options, so the spy watches ``_scipy_splu`` there.
"""
import ast
from pathlib import Path

import numpy as np
import pytest

from galerkin import _elasticity3d, _saddle_point, _thermal3d, stokes3d
from galerkin.core import solve as core_solve
from galerkin.core.solve import spd_options
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import box_mesh
from galerkin.thermal3d import solve_steady_heat_3d
from galerkin.transient_heat3d import solve_transient_heat_3d

SPD = spd_options()
DEFAULT = {"permc_spec": "COLAMD"}                  # SciPy's default ordering, named explicitly


@pytest.fixture
def calls(monkeypatch):
    """Keyword options of every ``splu`` call in the modules that make the factors, by module."""
    seen = {"core": [], "elastic": [], "transient": [], "stokes": []}
    for key, module, name in (("core", core_solve, "splu"), ("elastic", _elasticity3d, "_scipy_splu"),
                              ("transient", _thermal3d, "_scipy_splu"), ("stokes", _saddle_point, "splu")):
        original = getattr(module, name)

        def spy(A, *args, _key=key, _original=original, **kwargs):
            seen[_key].append(dict(kwargs))
            return _original(A, *args, **kwargs)
        monkeypatch.setattr(module, name, spy)
    return seen


def _cube_tags(value=0.0):
    return {tag: value for tag in ("x0", "x1", "y0", "y1", "z0", "z1")}


def _all_nodes(mesh, tags):
    return {int(i): v for tag, v in tags.items() for i in np.unique(mesh.tagged_faces[tag])}


@pytest.mark.parametrize("order", [1, 2])
def test_the_elastic_free_block_is_factored_with_the_symmetric_ordering(calls, order):
    mesh = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    if order == 2:
        from galerkin.quadratic_mesh3d import QuadraticMesh3D
        mesh = QuadraticMesh3D.from_mesh(mesh)
    held = {(int(i), c): 0.0 for i in np.flatnonzero(np.abs(mesh.nodes[:, 2]) < 1e-12) for c in range(3)}
    solve_elasticity_3d(mesh, youngs_modulus=1e9, poisson_ratio=0.3, prescribed_displacement=held,
                        body_force_density=(0.0, 0.0, -1e4))
    assert calls["elastic"] == [SPD]


@pytest.mark.parametrize("order", [1, 2])
def test_the_steady_heat_direct_solve_uses_the_symmetric_ordering(calls, order):
    mesh = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    tags = _cube_tags()
    prescribed = tags if order == 2 else _all_nodes(mesh, tags)
    solve_steady_heat_3d(mesh, thermal_conductivity=2.0, prescribed_temperature=prescribed,
                         heat_source_density=1.0, element_order=order)
    assert calls["core"] == [SPD]


def test_the_transient_heat_step_without_contact_uses_the_symmetric_ordering(calls):
    mesh = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    held = np.unique(mesh.tagged_faces["x0"])
    initial = np.zeros(mesh.num_nodes)
    initial[held] = 1.0
    solve_transient_heat_3d(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0,
                            time=np.linspace(0.0, 0.05, 3), initial_temperature=initial,
                            prescribed_temperature={int(i): 1.0 for i in held})
    assert calls["transient"] and all(options == SPD for options in calls["transient"])


def test_transient_heat_with_contact_keeps_the_default_options(calls):
    from test_crosscheck_skfem_thermal_contact3d import _two_solids
    mesh, _, _ = _two_solids()
    fixed = np.unique(mesh.boundary["right_x1"])
    initial = np.full(mesh.num_nodes, 300.0)
    solve_transient_heat_3d(mesh, time=np.array([0.0, 0.5, 1.0]), initial_temperature=initial,
                            prescribed_temperature=dict.fromkeys(fixed.tolist(), 300.0),
                            thermal_conductivity=dict(zip(mesh.region_names, (2.3, 0.85))),
                            volumetric_heat_capacity=dict(zip(mesh.region_names, (1.3e6, 2.4e6))),
                            thermal_contact_conductance={("left_x1", "right_x0"): 350.0},
                            heat_source_density=1e5)
    assert calls["transient"] and all(options == DEFAULT for options in calls["transient"])


def test_an_elastic_spring_interface_keeps_the_default_options(calls):
    from test_bonded_thermoelasticity3d import BOND, layer_pair
    mesh = layer_pair(0.02, 0.004, [0.002, 0.002], 4, 2, 2)
    held = {(int(node), axis): 0.0 for node in mesh.boundary["lower_z0"] for axis in range(3)}
    solve_elasticity_3d(mesh, youngs_modulus={"lower": 70e9, "upper": 110e9}, poisson_ratio=0.3,
                        prescribed_displacement=held, body_force_density=(0.0, 0.0, -1e5),
                        interface_normal_stiffness={BOND: 2e11}, interface_tangential_stiffness={BOND: 8e10})
    assert calls["elastic"] and all(options == DEFAULT for options in calls["elastic"])


def test_stokes_keeps_its_own_ordering(calls, monkeypatch):
    from test_stokes3d import solve_duct
    solve_duct(2, 1.0)
    dissected = {"permc_spec": "NATURAL", "diag_pivot_thresh": 0.0, "options": {"SymmetricMode": True}}
    assert calls["stokes"] == [dissected]                     # already in the order of _saddle_point.Elimination
    calls["stokes"].clear()
    monkeypatch.setattr(_saddle_point.Elimination, "pays", lambda self, matrix: False)
    solve_duct(2, 1.0)                                        # the retry when that factor fails
    assert calls["stokes"] == [{"permc_spec": stokes3d._ORDERING}]
    assert not calls["elastic"] and not calls["transient"]


def test_an_exactly_singular_factor_without_pivoting_is_retried_with_the_default_options(monkeypatch):
    """Written with the retry (2026-12-19). Without pivoting, a matrix singular to working precision can meet
    an exactly zero pivot where partial pivoting meets a rounding-sized one (a conductance of 1e300 over 1e-9 s
    on macOS arm64; Linux x86_64 does not). A SuperLU that refuses the symmetric options stands in for that
    platform here: each SPD factor is made again with SciPy's default ordering and pivoting, and gives the
    solution of the default factor."""
    mesh = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    held = np.unique(mesh.tagged_faces["x0"])
    initial = np.zeros(mesh.num_nodes)
    initial[held] = 1.0
    kwargs = dict(thermal_conductivity=1.0, volumetric_heat_capacity=1.0, time=np.linspace(0.0, 0.05, 3),
                  initial_temperature=initial, prescribed_temperature={int(i): 1.0 for i in held})
    tags = _cube_tags()
    seen = {"core": [], "transient": [], "elastic": []}
    for key, module, name in (("core", core_solve, "splu"), ("transient", _thermal3d, "_scipy_splu"),
                              ("elastic", _elasticity3d, "_scipy_splu")):
        original = getattr(module, name)

        def refusing(A, *args, _key=key, _original=original, **kwargs):
            seen[_key].append(dict(kwargs))
            if kwargs == SPD:
                raise RuntimeError("Factor is exactly singular")
            return _original(A, *args, **kwargs)
        monkeypatch.setattr(module, name, refusing)
    retried = solve_transient_heat_3d(mesh, **kwargs)
    steady = solve_steady_heat_3d(mesh, thermal_conductivity=2.0, prescribed_temperature=_all_nodes(mesh, tags),
                                  heat_source_density=1.0)
    held_z = {(int(i), c): 0.0 for i in np.flatnonzero(np.abs(mesh.nodes[:, 2]) < 1e-12) for c in range(3)}
    elastic = solve_elasticity_3d(mesh, youngs_modulus=1e9, poisson_ratio=0.3, prescribed_displacement=held_z,
                                  body_force_density=(0.0, 0.0, -1e4))
    for key in seen:
        assert seen[key] and seen[key][0::2] == [SPD]*len(seen[key][0::2]), key
        assert seen[key][1::2] == [DEFAULT]*len(seen[key][1::2]) and len(seen[key]) % 2 == 0, key
    monkeypatch.undo()
    from scipy.sparse.linalg import splu as scipy_splu
    monkeypatch.setattr(_thermal3d, "_scipy_splu", lambda A, **kw: scipy_splu(A, permc_spec="COLAMD"))
    monkeypatch.setattr(core_solve, "splu", lambda A, **kw: scipy_splu(A, permc_spec="COLAMD"))
    monkeypatch.setattr(_elasticity3d, "_scipy_splu", lambda A, **kw: scipy_splu(A, permc_spec="COLAMD"))
    assert np.array_equal(retried.temperature, solve_transient_heat_3d(mesh, **kwargs).temperature)
    assert np.array_equal(steady.temperature, solve_steady_heat_3d(
        mesh, thermal_conductivity=2.0, prescribed_temperature=_all_nodes(mesh, tags),
        heat_source_density=1.0).temperature)
    assert np.array_equal(elastic.displacement, solve_elasticity_3d(
        mesh, youngs_modulus=1e9, poisson_ratio=0.3, prescribed_displacement=held_z,
        body_force_density=(0.0, 0.0, -1e4)).displacement)


#: Calls that take SuperLU's symmetric ordering without its symmetric mode, by module. They pivot partially, for unsymmetric
#: matrices or as the way back from a factor that failed. Where this repository's tests make such factors, the mode saved at
#: most a sixth of the entries (measured 2026-12-24), but for small systems of transient_eddy_current3d.
PIVOTING = {"_frame_second_order", "_maxwell3d_pml", "_stokes3d_iterative", "contact3d", "material_cavity",
            "piezoelectric3d", "species_transport", "species_transport3d", "transient_eddy_current3d"}


def _symmetric_names(tree):
    """Module-level names of the symmetric ordering, as in ``ORDERING = "MMD_AT_PLUS_A"``."""
    return {target.id for node in ast.walk(tree) if isinstance(node, ast.Assign) for target in node.targets
            if isinstance(target, ast.Name) and isinstance(node.value, ast.Constant)
            and node.value.value == "MMD_AT_PLUS_A"}


def _without_the_mode(source, shared=()):
    """Lines of the calls without the mode; ``shared`` are names of the ordering that other modules define, which
    this one may import (``from ._core import ORDERING as _ORDERING``) or read (``core.ORDERING``)."""
    tree = ast.parse(source)
    names = _symmetric_names(tree) | {alias.asname or alias.name for node in ast.walk(tree)
                                      if isinstance(node, ast.ImportFrom) for alias in node.names if alias.name in shared}
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            order = next((k.value for k in node.keywords if k.arg == "permc_spec"), None)
            symmetric = (isinstance(order, ast.Constant) and order.value == "MMD_AT_PLUS_A"
                         or isinstance(order, ast.Name) and order.id in names
                         or isinstance(order, ast.Attribute) and order.attr in shared)
            if symmetric and "SymmetricMode" not in ast.unparse(node):
                yield node.lineno


def test_the_symmetric_ordering_comes_with_the_symmetric_mode():
    """Without the mode SuperLU can store several times the entries: it cost the axisymmetric TM0 solve minutes per
    frequency. New symmetric solves take ``core.solve.spd_options``."""
    package = Path(core_solve.__file__).resolve().parents[1]
    sources = {path.stem: path.read_text(encoding="utf-8") for path in package.rglob("*.py")}
    shared = set().union(*(_symmetric_names(ast.parse(source)) for source in sources.values()))
    found = {stem for stem, source in sources.items() if any(_without_the_mode(source, shared))}
    assert found == PIVOTING
    assert list(_without_the_mode('splu(a, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0)')) == [1]
    assert not list(_without_the_mode('splu(a, permc_spec="MMD_AT_PLUS_A", options={"SymmetricMode": True})'))
    assert list(_without_the_mode("from ._core import ORDERING as _O\nsplu(a, permc_spec=_O)", {"ORDERING"})) == [2]
    assert list(_without_the_mode("splu(a, permc_spec=core.ORDERING)", {"ORDERING"})) == [1]
