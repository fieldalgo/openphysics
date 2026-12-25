# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S0 of the 3D species registration: the dimension-free core of species transport is one private module that the 2D
engine re-exports unchanged. The 2D results stay bitwise equal (the species suites, and a digest of steady,
Stokes-carried, transient and residual cases compared before and after the move)."""
import ast
import inspect

from galerkin import _species_core as core
from galerkin import species_transport as st

PUBLIC = ("InflowWithoutInletValueWarning", "CellPecletWarning", "MissingInitialConcentrationWarning",
          "NegativeConcentrationWarning", "SpeciesTransportConvergenceError", "DilutedSpecies",
          "ArrheniusRateConstant", "MassActionReaction", "MassTransfer", "undetermined_levels", "level_text",
          "STEADY_CLOSURE_LIMIT")


def test_the_2d_engine_re_exports_the_core_objects_themselves():
    for name in PUBLIC:
        assert getattr(st, name) is getattr(core, name), name
        if inspect.isclass(getattr(st, name)) or inspect.isfunction(getattr(st, name)):
            assert getattr(st, name).__module__ == "galerkin.species_transport", name
    for name, shared in (("_newton", "newton"), ("_Stage", "Stage"), ("_rates", "rates"), ("_Reaction", "Reaction"),
                         ("_error_norm", "error_norm"), ("GAMMA", "GAMMA"), ("_solve", "solve")):
        assert getattr(st, name) is getattr(core, shared), name


def test_the_core_knows_no_mesh():
    imported = set()
    for node in ast.walk(ast.parse(inspect.getsource(core))):
        if isinstance(node, ast.ImportFrom):
            imported.add(node.module)
    allowed = {"collections.abc", "dataclasses", "types", "scipy.integrate", "_public", "electrochemistry"}
    assert imported <= allowed, imported
