# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A refusal's text names its path once.

``diagnostics.error_lines`` writes ``<path>: <message> (<code>)`` for codes other than
``E-CONTRACT``. Many raise sites already start their message with the path, and a kind that
re-raises an engine refusal adds it again, so ``str()`` carried the path two or three times
(measured on thermal.steady3d, 2026-11-29: an unknown boundary key three times, a missing
conductivity and an unknown region key twice). The text now carries exactly one ``<path>: ``,
however many times the message starts with it; the diagnostics themselves are unchanged.
"""

import copy
import sys
from pathlib import Path

import pytest
from physmat.units import Diagnostic

from simcase.diagnostics import DocumentError, error_lines

sys.path.insert(0, str(Path(__file__).parent))

P = "physics.heat.prescribed_temperature.nope"


@pytest.mark.parametrize("repeats", [0, 1, 2, 3])
def test_a_registry_code_line_names_its_path_once(repeats):
    d = Diagnostic("E-SELECTION-UNKNOWN", P, f"{P}: " * repeats + "'nope' is not a tag")
    assert error_lines([d]) == [f"{P}: 'nope' is not a tag (E-SELECTION-UNKNOWN)"]


@pytest.mark.parametrize("repeats", [1, 2, 3])
def test_an_e_contract_line_that_starts_with_its_path_names_it_once(repeats):
    d = Diagnostic("E-CONTRACT", P, f"{P}: " * repeats + "needs an outer face")
    assert error_lines([d]) == [f"{P}: needs an outer face"]


def test_an_e_contract_line_without_its_path_stays_as_it_is():
    d = Diagnostic("E-CONTRACT", P, "Fixed temperature needs an outer face; via.z0 is inside")
    assert error_lines([d]) == ["Fixed temperature needs an outer face; via.z0 is inside"]


def test_a_line_without_a_path_is_unchanged():
    d = Diagnostic("E-KEY-UNKNOWN", "", "units travel with each value")
    assert error_lines([d]) == ["units travel with each value (E-KEY-UNKNOWN)"]


def test_a_path_that_only_prefixes_a_longer_path_is_not_taken_for_it():
    d = Diagnostic("E-PROPERTY-MISSING", "materials.cu", "materials.cu.thermal_conductivity: required")
    assert error_lines([d]) == ["materials.cu: materials.cu.thermal_conductivity: required (E-PROPERTY-MISSING)"]


meshloom = pytest.importorskip("meshloom")


def _refusal(doc):
    from simcase import Document, run
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc), verbose=False)
    return err.value


#: an unknown name on the irregular mesher's route, with the names of the outer faces
UNKNOWN = ("nope is not a selection, a tag, a provenance name or a feature id; expected one of x0, x1, "
           "y0, y1, z0, z1, stack.a.bottom, stack.c.top")


def _cases():
    import test_thermal_steady3d as S
    missing = S.e1(via=True)
    del missing["materials"]["cu"]["thermal_conductivity"]
    return {
        "an unknown boundary key (three before)": (S.e1(via=True, physics={
            "type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K", "nope": "301 K"}}),
            "physics.heat.prescribed_temperature.nope",
            f"{UNKNOWN} (E-SELECTION-UNKNOWN)", [UNKNOWN]),
        "a missing conductivity (two before)": (missing, "materials.cu.thermal_conductivity",
                                               "Thermal conductivity is missing for cu (region via); "
                                               "thermal.steady3d needs it. (E-PROPERTY-MISSING)",
                                               ["Thermal conductivity is missing for cu (region via); "
                                                "thermal.steady3d needs it."]),
        "an unknown region key (two before)": (S.e1(via=True, physics={
            "type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"},
            "heat_source_density": {"nope": "1 W/m^3"}}), "physics.heat.heat_source_density.nope",
            "no meshed region of that name; expected one of core, lower, upper, via (E-SELECTION-UNKNOWN)",
            ["no meshed region of that name; expected one of core, lower, upper, via"]),
    }


@pytest.mark.parametrize("case", ["an unknown boundary key (three before)", "a missing conductivity (two before)",
                                  "an unknown region key (two before)"])
def test_thermal_steady3d_refusals_name_their_path_once(case):
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built")
    doc, path, rest, messages = _cases()[case]
    err = _refusal(copy.deepcopy(doc))
    assert err.path == path
    assert str(err) == f"{path}: {rest}"
    assert [d.message for d in err.diagnostics] == messages, "the diagnostics are unchanged"
